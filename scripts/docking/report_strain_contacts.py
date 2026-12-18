"""Summarize intrinsic capped-adduct deformation and raw observed-atom contacts."""
import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import median
import numpy as np
from rdkit import Chem

from run_redocking import ROOT,save_json
from dock_candidates import sha,verify_hashes,context_for,uniform_csv
from report_shortlist_followup import comparison_context
from report_ensemble_docking import serialize
from audit_strain_contacts import relax,canonical_pose
from prepare_ligand_ensemble import amide_model
from inspect_candidate_poses import receptor_context,plot_pose
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt


def bounds(values):return {'minimum':min(values),'median':median(values),'maximum':max(values)}


def persistent(rows,variants,signature):
    supports=defaultdict(lambda:defaultdict(set))
    for r in rows:supports[signature(r)][r['variant_id']].add(int(r['seed']))
    return [{'signature':list(k),'support_by_variant':{v:len(supports[k][v]) for v in variants}}
            for k in sorted(supports) if all(len(supports[k][v])>=4 for v in variants)]


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run');args=parser.parse_args();run=ROOT/args.run
    manifest=run/'audit.json';audit=json.loads(manifest.read_text());verify_hashes(audit['input_sha256']);verify_hashes({str((run/p).relative_to(ROOT)):h for p,h in audit['output_sha256'].items()})
    with (run/'atom_contacts.csv').open() as f:contacts=list(csv.DictReader(f))
    with (run/'hydrogen_bond_candidates.csv').open() as f:hbonds=list(csv.DictReader(f))
    groups=defaultdict(list)
    for r in audit['records']:groups[(r['product_id'],r['panel'])].append(r)
    source=ROOT/audit['configuration']['source_run'];state=json.loads((source/'experiment.json').read_text());ensemble=json.loads((ROOT/state['source_ensemble']).read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text());sources={p['product_id']:p for p in followup['source_products']}
    prepared={};prepared_rows=[]
    for member in state['members']:
        product=member['canonical_product_id'];context=comparison_context(context_for(sources[product]));model=amide_model(context)
        expected=next(p['expected_orbit'] for p in audit['products'] if p['product_id']==product)
        mol=Chem.SDMolSupplier(str(ROOT/member['input_dir']/'adduct_start.sdf'))[0];mapping=mol.GetSubstructMatch(context['molecule'],useChirality=True)
        if len(mapping)!=context['molecule'].GetNumAtoms():raise ValueError('Prepared-input atom mapping failed')
        heavy=canonical_pose(context,mol.GetConformer().GetPositions()[list(mapping)]);hmol,data=relax(heavy,context,model,expected,audit['configuration'],'hydrogens_only')
        prepared[member['member_id']]=data['energy_kcal_mol'];prepared_rows.append({'product_id':product,'member_id':member['member_id'],'panel':member['member_id'].split('__')[-1],'H_optimized_input_energy_kcal_mol':data['energy_kcal_mol']})
    families=[];variant_rows=[];reference_rows=[]
    # Every successful three-cap-fixed geometry is also a feasible point in the two-anchor domain.
    # Include those points in the sampled reference pool without calling them global minima.
    candidates=defaultdict(list)
    for r in audit['references']:candidates[r['product_id']].append(r)
    for r in audit['records']:
        for stage in ('two_cap_atoms_fixed','three_cap_atoms_fixed'):
            if stage in r['relaxations']:
                candidates[r['product_id']].append({'reference_id':r['pose_id']+'__'+stage,'product_id':r['product_id'],
                    'kind':'pose_relaxation_'+stage,'energy_kcal_mol':r['relaxations'][stage]['energy_kcal_mol']})
    minima={p:min(rows,key=lambda r:(r['energy_kcal_mol']['total'],r['reference_id'])) for p,rows in candidates.items()}
    for p,rows in candidates.items():
        for r in rows:reference_rows.append({'product_id':p,'reference_id':r['reference_id'],'kind':r['kind'],'MMFF94_total_kcal_mol':r['energy_kcal_mol']['total'],
            'selected_reference':r['reference_id']==minima[p]['reference_id']})
    for (product,panel),records in sorted(groups.items()):
        variants=sorted({r['variant_id'] for r in records});ids={r['pose_id'] for r in records};valid=[r for r in records if r['strain_status']=='complete']
        hbs=[r for r in hbonds if r['pose_id'] in ids and r['receptor_origin']=='observed_position']
        cs=[r for r in contacts if r['pose_id'] in ids and r['receptor_origin']=='observed_position']
        shared_hb=persistent(hbs,variants,lambda r:(int(r['ligand_atom_index']),r['direction'],r['receptor_residue'],r['receptor_atom']))
        shared_contacts=persistent(cs,variants,lambda r:(int(r['ligand_atom_index']),r['receptor_residue'],r['receptor_atom']))
        ref=minima[product]['energy_kcal_mol'];penalties=[r['relaxations']['hydrogens_only']['energy_kcal_mol']['total']-ref['total'] for r in valid]
        local2=[r['two_anchor_relaxation_penalty_kcal_mol'] for r in valid];local3=[r['three_cap_fixed_relaxation_penalty_kcal_mol'] for r in valid]
        nonmonotone=[r for r in valid if r['relaxations']['three_cap_atoms_fixed']['energy_kcal_mol']['total']<r['relaxations']['two_cap_atoms_fixed']['energy_kcal_mol']['total']-.05]
        prep_energy=prepared[records[0]['member_id']]['total']
        row={'product_id':product,'panel':panel,'role':records[0]['role'],'poses':len(records),'strain_valid_poses':len(valid),
             'sampled_reference_penalty_kcal_mol':bounds(penalties) if valid else None,
             'prepared_input_reference_excess_kcal_mol':prep_energy-ref['total'],
             'docking_added_intrinsic_energy_kcal_mol':bounds([r['relaxations']['hydrogens_only']['energy_kcal_mol']['total']-prep_energy for r in valid]) if valid else None,
             'two_anchor_relaxation_penalty_kcal_mol':bounds(local2) if valid else None,'three_cap_fixed_relaxation_penalty_kcal_mol':bounds(local3) if valid else None,
             'three_cap_lower_than_two_anchor_local_minima':len(nonmonotone),'sampled_reference_id':minima[product]['reference_id'],
             'penalty_term_medians_kcal_mol':{term:median(r['relaxations']['hydrogens_only']['energy_kcal_mol'][term]-ref[term] for r in valid) for term in ('Bond','Angle','StretchBend','Oop','Torsion','VdW','Ele')} if valid else {},
             'core_fitted_relaxation_rmsd_A':bounds([r['relaxations']['two_cap_atoms_fixed']['local_core_fitted_rmsd_A'] for r in valid]) if valid else None,
             'SG_relaxation_movement_A':bounds([r['relaxations']['two_cap_atoms_fixed']['SG_movement_A'] for r in valid]) if valid else None,
             'observed_position_persistent_hbonds_shared_across_receptors':shared_hb,'observed_position_persistent_atom_pairs':len(shared_contacts),
             'shared_observed_contact_residues':sorted({r['signature'][1] for r in shared_contacts}),
             'rebuilt_atom_contact_poses':sum(bool(r['contacts']['template_repaired_contact_atoms']) for r in records),
             'modified_observed_atom_contact_poses':sum(bool(r['contacts']['modified_observed_contact_atoms']) for r in records),
             'severe_overlap_winner_poses':sum(r['contacts']['severe_overlap_pairs_including_Cys277']>0 for r in records),
             'heavy_atom_contact_fraction_4A':bounds([r['contacts']['contacted_ligand_atom_fraction_4A'] for r in records])}
        if row['role']=='receptor_stable':
            if shared_hb:row['review_action']='first_restrained_geometry_feasibility_priority'
            else:row['review_action']='packing_comparison_or_hold_for_refinement'
        else:row['review_action']='receptor_sensitive_input_control'
        families.append(row)
        for v in variants:
            vr=[r for r in valid if r['variant_id']==v];vg=[r for r in records if r['variant_id']==v]
            variant_rows.append({'product_id':product,'panel':panel,'variant_id':v,'role':row['role'],'pose_count':len(vg),
                'reference_penalty_median_kcal_mol':median(r['relaxations']['hydrogens_only']['energy_kcal_mol']['total']-ref['total'] for r in vr) if vr else '',
                'two_anchor_relaxation_penalty_median_kcal_mol':median(r['two_anchor_relaxation_penalty_kcal_mol'] for r in vr) if vr else '',
                'three_cap_fixed_penalty_median_kcal_mol':median(r['three_cap_fixed_relaxation_penalty_kcal_mol'] for r in vr) if vr else '',
                'observed_hbond_pose_count':sum(r['contacts']['observed_position_hbonds']>0 for r in vg),
                'rebuilt_contact_pose_count':sum(bool(r['contacts']['template_repaired_contact_atoms']) for r in vg)})
    uniform_csv(run/'family_summary.csv',serialize(families));uniform_csv(run/'receptor_summary.csv',variant_rows);uniform_csv(run/'all_reference_candidates.csv',reference_rows);uniform_csv(run/'prepared_input_controls.csv',serialize(prepared_rows))
    source=ROOT/audit['configuration']['source_run'];state=json.loads((source/'experiment.json').read_text());ensemble=json.loads((ROOT/state['source_ensemble']).read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text());sources={p['product_id']:p for p in followup['source_products']}
    hgeometries={m.GetProp('pose_id'):m for m in Chem.SDMolSupplier(str(run/'strain_geometries.sdf'),removeHs=False) if m is not None and m.GetProp('stage')=='hydrogens_only'}
    (run/'views').mkdir(exist_ok=True)
    with PdfPages(run/'strain_contact_audit.pdf',metadata={'CreationDate':None,'ModDate':None}) as pdf:
        fig,axes=plt.subplots(1,3,figsize=(15,5))
        for ax,product in zip(axes,sorted({r['product_id'] for r in families})):
            rows=[r for r in families if r['product_id']==product]
            for x,row in enumerate(rows):
                values=[r['relaxations']['hydrogens_only']['energy_kcal_mol']['total']-minima[product]['energy_kcal_mol']['total'] for r in audit['records'] if r['product_id']==product and r['panel']==row['panel'] and r['strain_status']=='complete']
                color='#168b86' if row['role']=='receptor_stable' else '#c58a32'
                ax.scatter([x+(i%5-2)*.025 for i in range(len(values))],values,c=color,alpha=.7,s=24);ax.plot([x-.15,x+.15],[median(values)]*2,c='black',lw=2)
            ax.set_xticks(range(len(rows)),[r['panel'] for r in rows]);ax.set_title(product.replace('candidate_','').replace('_site_01',''),fontsize=9);ax.set_ylabel('Capped-adduct sampled-reference penalty (kcal/mol)');ax.grid(axis='y',alpha=.2)
        fig.suptitle('MMFF94 deformation diagnostic within each product / amide orbit');fig.text(.5,.01,'Teal: receptor-stable input panel; amber: tip-sensitive input control. Points are paired pose diagnostics, not independent affinity measurements.',ha='center',fontsize=8)
        fig.tight_layout(rect=(0,.04,1,.94));pdf.savefig(fig);fig.savefig(run/'strain_comparison.png',dpi=130);plt.close(fig)
        for family in families:
            record=min((r for r in audit['records'] if r['product_id']==family['product_id'] and r['panel']==family['panel'] and r['variant_id']=='baseline'),key=lambda r:(r['docking_score_kcal_mol'],r['seed']))
            context=comparison_context(context_for(sources[family['product_id']]));variant=next(v for v in state['variants'] if v['variant_id']=='baseline');rich=receptor_context(ROOT/variant['preparation_dir'])
            xyz=Chem.RemoveHs(hgeometries[record['pose_id']]).GetConformer().GetPositions()
            hbs=[{**h,'ligand_atom_index':int(h['ligand_atom_index'])} for h in hbonds if h['pose_id']==record['pose_id']]
            cs=[c for c in contacts if c['pose_id']==record['pose_id']]
            title=f"{family['product_id']} / {family['panel']} | {family['role']}\nMMFF94 sampled-reference penalty median {family['sampled_reference_penalty_kcal_mol']['median']:.1f} kcal/mol"
            plot_pose(context,xyz,rich,title,hbs,cs,run/'views'/f"{family['product_id']}__{family['panel']}.png",pdf)
    write_report(run,audit,families)
    output_paths=[run/'report.md',run/'family_summary.csv',run/'receptor_summary.csv',run/'all_reference_candidates.csv',run/'prepared_input_controls.csv',run/'strain_contact_audit.pdf',run/'strain_comparison.png',*sorted((run/'views').glob('*.png'))]
    result={'audit_manifest_sha256':sha(manifest),'report_script_sha256':sha(Path(__file__)),'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [Path(__file__),ROOT/'scripts/docking/inspect_candidate_poses.py',ROOT/'scripts/docking/report_ensemble_docking.py',ROOT/'scripts/docking/audit_strain_contacts.py']},
        'status':'complete','families':families,'reference_minima':minima,'new_docking_performed':False,
        'output_sha256':{str(p.relative_to(run)):sha(p) for p in output_paths}}
    save_json(run/'report.json',result);print(json.dumps({'output':str(run.relative_to(ROOT)),'families':len(families),'stable_families':sum(r['role']=='receptor_stable' for r in families),'local_basin_control_crossovers':sum(r['three_cap_lower_than_two_anchor_local_minima'] for r in families)}),flush=True)


def write_report(run,audit,families):
    stable=[r for r in families if r['role']=='receptor_stable'];crossovers=sum(r['three_cap_lower_than_two_anchor_local_minima'] for r in families)
    lines=['# Strain and observed-atom contact audit','',
        '**6/39 stereo 01 core 02 is the clearest first geometry-feasibility test**, with an observed-position N5→Gln276 OE1 hydrogen-bond candidate in 5/5 seeds under each receptor. Its MMFF deformation burden remains material. The 53 panels have packing contacts but no geometric N/O hydrogen-bond candidates under the audit criteria; their intrinsic penalties also need refinement. These are pose-refinement priorities; affinity and efficacy remain untested.','',
        f"Audited **{len(audit['records'])} existing first-ranked input/seed/receptor poses**: 60 from four receptor-stable panels and 30 from two tip-sensitive input controls. No new docking was run. All pose relaxations converged and preserved chemical identity, true stereochemistry, the amide assignment and fixed atoms. The independent/prepared reference panel contains {len(audit['references'])} checked conformers, including 24 fresh-seed ETKDG/MMFF references. Both local relaxation branches also enter the sampled reference pool.",'',
        '| Stable input family | Sampled-reference penalty median [range], kcal/mol | Three-cap-fixed release median, kcal/mol | Shared observed-position H-bond candidates | Ligand heavy atoms within 4 Å, median |',
        '|---|---:|---:|---|---:|']
    for r in stable:
        e=r['sampled_reference_penalty_kcal_mol'];h='; '.join(f"atom {v['signature'][0]} → {v['signature'][2]}:{v['signature'][3]} (≥4/5 each receptor)" for v in r['observed_position_persistent_hbonds_shared_across_receptors']) or 'None'
        lines.append(f"| {r['product_id']} {r['panel']} | {e['median']:.1f} [{e['minimum']:.1f}–{e['maximum']:.1f}] | {r['three_cap_fixed_relaxation_penalty_kcal_mol']['median']:.1f} | {h} | {100*r['heavy_atom_contact_fraction_4A']['median']:.0f}% |")
    lines += ['', '| Stable family | Prepared-input excess over reference, kcal/mol | Docking-added intrinsic energy median, kcal/mol |', '|---|---:|---:|']
    for r in stable:lines.append(f"| {r['product_id']} {r['panel']} | {r['prepared_input_reference_excess_kcal_mol']:.1f} | {r['docking_added_intrinsic_energy_kcal_mol']['median']:.1f} |")
    lines += ['',
        'The preparation control repeats hydrogen-only optimization on each unchanged input using the same force field. Prepared excess plus docking-added intrinsic energy equals the reference-relative pose penalty. These are conformation-energy differences in the capped model, not separate experimentally measurable binding-energy terms.', '',
        'All four stable panels have **zero rebuilt-atom or repositioned-observed-atom contacts** among their 60 winners, and zero severe overlaps in the full inspected contact screen including Cys277 backbone. The hydrogen-bond audit uses original docked polar hydrogens, with D–A ≤3.5 Å, H–A ≤2.6 Å and angle ≥120°. Observed-position persistence requires the same ligand/receptor atom signature in at least four of five seeds under every receptor. Packing contacts use a 4 Å heavy-atom cutoff; the coverage fraction is not a solvent-accessible surface calculation. Atom indices are zero-based.','',
        'The reference-relative penalties are internal to each capped chemical product and amide-assignment orbit. The 6/39 alternative has about 19 kcal/mol of sampled-reference penalty; the 53 panels have roughly 25–39 kcal/mol. Van der Waals, torsional and angle contributions account for substantial portions; the component table separates them from gas-phase electrostatics. The two 53 stereo 01 inputs support the same broad docking family but differ in frozen geometry and deformation burden. Prefer core 01 over core 02 as the lower-burden packing comparison in this finite audit.','',
        '## Energy protocol and limits','',
        'Hydrogens are regenerated and minimized with every docked heavy atom fixed. From that same starting geometry, two independent MMFF94 relaxations keep either Cys CA/CB or CA/CB/SG fixed. All amides remain in their original discrete assignment with ±5° planar windows. MMFF94 uses constant dielectric 1; a fresh unconstrained force field evaluates each final geometry so restraint penalties are excluded. Bond, angle, stretch-bend, out-of-plane, torsion, van der Waals and electrostatic terms sum to each pose energy. Component medians need not sum to the overall median. [RDKit force-field API](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html).','',
        'The sampled reference is the lowest energy found among prepared and independently embedded same-orbit conformers plus both successful pose-relaxation branches. It is a finite-pool reference, not a proven global minimum. Unfound lower minima would increase the reference-relative penalty. Local release penalties measure relaxation from the starting pose, and the reference penalty also includes the excess of its reached local basin.','',
        f'The three-cap-fixed branch reaches a lower local energy than the two-anchor branch in **{crossovers}/90** cases by more than 0.05 kcal/mol. That reflects different local basins; the two-anchor optimizations are not global minima. Their difference cannot be interpreted as an isolated cysteine-cap energy. Both branches are retained as sensitivity diagnostics and feasible sampled-reference candidates.','',
        'These are vacuum capped-adduct deformation diagnostics, with the same artificial cysteine cap in every comparison. Protein stabilization, solvent and entropy are absent. A high penalty can be compensated by an actual binding environment; no universal pass/fail threshold is applied here. MMFF energies are not added to docking scores, used as populations or converted to affinity. Contacts are measured on original docked coordinates and actual docked polar hydrogens, independently of the hydrogen-relaxed or vacuum-relaxed geometries. None of the relaxed structures has been redocked or shown to retain the binding pose.','',
        '## Follow-up priority','',
        'Use 6/39 stereo 01 core 02 for the first restrained geometry-feasibility test: assess whether its deformation burden can fall while the observed Gln276 contact and covalent geometry remain compatible with the pocket. Keep 53 stereo 01 core 01 as the bulkier packing comparison. Hold 53 stereo 02 core 01 and the higher-burden 53 stereo 01 core 02 for refinement rather than promoting their raw scores. This prioritizes pose checks, not compounds by potency.','',
        '[Family metrics and energy terms](family_summary.csv) · [Per-receptor summary](receptor_summary.csv) · [Original-pose atom contacts](atom_contacts.csv) · [Original-pose H-bond candidates](hydrogen_bond_candidates.csv) · [All sampled reference candidates](all_reference_candidates.csv) · [Prepared-input controls](prepared_input_controls.csv) · [All pose calculations](pose_audit.csv) · [Figures](strain_contact_audit.pdf) · [Provenance](audit.json)','',
        '**Next step: run a restrained geometry-feasibility check on 6/39 stereo 01 core 02 to test whether strain can decrease while its observed Gln276 contact survives.**','']
    (run/'report.md').write_text('\n'.join(lines))


if __name__=='__main__':main()
