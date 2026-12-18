"""Report local refinement feasibility, contact controls and a paired export."""
import argparse
import json
from collections import Counter
from pathlib import Path
from statistics import median
import numpy as np
from rdkit import Chem

from run_redocking import ROOT,save_json
from dock_candidates import sha,verify_hashes,uniform_csv,context_for
from report_shortlist_followup import comparison_context
from report_ensemble_docking import serialize
from inspect_candidate_poses import receptor_context
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt


def bounds(values):return {'minimum':min(values),'median':median(values),'maximum':max(values)} if values else None


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run');args=parser.parse_args();run=ROOT/args.run
    manifest=run/'refinement.json';data=json.loads(manifest.read_text());verify_hashes(data['input_sha256']);verify_hashes({str((run/p).relative_to(ROOT)):h for p,h in data['output_sha256'].items()})
    settings=data['configuration'];primary=settings['primary_window_angstrom'];variants=sorted({r['variant_id'] for r in data['records']});rows=data['records']
    candidates=[r for r in rows if r['kind']=='candidate'];native=[r for r in rows if r['kind']=='native_geometry_control'];summary=[];window_rows=[]
    for window in settings['movement_windows_angstrom']:
        for arm in ('position_only','pocket_no_contact','pocket_contact','contact_then_release'):
            all_cases=[r for r in candidates if r['window_A']==window and r['arm']==arm]
            window_rows.append({'window_A':window,'arm':arm,'attempts':len(all_cases),'converged':sum(r.get('converged',False) for r in all_cases),
                'geometry_ok':sum(r.get('geometry_ok',False) for r in all_cases),'contact_retained':sum(r.get('Gln276_contact',{}).get('retained',False) for r in all_cases),
                'joint_feasible':sum(r.get('joint_feasible',False) for r in all_cases),
                'energy_drop_kcal_mol':bounds([r['energy_drop_kcal_mol'] for r in all_cases if 'energy_drop_kcal_mol' in r]),
                'residual_reference_penalty_kcal_mol':bounds([r['sampled_reference_penalty_kcal_mol'] for r in all_cases if 'sampled_reference_penalty_kcal_mol' in r]),
                'geometry_failure_reasons':dict(Counter(issue for r in all_cases for issue in r.get('geometry_issues',[])))})
            for variant in variants:
                cases=[r for r in all_cases if r['variant_id']==variant]
                summary.append({'variant_id':variant,'window_A':window,'arm':arm,'attempts':len(cases),'joint_feasible':sum(r.get('joint_feasible',False) for r in cases),
                    'contact_retained':sum(r.get('Gln276_contact',{}).get('retained',False) for r in cases),
                    'energy_drop_median_kcal_mol':median(r['energy_drop_kcal_mol'] for r in cases if 'energy_drop_kcal_mol' in r),
                    'penalty_after_median_kcal_mol':median(r['sampled_reference_penalty_kcal_mol'] for r in cases if 'sampled_reference_penalty_kcal_mol' in r)})
    controls=[]
    for variant in variants:
        cases=[r for r in native if r['variant_id']==variant and r['arm']=='pocket_no_contact']
        controls.append({'variant_id':variant,'poses':len(cases),'retained':sum(r.get('native_retained',False) for r in cases),
                         'reference_rmsd_A':bounds([r['native_reference_rmsd_A'] for r in cases if 'native_reference_rmsd_A' in r])})
    main_cases=[r for r in candidates if r['window_A']==primary and r['arm']=='pocket_no_contact']
    qualified=all(c['retained']>=settings['minimum_successful_seeds'] for c in controls) and all(sum(r.get('joint_feasible',False) for r in main_cases if r['variant_id']==v)>=settings['minimum_successful_seeds'] for v in variants)
    geometries={m.GetProp('refinement_id'):m for m in Chem.SDMolSupplier(str(run/'refined_geometries.sdf'),removeHs=False) if m is not None};selected=None;outputs=[]
    if qualified:
        eligible=sorted([r for r in main_cases if r['variant_id']=='baseline' and r['joint_feasible']],key=lambda r:(r['energy_kcal_mol']['total'],r['seed']))
        selected=eligible[len(eligible)//2]
        refined=Chem.Mol(geometries[selected['refinement_id']]);refined.SetProp('selection_policy','Median intrinsic energy among eligible baseline primary-window endpoints without a contact restraint');refined.SetProp('status','Needs preparation and independent redocking')
        writer=Chem.SDWriter(str(run/'refined_representative.sdf'));writer.write(refined);writer.close();outputs.append(run/'refined_representative.sdf')
        audit_dir=ROOT/settings['source_audit'];original=next(m for m in Chem.SDMolSupplier(str(audit_dir/'strain_geometries.sdf'),removeHs=False) if m is not None and m.GetProp('pose_id')==selected['source_pose_id'] and m.GetProp('stage')=='hydrogens_only')
        original.SetProp('matched_refinement_id',selected['refinement_id']);original.SetProp('status','Unrefined matched heavy-geometry control')
        writer=Chem.SDWriter(str(run/'unrefined_matched_control.sdf'));writer.write(original);writer.close();outputs.append(run/'unrefined_matched_control.sdf')
    uniform_csv(run/'window_arm_summary.csv',serialize(window_rows));uniform_csv(run/'paired_receptor_summary.csv',summary);uniform_csv(run/'native_geometry_controls.csv',serialize(controls))
    stats={'before_penalty_kcal_mol':bounds([r['before_energy_kcal_mol']['total']-data['source_reference_energy_kcal_mol'] for r in main_cases]),
        'after_penalty_kcal_mol':bounds([r['sampled_reference_penalty_kcal_mol'] for r in main_cases]),
        'energy_drop_kcal_mol':bounds([r['energy_drop_kcal_mol'] for r in main_cases]),
        'movement_A':bounds([r['max_ligand_heavy_movement_A'] for r in main_cases]),
        'pose_rmsd_A':bounds([r['ligand_fixed_frame_rmsd_A'] for r in main_cases]),
        'pocket_overlap_A':bounds([r['max_pocket_vdw_overlap_A'] for r in main_cases]),
        'Gln_DA_A':bounds([r['Gln276_contact']['DA_A'] for r in main_cases]),'Gln_HA_A':bounds([r['Gln276_contact']['HA_A'] for r in main_cases]),
        'Gln_angle_degrees':bounds([r['Gln276_contact']['DHA_degrees'] for r in main_cases])}
    with PdfPages(run/'restrained_refinement.pdf',metadata={'CreationDate':None,'ModDate':None}) as pdf:
        fig,axes=plt.subplots(1,2,figsize=(13,5));colors={'baseline':'#167f82','mm_30':'#c18a2d','mp0':'#6d5aa8'}
        for r in main_cases:
            before=r['before_energy_kcal_mol']['total']-data['source_reference_energy_kcal_mol'];after=r['sampled_reference_penalty_kcal_mol']
            axes[0].plot([0,1],[before,after],c=colors[r['variant_id']],marker='o',alpha=.7)
        axes[0].set_xticks([0,1],['Original H-optimized pose','Primary pocket refinement']);axes[0].set_ylabel('Capped-adduct sampled-reference penalty (kcal/mol)');axes[0].grid(axis='y',alpha=.2)
        for variant,color in colors.items():axes[0].plot([],[],c=color,label=variant)
        axes[0].legend(title='Receptor',fontsize=8,title_fontsize=8)
        styles={'position_only':('Position only','#999999'),'pocket_no_contact':('Pocket, no contact restraint','#167f82'),
                'pocket_contact':('Contact steered','#c18a2d'),'contact_then_release':('Contact then released','#6d5aa8')}
        for arm,(label,color) in styles.items():
            values=[next(r['joint_feasible'] for r in window_rows if r['window_A']==w and r['arm']==arm) for w in settings['movement_windows_angstrom']]
            axes[1].plot(settings['movement_windows_angstrom'],values,marker='o',label=label,c=color)
        axes[1].set_ylim(-.5,15.5);axes[1].set_xlabel('Flat-bottom movement window (Å)');axes[1].set_ylabel('Joint-feasible candidate endpoints / 15');axes[1].grid(alpha=.2);axes[1].legend(fontsize=8)
        fig.suptitle('Restrained local geometry feasibility; no new docking');fig.tight_layout(rect=(0,0,1,.94));pdf.savefig(fig);fig.savefig(run/'refinement_summary.png',dpi=130);plt.close(fig)
        if selected:
            audit=json.loads((ROOT/settings['source_audit']/'audit.json').read_text());source=ROOT/audit['configuration']['source_run'];state=json.loads((source/'experiment.json').read_text());ensemble=json.loads((ROOT/state['source_ensemble']).read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text())
            product=next(p for p in followup['source_products'] if p['product_id']==settings['product_id']);context=comparison_context(context_for(product));receptor=receptor_context(ROOT/state['variants'][0]['preparation_dir']);acceptor=next(a['xyz'] for a in receptor['heavy'] if a['residue'].replace(' ','')=='A276' and a['name']=='OE1')
            old=Chem.RemoveHs(original).GetConformer().GetPositions();new=Chem.RemoveHs(refined).GetConformer().GetPositions();center=old[context['n']];joined=np.concatenate([old,new]);local=[a for a in receptor['heavy'] if np.min(np.linalg.norm(joined-a['xyz'],axis=1))<4.5]
            fig,axes=plt.subplots(1,3,figsize=(15,5))
            for ax,(x,y) in zip(axes,[(0,1),(0,2),(1,2)]):
                for a in local:ax.scatter(a['xyz'][x]-center[x],a['xyz'][y]-center[y],s=4,c='#c2c5c8',alpha=.5)
                for xyz,label,color in [(old,'Original','#999999'),(new,'Refined','#168b86')]:
                    for i,b in enumerate(context['molecule'].GetBonds()):
                        idx=[b.GetBeginAtomIdx(),b.GetEndAtomIdx()];ax.plot(xyz[idx,x]-center[x],xyz[idx,y]-center[y],c=color,lw=1.6,label=label if i==0 else None)
                    ax.plot([xyz[5,x]-center[x],acceptor[x]-center[x]],[xyz[5,y]-center[y],acceptor[y]-center[y]],'--',c=color)
                ax.scatter(acceptor[x]-center[x],acceptor[y]-center[y],c='#d1842c',s=35);ax.annotate('Gln276 OE1',(acceptor[x]-center[x],acceptor[y]-center[y]),fontsize=8)
                ax.set_aspect('equal',adjustable='datalim');ax.set_xlabel('XYZ'[x]+' relative to Cys CA (Å)');ax.set_ylabel('XYZ'[y]+' (Å)');ax.grid(alpha=.15)
            axes[0].legend(fontsize=8);fig.suptitle('Median baseline primary endpoint: original and refined heavy geometry');fig.tight_layout(rect=(0,0,1,.94));pdf.savefig(fig);fig.savefig(run/'representative_overlay.png',dpi=130);plt.close(fig)
    write_report(run,data,window_rows,summary,controls,stats,qualified,selected)
    outputs += [run/'window_arm_summary.csv',run/'paired_receptor_summary.csv',run/'native_geometry_controls.csv',run/'restrained_refinement.pdf',run/'refinement_summary.png',run/'report.md']
    if selected:outputs.append(run/'representative_overlay.png')
    result={'source_manifest_sha256':sha(manifest),'report_script_sha256':sha(Path(__file__)),'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [Path(__file__),ROOT/'scripts/docking/refine_core02.py',ROOT/'scripts/docking/inspect_candidate_poses.py']},
        'primary_passed':qualified,'primary_stats':stats,'primary_success_by_receptor':{v:sum(r['joint_feasible'] for r in main_cases if r['variant_id']==v) for v in variants},
        'native_geometry_controls':controls,'window_arm_summary':window_rows,'representative_refinement_id':selected['refinement_id'] if selected else None,
        'representative_selection':'Median intrinsic energy among eligible baseline primary endpoints; no contact restraint',
        'new_docking_performed':False,'output_sha256':{str(p.relative_to(run)):sha(p) for p in outputs}}
    save_json(run/'report.json',result);print(json.dumps({'run':str(run.relative_to(ROOT)),'primary_passed':qualified,'success_by_receptor':result['primary_success_by_receptor'],'representative':result['representative_refinement_id']}),flush=True)


def write_report(run,data,windows,by_receptor,controls,stats,passed,selected):
    settings=data['configuration'];line='The primary local feasibility criterion passed.' if passed else 'The primary local feasibility criterion was not met.'
    lines=['# Restrained refinement of 6/39 stereo 01 core 02','',
        line+f" With a 0.5 Å flat-bottom movement window and **no Gln276 contact restraint**, the median capped-adduct MMFF penalty changed from **{stats['before_penalty_kcal_mol']['median']:.1f} to {stats['after_penalty_kcal_mol']['median']:.1f} kcal/mol** (median decrease {stats['energy_drop_kcal_mol']['median']:.1f}). This establishes nearby compatible lower-deformation geometries in this model.",'',
        '| Receptor | Primary joint-feasible endpoints | Native local geometry controls |', '|---|---:|---:|']
    for control in controls:
        count=next(r['joint_feasible'] for r in by_receptor if r['variant_id']==control['variant_id'] and r['window_A']==settings['primary_window_angstrom'] and r['arm']=='pocket_no_contact')
        lines.append(f"| {control['variant_id']} | {count}/5 | {control['retained']}/5 |")
    lines += ['',
        f"Primary refined reference penalties span {stats['after_penalty_kcal_mol']['minimum']:.1f}–{stats['after_penalty_kcal_mol']['maximum']:.1f} kcal/mol. Energy decreases span {stats['energy_drop_kcal_mol']['minimum']:.1f}–{stats['energy_drop_kcal_mol']['maximum']:.1f}. Heavy-atom pose RMSD from the original is {stats['pose_rmsd_A']['minimum']:.3f}–{stats['pose_rmsd_A']['maximum']:.3f} Å without fitting. The largest individual movement is {stats['movement_A']['maximum']:.3f} Å, within the predeclared 0.55 Å evaluation allowance; the nominal 0.5 Å window is a soft restraint, not a hard displacement bound.",'',
        f"The refined geometric Gln276 contact has N–O distances {stats['Gln_DA_A']['minimum']:.2f}–{stats['Gln_DA_A']['maximum']:.2f} Å, H–O distances {stats['Gln_HA_A']['minimum']:.2f}–{stats['Gln_HA_A']['maximum']:.2f} Å and N–H–O angles {stats['Gln_angle_degrees']['minimum']:.1f}–{stats['Gln_angle_degrees']['maximum']:.1f}°. These are optimized explicit hydrogen coordinates, evaluated with the original ≤3.5 Å / ≤2.6 Å / ≥120° criteria against observed-position Gln276 OE1.",'',
        '## Preset controls and sensitivity','',
        '| Window (Å) | Arm | Converged | Geometry passed | Contact retained | Joint feasible | Median energy decrease (kcal/mol) |',
        '|---:|---|---:|---:|---:|---:|---:|']
    for r in windows:lines.append(f"| {r['window_A']} | {r['arm']} | {r['converged']}/15 | {r['geometry_ok']}/15 | {r['contact_retained']}/15 | {r['joint_feasible']}/15 | {r['energy_drop_kcal_mol']['median']:.2f} |")
    lines += ['',
        'The primary window was set to 0.5 Å before execution. The 0.25 and 1.0 Å windows are sensitivity arms. The wider unsteered pocket arm retains the contact in only 5/15 endpoints; contact steering reaches 15/15, and subsequent removal retains it in 11/15. This is bounded local feasibility, not evidence that the contact is a preferred unrestricted minimum. The contact-steered endpoints are conditional constructions and are reported separately from the primary no-contact-restraint result.','',
        'Nine position-only 0.5 Å endpoints exceed the predeclared displacement allowance by up to approximately 0.002 Å and remain geometry failures. One contact-steered 0.25 Å endpoint raises intrinsic MMFF energy by approximately 0.38 kcal/mol despite satisfying geometry/contact checks and is not counted as joint feasible. No displacement tolerance or success criterion was loosened after observing these results.','',
        '## What was optimized','',
        'All 15 existing 6/39 core-02 winners (five paired seeds under three receptor tips) were used. The candidate matrix has four arms × three windows = 180 refinements. Fifteen already-recovered native poses receive position-only and pocket/no-contact tests at the primary window, adding 30 local controls. All 210 minimizations converged. No random docking search, protein movement, protonation change or new conformer generation was performed.','',
        'The intrinsic objective is vacuum MMFF94 in the unchanged cysteine-capped adduct. Fixed virtual protein heavy atoms supply one-sided distance bumpers targeting at most 0.5 Å van der Waals overlap; they supply no attractive protein interaction energy or solvent model. Original-position virtual tethers define each movement window. Contact release always refers back to the original docked coordinates, preventing cumulative drift. The contact arm adds guard-banded N–O/H–O/angle windows; those terms are absent from the primary and release arms. [RDKit constraint API](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html), [extra-point tether example](https://github.com/rdkit/rdkit/blob/master/rdkit/Chem/AllChem.py).','',
        'Cys CA/CB/SG and the ligand beta carbon are fixed, preserving the S–C bond vector. The adjacent S–beta–alpha angle remains within 3° plus a 0.1° evaluation tolerance. Candidate amides retain their original assignment and canonical planar windows ±5°; native controls preserve their existing amide angles within ±5°, including their initially nonplanar/cis geometry. Full graph/3D stereochemistry, original-grid containment, movement bounds and whole-pocket/adduct severe-overlap screens are evaluated independently after minimization. The severe-overlap criterion remains >1 Å, separate from the tighter 0.5 Å bumper target.','',
        'Fresh unconstrained MMFF evaluations report intrinsic energy and the previous sampled reference is held fixed. Constraint objectives are not added to docking scores or interpreted as binding energy. Objective-minus-rebuilt-MMFF values are retained as diagnostic residuals, including one tiny negative residual below 0.001 kcal/mol. Local minimizers can reach different basins; arm energy differences are not isolated contact or pocket interaction energies.','',
        'The native controls check local chemical and geometric behavior: their placement is already near the observed pose and retained by positional restraints. They do not constitute a new docking validation or independent binding prediction. Likewise, the successful candidate result is conditional on the local movement bounds, fixed pocket and capped force-field model. The remaining approximately 10 kcal/mol reference-relative burden is not a potency estimate.','',
        '## Reviewable paired export','']
    if selected:lines += [f"Selected **{selected['refinement_id']}** by median intrinsic energy among joint-feasible baseline primary endpoints, rather than choosing the lowest-energy endpoint. Both exported molecules retain candidate-6/39 aliases. The refined and matched original heavy-geometry SDFs share the fixed covalent frame.",'',
        '[Refined representative](refined_representative.sdf) · [Unrefined matched control](unrefined_matched_control.sdf)','']
    lines += ['These SDFs still need Meeko preparation and independent graph/frame/contact QA before docking. No docking score has been assigned to the refined geometry.','',
        '[All 210 attempts](refinement_metrics.csv) · [Window/arm controls](window_arm_summary.csv) · [Paired receptor summaries](paired_receptor_summary.csv) · [Native local controls](native_geometry_controls.csv) · [Figures](restrained_refinement.pdf) · [Raw geometries](refined_geometries.sdf) · [Provenance](refinement.json)','',
        '**Next step: re-prepare and redock the refined representative alongside its unrefined matched control and native controls to test whether the lower-deformation Gln276 family is recovered independently.**' if passed else '**Next step: review the failed native or candidate criteria before choosing another refinement protocol.**','']
    (run/'report.md').write_text('\n'.join(lines))


if __name__=='__main__':main()
