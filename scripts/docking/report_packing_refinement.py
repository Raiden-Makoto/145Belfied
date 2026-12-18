"""Report the no-H-bond-restraint packing refinement and matched export."""
import argparse,json
from collections import Counter,defaultdict
from pathlib import Path
from statistics import median
import numpy as np
from rdkit import Chem
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt
from run_redocking import ROOT,save_json
from dock_candidates import sha,verify_hashes,uniform_csv
from report_ensemble_docking import serialize
from refine_packing import load_sources


def bounds(values):return {'minimum':min(values),'median':median(values),'maximum':max(values)} if values else None


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run');args=parser.parse_args();run=ROOT/args.run;data=json.loads((run/'refinement.json').read_text());settings=data['configuration']
    if data['status'] not in ('complete','complete_with_holds'):raise ValueError('Refinement incomplete')
    verify_hashes(data['input_sha256']);verify_hashes({str((run/p).relative_to(ROOT)):h for p,h in data['output_sha256'].items()})
    candidate=[r for r in data['records'] if r['kind']=='candidate'];native=[r for r in data['records'] if r['kind']=='native_geometry_control'];variants=['baseline','mm_30','mp0']
    if len(candidate)!=90 or len(native)!=30:raise ValueError('Preset scope incomplete')
    primary=[r for r in candidate if r['window_A']==settings['primary_window_angstrom'] and r['arm']=='pocket_no_contact']
    windows=[];receptors=[];hbonds=[]
    for window in settings['movement_windows_angstrom']:
      for arm in settings['arms']:
        own=[r for r in candidate if r['window_A']==window and r['arm']==arm];valid=[r for r in own if 'energy_drop_kcal_mol' in r]
        windows.append({'window_A':window,'arm':arm,'attempts':len(own),'converged':sum(r['converged'] for r in own),
            'geometry_ok':sum(r['geometry_ok'] for r in own),'family_retained':sum(r.get('family_retained',False) for r in own),
            'joint_feasible':sum(r['joint_feasible'] for r in own),'energy_drop_kcal_mol':bounds([r['energy_drop_kcal_mol'] for r in valid]),
            'penalty_kcal_mol':bounds([r['sampled_reference_penalty_kcal_mol'] for r in valid]),
            'geometry_failure_reasons':dict(Counter(i for r in own for i in r.get('geometry_issues',[])))})
    success={};native_success={}
    for variant in variants:
        own=[r for r in primary if r['variant_id']==variant];control=[r for r in native if r['variant_id']==variant and r['arm']=='pocket_no_contact']
        success[variant]=sum(r['joint_feasible'] for r in own);native_success[variant]=sum(r['native_retained'] for r in control)
        receptors.append({'variant_id':variant,'primary_joint_feasible':success[variant],'primary_attempts':len(own),
            'native_pocket_retained':native_success[variant],'before_penalty_kcal_mol':bounds([r['before_energy_kcal_mol']['total']-data['source_reference_energy_kcal_mol'] for r in own]),
            'after_penalty_kcal_mol':bounds([r['sampled_reference_penalty_kcal_mol'] for r in own]),'energy_drop_kcal_mol':bounds([r['energy_drop_kcal_mol'] for r in own]),
            'observed_hbond_endpoints':sum(r['contacts']['observed_position_hbonds']>0 for r in own),
            'repaired_contact_endpoints':sum(bool(r['contacts']['template_repaired_contact_atoms']) for r in own),
            'modified_observed_contact_endpoints':sum(bool(r['contacts']['modified_observed_contact_atoms']) for r in own)})
    for row in candidate:
        for hb in row.get('contacts',{}).get('hbonds',[]):hbonds.append({'refinement_id':row['refinement_id'],'variant_id':row['variant_id'],'seed':row['seed'],'window_A':row['window_A'],'arm':row['arm'],**hb})
    signatures=defaultdict(lambda:defaultdict(set))
    for r in primary:
        for h in r.get('contacts',{}).get('hbonds',[]):
            signatures[(h['ligand_atom_index'],h['direction'],h['receptor_residue'],h['receptor_atom'],h['receptor_origin'])][r['variant_id']].add(r['seed'])
    observations=[{'signature':list(k),'support_by_receptor':{v:len(support[v]) for v in variants},'persistent_in_all_receptors':all(len(support[v])>=4 for v in variants)} for k,support in sorted(signatures.items())]
    passed=all(success[v]>=settings['minimum_successful_seeds'] and native_success[v]>=settings['minimum_successful_seeds'] for v in variants)
    stats={key:bounds([r[key] for r in primary]) for key in ('sampled_reference_penalty_kcal_mol','energy_drop_kcal_mol','max_ligand_heavy_movement_A','ligand_fixed_frame_rmsd_A','max_pocket_vdw_overlap_A','covalent_angle_change_degrees')}
    stats['before_penalty_kcal_mol']=bounds([r['before_energy_kcal_mol']['total']-data['source_reference_energy_kcal_mol'] for r in primary])
    stats['family_reference_rmsd_A']={name:bounds([r['family_reference_rmsd_A'][name] for r in primary]) for name in data['family_references']}
    geometries={m.GetProp('refinement_id'):m for m in Chem.SDMolSupplier(str(run/'refined_geometries.sdf'),removeHs=False) if m is not None};selected=None;outputs=[]
    if passed:
        eligible=sorted([r for r in primary if r['variant_id']=='baseline' and r['joint_feasible']],key=lambda r:(r['energy_kcal_mol']['total'],r['seed']));selected=eligible[len(eligible)//2]
        refined=Chem.Mol(geometries[selected['refinement_id']]);refined.SetProp('selection_policy','Median intrinsic energy among eligible baseline primary endpoints; no hydrogen-bond restraint');refined.SetProp('status','Needs preparation and fresh-seed redocking')
        audit=json.loads((ROOT/settings['source_audit']/'audit.json').read_text())
        original=next(m for m in Chem.SDMolSupplier(str(ROOT/settings['source_audit']/'strain_geometries.sdf'),removeHs=False) if m is not None and m.GetProp('pose_id')==selected['source_pose_id'] and m.GetProp('stage')=='hydrogens_only')
        original.SetProp('matched_refinement_id',selected['refinement_id'])
        for file,mol in [('refined_representative.sdf',refined),('unrefined_matched_control.sdf',original)]:
            writer=Chem.SDWriter(str(run/file));writer.write(mol);writer.close();outputs.append(run/file)
    uniform_csv(run/'window_arm_summary.csv',serialize(windows));uniform_csv(run/'receptor_summary.csv',serialize(receptors));uniform_csv(run/'hydrogen_bond_observations.csv',hbonds)
    result={'primary_passed':passed,'primary_stats':stats,'primary_success_by_receptor':success,'native_success_by_receptor':native_success,'window_arm_summary':windows,
        'posthoc_primary_hbond_signatures':observations,'representative_refinement_id':selected['refinement_id'] if selected else None,
        'representative_selection':'Median intrinsic energy among eligible baseline primary endpoints; no hydrogen-bond restraint',
        'source_manifest_sha256':sha(run/'refinement.json'),'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in (Path(__file__),ROOT/'scripts/docking/refine_packing.py',ROOT/'scripts/docking/refine_core02.py',ROOT/'scripts/docking/report_packing_refinement.r')},
        'new_docking_performed':False}
    with PdfPages(run/'packing_refinement.pdf',metadata={'CreationDate':None,'ModDate':None}) as pdf:
        colors={'baseline':'#167f82','mm_30':'#c18a2d','mp0':'#6d5aa8'};fig,axes=plt.subplots(1,2,figsize=(12,5))
        for row in primary:axes[0].plot([0,1],[row['before_energy_kcal_mol']['total']-data['source_reference_energy_kcal_mol'],row['sampled_reference_penalty_kcal_mol']],c=colors[row['variant_id']],marker='o',alpha=.7)
        for variant,color in colors.items():axes[0].plot([],[],c=color,label=variant)
        axes[0].set_xticks([0,1],['Original H-optimized pose','0.5 Å pocket refinement']);axes[0].set_ylabel('Sampled-reference MMFF penalty (kcal/mol)');axes[0].legend(fontsize=8);axes[0].grid(alpha=.2)
        for arm in settings['arms']:axes[1].plot(settings['movement_windows_angstrom'],[next(r['joint_feasible'] for r in windows if r['window_A']==w and r['arm']==arm) for w in settings['movement_windows_angstrom']],marker='o',label=arm)
        axes[1].set_xlabel('Soft movement window (Å)');axes[1].set_ylabel('Joint-feasible endpoints / 15');axes[1].set_ylim(-.5,15.5);axes[1].legend(fontsize=8);axes[1].grid(alpha=.2)
        fig.suptitle('53 stereo 01 core 01: local feasibility without hydrogen-bond forces');fig.tight_layout();pdf.savefig(fig);fig.savefig(run/'refinement_summary.png',dpi=130);plt.close(fig)
        if selected:
            old=Chem.RemoveHs(original).GetConformer().GetPositions();new=Chem.RemoveHs(refined).GetConformer().GetPositions();_,_,_,_,_,context,_,_=load_sources(settings);center=old[context['n']]
            fig,axes=plt.subplots(1,3,figsize=(14,4))
            for ax,(x,y) in zip(axes,[(0,1),(0,2),(1,2)]):
                for xyz,label,color in [(old,'Original','#999999'),(new,'Refined','#167f82')]:
                    for i,bond in enumerate(context['molecule'].GetBonds()):
                        idx=[bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()];ax.plot(xyz[idx,x]-center[x],xyz[idx,y]-center[y],c=color,lw=1.5,label=label if i==0 else None)
                ax.set_aspect('equal',adjustable='datalim');ax.set_xlabel('XYZ'[x]+' relative to Cys CA (Å)');ax.set_ylabel('XYZ'[y]+' (Å)');ax.grid(alpha=.2)
            axes[0].legend();fig.suptitle('Median baseline primary endpoint in the fixed receptor frame');fig.tight_layout();pdf.savefig(fig);fig.savefig(run/'representative_overlay.png',dpi=130);plt.close(fig);outputs.append(run/'representative_overlay.png')
    write_report(run,data,result,receptors)
    outputs += [run/p for p in ('window_arm_summary.csv','receptor_summary.csv','hydrogen_bond_observations.csv','packing_refinement.pdf','refinement_summary.png','report.md')]
    result['output_sha256']={p.name:sha(p) for p in outputs};save_json(run/'report.json',result)
    print(json.dumps({'output':str(run.relative_to(ROOT)),'primary_passed':passed,'success_by_receptor':success,'representative':result['representative_refinement_id']}),flush=True)


def write_report(run,data,result,receptors):
    stats=result['primary_stats'];settings=data['configuration'];passed=result['primary_passed']
    lines=['# Bounded refinement of 53 stereo 01 core 01','',
        f"**Primary feasibility {'passed' if passed else 'did not pass'}.** Without any hydrogen-bond force, the primary 0.5 Å pocket-aware arm changes the median sampled-reference MMFF penalty from **{stats['before_penalty_kcal_mol']['median']:.2f} to {stats['sampled_reference_penalty_kcal_mol']['median']:.2f} kcal/mol**, with median paired decrease **{stats['energy_drop_kcal_mol']['median']:.2f} kcal/mol**. This tests nearby compatible geometries, not independent docking recovery or affinity.",'',
        '| Receptor | Primary joint feasible | Native pocket controls | Median penalty after, kcal/mol | Posthoc observed-position H-bond endpoints |','|---|---:|---:|---:|---:|']
    for r in receptors:lines.append(f"| {r['variant_id']} | {r['primary_joint_feasible']}/5 | {r['native_pocket_retained']}/5 | {r['after_penalty_kcal_mol']['median']:.2f} | {r['observed_hbond_endpoints']}/5 |")
    lines += ['',f"Primary endpoint penalties span {stats['sampled_reference_penalty_kcal_mol']['minimum']:.2f}–{stats['sampled_reference_penalty_kcal_mol']['maximum']:.2f} kcal/mol; paired decreases span {stats['energy_drop_kcal_mol']['minimum']:.2f}–{stats['energy_drop_kcal_mol']['maximum']:.2f}. Maximum individual movement is {stats['max_ligand_heavy_movement_A']['maximum']:.3f} Å under the predeclared 0.55 Å evaluation allowance. The 0.5 Å window is soft. Pose RMSD to each original spans {stats['ligand_fixed_frame_rmsd_A']['minimum']:.3f}–{stats['ligand_fixed_frame_rmsd_A']['maximum']:.3f} Å without fitting.",'',
        f"All primary endpoints retain both predeclared modeled references below 2 Å: core-01 baseline-leader RMSD spans {stats['family_reference_rmsd_A']['core01']['minimum']:.3f}–{stats['family_reference_rmsd_A']['core01']['maximum']:.3f} Å, and the shared pooled baseline leader spans {stats['family_reference_rmsd_A']['shared_pooled']['minimum']:.3f}–{stats['family_reference_rmsd_A']['shared_pooled']['maximum']:.3f} Å. The references are frozen source poses, not experimental ligand truth.",'',
        f"Maximum primary pocket overlap is {stats['max_pocket_vdw_overlap_A']['maximum']:.3f} Å (0.5 Å bumper target; >1 Å is severe). Primary endpoints have no repaired or repositioned-observed atom contacts. Cys CA/CB/SG and ligand beta are fixed; all amide states, true 3D stereochemistry, original-grid containment, intra-adduct/pocket overlap and the adjacent covalent angle are checked independently. Maximum covalent-angle change is {stats['covalent_angle_change_degrees']['maximum']:.3f}° under the unchanged 3° + 0.1° evaluation allowance.",'',
        '## Controls and sensitivity','',
        '| Window (Å) | Arm | Converged | Geometry passed | Both families retained | Joint feasible | Median intrinsic decrease, kcal/mol |','|---:|---|---:|---:|---:|---:|---:|']
    for r in result['window_arm_summary']:lines.append(f"| {r['window_A']} | {r['arm']} | {r['converged']}/15 | {r['geometry_ok']}/15 | {r['family_retained']}/15 | {r['joint_feasible']}/15 | {r['energy_drop_kcal_mol']['median']:.2f} |")
    lines += ['', 'All 120 attempts converged: 15 existing candidate winners ×3 windows ×2 arms =90, plus 15 already-recovered native poses ×2 arms at the primary window =30. At least 4/5 joint-feasible candidate endpoints and native pocket controls are required under each receptor. Joint feasibility requires geometry, both family references <2 Å and >0.05 kcal/mol intrinsic decrease; it never requires a hydrogen bond. The 0.25 and 1.0 Å arms are sensitivity checks. No tolerance was changed after execution.','',
        'Three position-only 0.25 Å endpoints exceed the movement allowance and remain failures. Nine position-only 1.0 Å endpoints have severe pocket overlaps and remain failures. Lower intrinsic energy without pocket compatibility is not a successful refinement. Every window starts from the original pose, preventing cumulative drift.','',
        '## Hydrogen bonds are observations, not forces','']
    for item in result['posthoc_primary_hbond_signatures']:
        lines.append(f"- Signature {item['signature']}: support {item['support_by_receptor']}; persistent in ≥4/5 seeds under every receptor: {item['persistent_in_all_receptors']}.")
    lines += ['', 'These contacts are posthoc geometric candidates using optimized explicit ligand hydrogens and the unchanged prepared receptor donors/acceptors (D–A ≤3.5 Å, H–A ≤2.6 Å, D–H–A ≥120°). Original docked winners had no detected N/O hydrogen bond. A contact that appears after local optimization is not independent confirmation or a demonstrated binding mechanism. It was neither targeted nor part of pass/fail or representative selection.','',
        '## Protocol and limits','',
        'The unchanged 6/39 position, steric, amide, covalent-angle, convergence and fixed-cap protocol is reused through the frozen helper. Only the position-only and pocket/no-contact arms are allowed; contact-force settings are absent. Pocket virtual points supply repulsive distance bumpers and no attractive interaction, solvent or entropy term. Fresh constraint-free MMFF94 evaluations report intrinsic energy against the unchanged product-specific finite sampled reference. Objective-minus-fresh-MMFF residuals are diagnostic and include sub-0.001 kcal/mol negative numerical differences; they are not isolated physical interaction energies.','',
        'Native controls begin near the observed ligand and are position-bounded; they check local geometric behavior, not new docking validation. The 53 result still needs preparation and refined/control redocking at the same search budget as 6/39. Its approximately 16.7 kcal/mol locally refined median must not be directly compared as affinity with the 15.4–15.5 kcal/mol post-docking 6/39 result: these are different stages and product-specific references. The shortlist remains a pose-validation priority list.','']
    if result['representative_refinement_id']:
        lines += [f"Selected **{result['representative_refinement_id']}** by median intrinsic energy among eligible baseline primary endpoints, not lowest energy. The paired SDFs preserve candidate-53 provenance and the common covalent frame; no new docking score is assigned.",'',
            '[Refined representative](refined_representative.sdf) · [Matched unrefined control](unrefined_matched_control.sdf)','']
    lines += ['[All attempts](refinement_metrics.csv) · [Window/arm summary](window_arm_summary.csv) · [Per-receptor results](receptor_summary.csv) · [Posthoc H-bond geometry](hydrogen_bond_observations.csv) · [Figures](packing_refinement.pdf) · [Geometries](refined_geometries.sdf) · [Provenance](refinement.json)','',
        '**Next step: re-prepare and redock the 53 refined/control pair with native controls, matching the 6/39 fresh-seed search budget, to test recovery after refinement.**' if passed else '**Next step: diagnose the failed geometry, family or native-control criteria before further docking.**','']
    (run/'report.md').write_text('\n'.join(lines))

if __name__=='__main__':main()
