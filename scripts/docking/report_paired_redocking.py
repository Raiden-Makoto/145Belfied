"""Evaluate fresh-seed recovery, raw contacts and post-docking MMFF burden."""
import argparse
import json
from collections import defaultdict
from pathlib import Path
from statistics import median
import numpy as np
from rdkit import Chem

from run_redocking import ROOT,save_json
from dock_candidates import sha,verify_hashes,context_for,receptor_data,grid_box,uniform_csv
from report_shortlist_followup import comparison_context
from report_ensemble_docking import load_product,top_by_seed,support,key,rmsd,profile_record,write_pose,serialize
from inspect_candidate_poses import receptor_context,plot_pose
from audit_strain_contacts import canonical_pose,relax,bits_for
from prepare_ligand_ensemble import amide_model
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt


def interval(values):return {'minimum':min(values),'median':median(values),'maximum':max(values)} if values else None


def classify(top1,top5,raw,contacts,joint=None):
    if top1>=4 and contacts>=4 and (joint is None or joint>=4):return 'top_ranked_family_and_contact_recovered'
    if top5>=4:return 'family_sampled_but_ranking_or_contact_sensitive'
    if raw>=4:return 'family_sampled_beyond_top_five'
    return 'family_recovery_inconsistent'


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run');args=parser.parse_args();run=ROOT/args.run
    state=json.loads((run/'experiment.json').read_text())
    if state['status'] not in ('docking_complete_awaiting_analysis','complete','complete_with_quality_flags'):raise ValueError('Docking is incomplete')
    verify_hashes(state['input_sha256'])
    for e in state['executions']:
        if e['exit_code']!=0:raise ValueError('Failed execution')
        verify_hashes({str((run/p).relative_to(ROOT)):h for p,h in e['raw_sha256'].items()})
    config=state['configuration'];seeds=config['seeds'];product=state['source_product'];context=comparison_context(context_for(product));model=amide_model(context);cutoff=config['evaluation']['distinct_pose_rmsd_angstrom']
    audit=json.loads((ROOT/state['source_strain_audit']/'audit.json').read_text());strain_settings=audit['configuration'];expected=next(p['expected_orbit'] for p in audit['products'] if p['product_id']==product['product_id'])
    references={}
    for member in state['members']:
        mol=Chem.SDMolSupplier(str(ROOT/member['source_sdf']))[0];references[member['member_id']]=mol.GetConformer().GetPositions()
    target=references['refined'];control=references['unrefined']
    summaries=[];all_metrics=[];all_winners=[];all_hbs=[];all_profiles=[];all_contacts=[];energy_rows=[];paired_rows=[];native_rows=[]
    (run/'poses').mkdir(exist_ok=True);(run/'views').mkdir(exist_ok=True)
    energy_writer=Chem.SDWriter(str(run/'H_optimized_docked_geometries.sdf'))
    with PdfPages(run/'paired_recovery.pdf',metadata={'CreationDate':None,'ModDate':None}) as pdf:
      for variant in state['variants']:
        name=variant['variant_id'];native_pass=variant['native_status']=='passed'
        native_rows.append({'variant_id':name,'gate':variant['native_status'],'top5_recovered_seeds':sum(r['passed'] for r in variant['native_results']),
             'first_ranked_recovered_seeds':sum(r['top_ranked_rmsd_angstrom']<=2 for r in variant['native_results']),
             'first_ranked_rmsd_A':interval([r['top_ranked_rmsd_angstrom'] for r in variant['native_results']])})
        if not native_pass:continue
        prep=ROOT/variant['preparation_dir'];directory=run/'variants'/name;rich=receptor_context(prep)
        plan=[{'canonical_product_id':product['product_id'],'member_id':m['member_id'],'seed':seed,'runs':50} for m in state['members'] for seed in seeds]
        records,metrics,cached=load_product(directory,{'configuration':config,'plan':plan},{'members':state['members']},product,context,receptor_data(prep),grid_box(prep))
        all_metrics.extend(dict(variant_id=name,**r) for r in metrics);energy_cache={};case_stats={}
        def inspect_and_energy(record):
            identity=(record['member_id'],record['seed'],record['pose_index'])
            if identity in energy_cache:return energy_cache[identity]
            profile,contacts,hbs=profile_record(record,cached,rich)
            data={'variant_id':name,'member_id':record['member_id'],'seed':record['seed'],'pose_index':record['pose_index'],'docking_score_kcal_mol':record['score'],
                  'target_rmsd_A':rmsd(record['xyz'],target,context),'original_control_rmsd_A':rmsd(record['xyz'],control,context),
                  'no_severe_overlap_basic':record['no_severe_overlap'],'profile':profile}
            target_hbs=[h for h in hbs if h['ligand_atom_index']==5 and h['direction']=='ligand_donor' and h['receptor_residue']=='A276' and h['receptor_atom']=='OE1' and h['receptor_origin']=='observed_position']
            data['Gln276_contact']=bool(target_hbs)
            try:
                mol,checks=relax(canonical_pose(context,record['xyz']),context,model,expected,strain_settings,'hydrogens_only')
                data.update(strain_status='complete',H_optimized_MMFF_energy_kcal_mol=checks['energy_kcal_mol'],
                    reference_penalty_kcal_mol=checks['energy_kcal_mol']['total']-state['reference_energy_kcal_mol'])
                mol.SetProp('_Name',f"{name} {record['member_id']} seed {record['seed']} pose {record['pose_index']}")
                for k in ('variant_id','member_id','seed','pose_index'):mol.SetProp(k,str(data[k]))
                mol.SetProp('candidate_aliases',json.dumps(product['aliases']));energy_writer.write(mol)
            except Exception as error:data.update(strain_status='held',strain_error=str(error))
            all_profiles.append({**{k:v for k,v in data.items() if k!='profile'},**profile})
            all_hbs.extend(dict(variant_id=name,member_id=record['member_id'],seed=record['seed'],pose_index=record['pose_index'],**h) for h in hbs)
            all_contacts.extend(dict(variant_id=name,member_id=record['member_id'],seed=record['seed'],pose_index=record['pose_index'],**c) for c in contacts)
            energy_rows.append(data);energy_cache[identity]=data;return data
        for member in state['members']:
            member_id=member['member_id'];own=[r for r in records if r['member_id']==member_id];selected=top_by_seed(own,context,seeds,cutoff,5)
            write_pose(run/'poses'/f'{name}__{member_id}_top5.sdf',context,selected,product['aliases'])
            recov=support(selected,target,context,cutoff);old_recov=support(selected,control,context,cutoff)
            raw_seed_support={r['seed'] for r in own if r['no_severe_overlap'] and rmsd(r['xyz'],target,context)<cutoff}
            winners=[];target_best=[];witness_rows=[]
            for seed in seeds:
                winner=next(r for r in selected if r['seed']==seed and r['rank']==1);win=inspect_and_energy(winner);winners.append(win)
                matching=[r for r in own if r['seed']==seed and r['no_severe_overlap'] and rmsd(r['xyz'],target,context)<cutoff]
                witness=min(matching,key=key) if matching else None
                wit=inspect_and_energy(witness) if witness else None
                if wit:target_best.append(wit)
                witness_rows.append({'variant_id':name,'member_id':member_id,'seed':seed,'winner_pose_index':win['pose_index'],'target_matching_raw_poses':len(matching),
                    'best_target_pose_index':wit['pose_index'] if wit else '',
                    'best_target_score_gap_kcal_mol':wit['docking_score_kcal_mol']-win['docking_score_kcal_mol'] if wit else '',
                    'target_matching_selected_distinct_ranks':[r['rank'] for r in selected if r['seed']==seed and rmsd(r['xyz'],target,context)<cutoff]})
                all_winners.append({'variant_id':name,'member_id':member_id,'seed':seed,'winner':win,'best_target_family_pose':wit})
            # Inspect all top-five representatives as well as any better raw family witness.
            for record in selected:inspect_and_energy(record)
            good=[r for r in winners if r.get('strain_status')=='complete'];wgood=[r for r in target_best if r.get('strain_status')=='complete']
            contact_count=sum(r['Gln276_contact'] for r in winners)
            joint_count=sum(r['Gln276_contact'] and r['target_rmsd_A']<cutoff and r['no_severe_overlap_basic'] and r['profile']['severe_overlap_pairs_including_Cys277']==0 for r in winners)
            row={'variant_id':name,'member_id':member_id,'valid_poses':len(own),'requested_poses':250,
                'top1_target_recovery_seeds':recov['top1'],'top5_target_recovery_seeds':recov['top5'],'any_clean_raw_target_recovery_seeds':len(raw_seed_support),
                'original_control_reference_top1_seeds':old_recov['top1'],'original_control_reference_top5_seeds':old_recov['top5'],
                'Gln276_contact_top1_seeds':contact_count,'clean_target_and_Gln276_top1_seeds':joint_count,'top5_recovery_criterion_passed':recov['top5']>=4,
                'assessment':classify(recov['top1'],recov['top5'],len(raw_seed_support),contact_count,joint_count),
                'winner_reference_penalty_kcal_mol':interval([r['reference_penalty_kcal_mol'] for r in good]),
                'target_witness_reference_penalty_kcal_mol':interval([r['reference_penalty_kcal_mol'] for r in wgood]),
                'winner_severe_overlap_seeds':sum(r['profile']['severe_overlap_pairs_including_Cys277']>0 or not r['no_severe_overlap_basic'] for r in winners),
                'winner_rebuilt_contact_seeds':sum(bool(r['profile']['template_repaired_contact_atoms']) for r in winners),
                'winner_modified_observed_contact_seeds':sum(bool(r['profile']['modified_observed_contact_atoms']) for r in winners),
                'strain_holds':len(winners)-len(good),'family_witnesses':witness_rows}
            summaries.append(row);case_stats[member_id]=winners
            leader=min(selected,key=key);profile,contacts,hbs=profile_record(leader,cached,rich)
            plot_pose(context,leader['xyz'],rich,f'{name} / {member_id}: target top1 {recov["top1"]}/5, top5 {recov["top5"]}/5',hbs,contacts,run/'views'/f'{name}__{member_id}.png',pdf)
            print(f"Analyzed {name} / {member_id}: target top1/top5 {recov['top1']}/5, {recov['top5']}/5; Gln276 {contact_count}/5",flush=True)
        for seed in seeds:
            refined=next(r for r in case_stats['refined'] if r['seed']==seed);control_win=next(r for r in case_stats['unrefined'] if r['seed']==seed)
            paired_rows.append({'variant_id':name,'seed':seed,'refined_target_rmsd_A':refined['target_rmsd_A'],'unrefined_target_rmsd_A':control_win['target_rmsd_A'],
                'refined_Gln276_contact':refined['Gln276_contact'],'unrefined_Gln276_contact':control_win['Gln276_contact'],
                'refined_reference_penalty_kcal_mol':refined.get('reference_penalty_kcal_mol',''),'unrefined_reference_penalty_kcal_mol':control_win.get('reference_penalty_kcal_mol',''),
                'paired_penalty_delta_refined_minus_control_kcal_mol':refined['reference_penalty_kcal_mol']-control_win['reference_penalty_kcal_mol'] if 'reference_penalty_kcal_mol' in refined and 'reference_penalty_kcal_mol' in control_win else '',
                'docking_score_delta_refined_minus_control_kcal_mol':refined['docking_score_kcal_mol']-control_win['docking_score_kcal_mol']})
    energy_writer.close()
    for name,rows in [('pose_metrics.csv',all_metrics),('case_summary.csv',summaries),('seed_winners.csv',all_winners),('post_docking_strain.csv',energy_rows),
                      ('paired_seed_comparison.csv',paired_rows),('pose_contact_profiles.csv',all_profiles),('hydrogen_bond_candidates.csv',all_hbs),('atom_contacts.csv',all_contacts),('native_summary.csv',native_rows)]:uniform_csv(run/name,serialize(rows))
    expected_poses=500*sum(v['native_status']=='passed' for v in state['variants'])
    if len(all_metrics)!=expected_poses:raise ValueError('Candidate pose scope mismatch')
    report_data={'status':'complete','source_manifest_input_sha256':state['input_sha256'],'source_refinement_report_sha256':sha(ROOT/config['source_refinement']/'report.json'),
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [Path(__file__),ROOT/'scripts/docking/report_ensemble_docking.py',ROOT/'scripts/docking/audit_strain_contacts.py',ROOT/'scripts/docking/inspect_candidate_poses.py']},
        'candidate_poses':len(all_metrics),'valid_candidate_poses':sum(r['chemistry_geometry_valid'] for r in all_metrics),
        'no_severe_overlap_candidate_poses':sum(r['chemistry_geometry_valid'] and r['no_severe_overlap'] for r in all_metrics),
        'case_results':summaries,'native_results':native_rows,'winner_family_contact_exceptions':[r for r in all_winners if r['winner']['target_rmsd_A']>=cutoff or not r['winner']['Gln276_contact']],'new_docking_performed_by_report':False,
        'paired_penalty_delta_kcal_mol':interval([r['paired_penalty_delta_refined_minus_control_kcal_mol'] for r in paired_rows if r['paired_penalty_delta_refined_minus_control_kcal_mol']!=''])}
    write_report(run,state,report_data)
    outputs=[run/'report.md',run/'paired_recovery.pdf',*run.glob('*.csv'),run/'H_optimized_docked_geometries.sdf',*sorted((run/'poses').glob('*.sdf')),*sorted((run/'views').glob('*.png')),
             *[p for p in (run/'variants').rglob('*') if p.is_file() and 'raw' not in p.relative_to(run).parts]]
    report_data['output_sha256']={str(p.relative_to(run)):sha(p) for p in outputs};save_json(run/'analysis.json',report_data)
    state.update(status='complete' if report_data['valid_candidate_poses']==expected_poses and not any(r['strain_holds'] or r['winner_severe_overlap_seeds'] for r in summaries) else 'complete_with_quality_flags',
                 output_sha256={**report_data['output_sha256'],'analysis.json':sha(run/'analysis.json')})
    save_json(run/'experiment.json',state);print(json.dumps({'status':state['status'],'candidate_poses':expected_poses,'case_assessments':{r['variant_id']+'/'+r['member_id']:r['assessment'] for r in summaries}}),flush=True)


def write_report(run,state,result):
    lines=['# Fresh-seed redocking of the refined/control pair','',
        f"Executed **{state['executed_searches']} searches** from a predeclared maximum of 2,250: 750 native-control searches and up to 1,500 paired candidate searches. The two chemically identical inputs differ in their fixed geometry, and share candidate-6/39 provenance. Receptor grids, protonation, score and search limits remain unchanged.",'',
        '| Receptor | Native top-five / first-ranked recovery | Gate |', '|---|---|---|']
    for r in result['native_results']:lines.append(f"| {r['variant_id']} | {r['top5_recovered_seeds']}/5 / {r['first_ranked_recovered_seeds']}/5 | {r['gate']} |")
    lines += ['',
        f"Candidate QC: {result['valid_candidate_poses']}/{result['candidate_poses']} chemistry/geometry valid; {result['no_severe_overlap_candidate_poses']}/{result['candidate_poses']} also pass the existing severe-overlap screen.",'',
        '| Receptor | Input | Target-family top1 / top5 seeds | Any clean raw target seeds | Gln276 top1 / clean joint seeds | Winner MMFF penalty median [range], kcal/mol |',
        '|---|---|---|---:|---:|---|']
    for r in result['case_results']:
        e=r['winner_reference_penalty_kcal_mol'];value=f"{e['median']:.1f} [{e['minimum']:.1f}–{e['maximum']:.1f}]" if e else 'Held'
        lines.append(f"| {r['variant_id']} | {r['member_id']} | {r['top1_target_recovery_seeds']}/5 / {r['top5_target_recovery_seeds']}/5 | {r['any_clean_raw_target_recovery_seeds']}/5 | {r['Gln276_contact_top1_seeds']}/5 / {r['clean_target_and_Gln276_top1_seeds']}/5 | {value} |")
    successful=all(r['clean_target_and_Gln276_top1_seeds']>=4 for r in result['case_results'])
    paired=result['paired_penalty_delta_kcal_mol']
    lines += ['', '## Interpretation','']
    if successful:
        lines.append('Both prepared geometries recover the modeled family and its observed-atom Gln276 contact in at least 4/5 clean first-ranked poses under every qualified receptor. Re-preparation and fresh stochastic search therefore retain this family within the tested frozen geometries. This does not establish a candidate experimental pose or binding affinity.')
    else:
        lines.append('Family/contact recovery is inconsistent across at least one prepared-input/receptor combination. The separate family, contact and full-pocket quality counts above determine the failure; native success does not override candidate sensitivity.')
    if paired:
        lines += ['',f"Across the 15 matched seed/receptor winner pairs, the refined-minus-control MMFF penalty difference has median **{paired['median']:.2f} kcal/mol** (range {paired['minimum']:.2f} to {paired['maximum']:.2f}); negative values favor lower intrinsic deformation for the refined input. This describes the finite matched comparison, without treating receptor variants as independent biological replicates."]
    for exception in result['winner_family_contact_exceptions']:
        win=exception['winner'];wit=exception['best_target_family_pose']
        case=next(r for r in result['case_results'] if r['variant_id']==exception['variant_id'] and r['member_id']==exception['member_id'])
        evidence=next(r for r in case['family_witnesses'] if r['seed']==exception['seed'])
        lines += ['',f"**Ranking exception — {exception['variant_id']} / {exception['member_id']}, seed {exception['seed']}:** the first-ranked competing pose lies {win['target_rmsd_A']:.2f} Å from the target, loses the Gln276 contact, and has a {win['reference_penalty_kcal_mol']:.2f} kcal/mol intrinsic penalty. Its repaired-atom contacts are {', '.join(win['profile']['template_repaired_contact_atoms']) or 'none'}. The target family remains at distinct rank {evidence['target_matching_selected_distinct_ranks']}, only {evidence['best_target_score_gap_kcal_mol']:.2f} kcal/mol behind in docking score, with its contact retained and penalty {wit['reference_penalty_kcal_mol']:.2f} kcal/mol. This is a ranking failure rather than failure to sample the family. No threshold or score was changed to remove it."]
    lines += ['', 'The prepared refined penalty was about 9.9 kcal/mol. Post-docking penalties must be compared with that starting value as well as the unrefined control: preservation of the family/contact alone does not mean that the full local-refinement strain reduction survived.', '', '## Preparation and recovery definition','']
    for member in state['members']:
        c=member['checks'];lines.append(f"- **{member['member_id']}**: maximum receptor-frame preparation error {c['max_preparation_frame_error_A']:.4f} Å; prepared H-optimized MMFF reference penalty {c['sampled_reference_penalty_kcal_mol']:.2f} kcal/mol; Gln276 geometric contact retained.")
    lines += ['',
        'Meeko tether alignment applied a global rotation to both inputs. A proper rigid-body transform restored the original receptor frame after an internal all-heavy-atom fit below 0.001 Å. No internal deformation was repaired or hidden. Unique tether identity, true graph/stereochemistry, rigid amides, full coordinate-frame preservation and actual prepared polar-H contact geometry were checked. The preparation-only contact helper score slot is discarded and is not a docking score.','',
        'Each input receives 50 searches per seed for five fresh paired seeds under every native-qualified receptor. This is ordinary stochastic torsion search, without loading a prior population or adding contact/position restraints. The frozen rings, bond geometry and amide states are pose-derived: this tests recovery conditional on those geometries, not independent molecular-geometry generation. [AutoDock-GPU options](https://github.com/ccsb-scripps/AutoDock-GPU/blob/develop/README.md).','',
        'The common modeled-family reference is the checked refined SDF. All comparisons use symmetry-aware ligand-heavy-atom RMSD below 2 Å in the fixed receptor frame without fitting. Original-control-reference recovery is also tabulated to reveal cutoff sensitivity. At least 4/5 top-five seeds is the candidate family-recovery criterion; first-ranked support, observed Gln276 contacts and intrinsic energy are reported separately. Native controls retain the original ≥4/5 top-five, ≤2 Å gate, and failed receptors are excluded without replacement. This is a modeled-family consistency test rather than candidate pose-accuracy validation.','',
        'All valid raw poses are considered before distinct-pose ranking. A source-family-like clean raw pose can be present below rank five; raw recovery and score gaps are retained instead of inferring sampling failure from ranking alone. Chemistry, true 3D stereo, anchors, covalent distance, amide rigidity and original-grid bounds are checked. Selected winners and top-five/family witnesses receive full Cys277-backbone contact review using actual docked polar H atoms.','',
        '## Intrinsic-energy follow-up','',
        'Post-docking strain is measured by regenerating/optimizing hydrogens while fixing every docked heavy atom, with the same MMFF94 constant-dielectric capped-adduct model and fixed sampled reference used before refinement. No post-docking heavy-atom relaxation improves these diagnostic energies. Top-five representatives and raw target-family witnesses are included. Winner penalties and recovered-family penalties are kept separate when a competing family wins. Paired-seed deltas can compare different optimized poses and are not binding-free-energy differences. MMFF energies are never added to docking scores.','',
        '[Case recovery](case_summary.csv) · [Paired seeds](paired_seed_comparison.csv) · [All pose QC](pose_metrics.csv) · [Post-docking strain](post_docking_strain.csv) · [Raw contacts](atom_contacts.csv) · [Polar-H geometry](hydrogen_bond_candidates.csv) · [Preparation/input provenance](experiment.json) · [Pose figures](paired_recovery.pdf)','',
        '**Next step: compare the recovered 6/39 family with candidate 53 stereo 01 using the completed recovery, observed-contact and strain evidence, then update the shortlist with an explicit priority and remaining limitations.**','']
    (run/'report.md').write_text('\n'.join(lines))


if __name__=='__main__':main()
