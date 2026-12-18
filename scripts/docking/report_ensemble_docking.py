"""Check every ensemble pose and compare pooled and split geometry panels."""
import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, save_json, symmetry_rmsd, redact_paths
from dock_candidates import sha, verify_hashes, context_for, geometry_checks, receptor_data, grid_box, cluster_poses, uniform_csv
from prepare_candidate_adducts import plain_smiles
from prepare_ligand_ensemble import core_rmsd
from report_shortlist_followup import comparison_context, signature
from inspect_candidate_poses import receptor_context, inspect_one, read_atoms, plot_pose
from matplotlib.backends.backend_pdf import PdfPages
from dock_ligand_ensemble import native_gate

VIEWS=('combined','new_only','historical_only','new_core_01','new_core_02')


def belongs(record,view):
    if view=='combined':return True
    if view=='historical_only':return record['role']=='historical_reference_control'
    if view=='new_only':return record['role']=='new_ensemble_member'
    return record['role']=='new_ensemble_member' and record['member_id'].endswith(view.removeprefix('new_'))


def key(record):return record['score'],record['seed'],record['member_id'],record['pose_index']


def rmsd(first,second,context):
    return symmetry_rmsd(first,second,context['permutations'],context['ligand_indices'])


def top_by_seed(records,context,seeds,cutoff=2.0,top=5):
    # Rank all valid raw poses across inputs before selecting distinct poses.
    selected=[]
    for seed in seeds:
        candidates=[dict(r) for r in sorted(records,key=key) if r['seed']==seed]
        if not candidates:raise ValueError('A view has no valid poses for a seed')
        reps=cluster_poses(candidates,context,cutoff)
        for rank,index in enumerate(reps[:top],1):
            candidates[index]['rank']=rank;selected.append(candidates[index])
    return selected


def support(records,reference,context,cutoff):
    nearby=[r for r in records if rmsd(r['xyz'],reference,context)<cutoff]
    return {'top1':len({r['seed'] for r in nearby if r['rank']==1}),
            'top5':len({r['seed'] for r in nearby})}


def classify_panel_support(panel_support,quality_ok):
    if not quality_ok:return 'pose_quality_issue'
    if min(v['top1'] for v in panel_support.values())>=4:return 'finite_panel_agreement'
    if min(v['top5'] for v in panel_support.values())>=4:return 'ranking_sensitive'
    return 'geometry_or_sampling_sensitive'


def serialize(rows):
    return [{k:json.dumps(v) if isinstance(v,(dict,list)) else v for k,v in r.items()} for r in rows]


def load_product(run,state,ensemble,product,context,receptor,box):
    records=[];metrics=[];cached={}
    members={m['member_id']:m for m in ensemble['members'] if m['canonical_product_id']==product['product_id']}
    jobs=[j for j in state['plan'] if j['canonical_product_id']==product['product_id']]
    for job in jobs:
        member=members[job['member_id']]
        case={**product,'product_id':member['member_id'],'input_dir':member['input_dir']}
        own=context_for(case)
        path=run/member['member_id']/'raw'/f"seed_{job['seed']}.dlg"
        parsed=PDBQTMolecule.from_file(str(path),is_dlg=True)
        rebuilt=RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)
        if len(rebuilt)!=1 or rebuilt[0] is None:raise ValueError('Expected one docked adduct')
        mol=Chem.RemoveHs(rebuilt[0]);own_match=mol.GetSubstructMatch(own['molecule'],useChirality=True)
        canonical_match=mol.GetSubstructMatch(context['molecule'],useChirality=True)
        if plain_smiles(mol)!=product['canonical_product_smiles'] or len(own_match)!=mol.GetNumAtoms() or len(canonical_match)!=mol.GetNumAtoms():
            raise ValueError('Docked graph/stereochemistry or mapping changed')
        energies=parsed._pose_data['free_energies'];confs=list(mol.GetConformers())
        if len(energies)!=job['runs'] or len(confs)!=job['runs']:raise ValueError('Search/pose count mismatch')
        cached[(member['member_id'],job['seed'])]=(case,own,parsed,mol,own_match,canonical_match)
        for i,(conf,energy) in enumerate(zip(confs,energies),1):
            own_xyz=conf.GetPositions()[list(own_match)]
            checked=Chem.Mol(own['molecule']);checked.RemoveAllConformers();qc=Chem.Conformer(checked.GetNumAtoms())
            for atom,point in enumerate(own_xyz):qc.SetAtomPosition(atom,point)
            checked.AddConformer(qc);Chem.AssignStereochemistryFrom3D(checked,replaceExistingTags=True)
            issues,checks=geometry_checks(own,own_xyz,state['configuration']['evaluation'],receptor,box,checked.GetConformer())
            if plain_smiles(checked)!=product['canonical_product_smiles']:issues.append('3D_stereochemistry_changed')
            if not math.isfinite(float(energy)):issues.append('nonfinite_energy')
            row={'product_id':product['product_id'],'member_id':member['member_id'],'role':member['role'],
                 'assignment_id':member['assignment_id'],'seed':job['seed'],'pose_index':i,
                 'docking_score_kcal_mol':float(energy),'chemistry_geometry_valid':not issues,'issues':';'.join(issues),**checks}
            metrics.append(row)
            if not issues:
                records.append({'product_id':product['product_id'],'member_id':member['member_id'],'role':member['role'],
                    'assignment_id':member['assignment_id'],'seed':job['seed'],'pose_index':i,'score':float(energy),
                    'xyz':conf.GetPositions()[list(canonical_match)],'no_severe_overlap':checks['no_severe_overlap']})
    return records,metrics,cached


def profile_record(record,cached,receptor):
    case,own,parsed,mol,own_match,canonical_match=cached[(record['member_id'],record['seed'])]
    data,contacts,hbonds,own_xyz=inspect_one(case,own,record['seed'],record['pose_index'],parsed,mol,own_match,receptor,
                                          read_atoms(ROOT/case['input_dir']/'adduct_flex.pdbqt'))
    raw_to_canonical={atom:i for i,atom in enumerate(canonical_match)}
    own_to_canonical={i:raw_to_canonical[atom] for i,atom in enumerate(own_match)}
    for row in contacts+hbonds:row['ligand_atom_index']=own_to_canonical[row['ligand_atom_index']]
    data.update(product_id=record['product_id'],member_id=record['member_id'],role=record['role'],assignment_id=record['assignment_id'])
    return data,contacts,hbonds


def write_pose(path,context,records,aliases):
    writer=Chem.SDWriter(str(path))
    for record in records:
        mol=Chem.Mol(context['molecule']);mol.RemoveAllConformers();conf=Chem.Conformer(mol.GetNumAtoms())
        for i,p in enumerate(record['xyz']):conf.SetAtomPosition(i,p)
        mol.AddConformer(conf)
        mol.SetProp('candidate_aliases',json.dumps(aliases))
        mol.SetProp('_Name',f"{record['product_id']} | {record['member_id']} | seed {record['seed']} rank {record['rank']}")
        for k in ('product_id','member_id','role','assignment_id','seed','pose_index','score','rank'):mol.SetProp(k,str(record[k]))
        writer.write(mol)
    writer.close()


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run');args=parser.parse_args();run=ROOT/args.run
    manifest=run/'docking.json';state=json.loads(manifest.read_text())
    if state['status'] not in ('docking_complete_awaiting_analysis','complete','complete_with_quality_flags'):
        raise ValueError('All planned docking jobs must finish before analysis')
    verify_hashes(state['input_sha256'])
    for execution in state['executions']:
        if execution['exit_code']!=0:raise ValueError('Execution failed')
        verify_hashes({str((run/p).relative_to(ROOT)):h for p,h in execution['raw_sha256'].items()})
    if {j['job_id'] for j in state['plan']}!={e['job_id'] for e in state['executions']}:raise ValueError('Execution scope mismatch')
    native_gate(run,state)  # Rechecks the original metric without changing native preparation history.
    ensemble=json.loads((ROOT/state['source_ensemble']).read_text())
    followup=json.loads((ROOT/ensemble['source_followup']).read_text())
    verify_hashes(followup['input_sha256'])
    pilot_dir=ROOT/followup['source_pilot'];pilot=json.loads((pilot_dir/'docking.json').read_text())
    verify_hashes({str((pilot_dir/p).relative_to(ROOT)):h for p,h in pilot['output_sha256'].items()})
    sources={p['product_id']:p for p in followup['source_products']}
    config=state['configuration'];prep=ROOT/config['reference_preparation'];receptor=receptor_data(prep);box=grid_box(prep);rich_receptor=receptor_context(prep)
    cutoff=config['evaluation']['distinct_pose_rmsd_angstrom'];seeds=ensemble['configuration']['planned_docking']['seeds'];top=config['evaluation']['top_poses_per_seed']
    results=[];all_metrics=[];view_rows=[];winner_rows=[];profiles=[];hbonds=[];assignment_rows=[];core_pair_rows=[]
    (run/'views').mkdir(exist_ok=True);(run/'representatives').mkdir(exist_ok=True)
    with PdfPages(run/'leading_ensemble_poses.pdf', metadata={'CreationDate':None,'ModDate':None}) as pdf:
      for product in ensemble['products']:
        canonical=product['product_id'];context=comparison_context(context_for(sources[canonical]))
        records,metrics,cached=load_product(run,state,ensemble,product,context,receptor,box);all_metrics+=metrics
        views={view:top_by_seed([r for r in records if belongs(r,view)],context,seeds,cutoff,top) for view in VIEWS}
        combined_leader=min(views['combined'],key=key);new_leader=min(views['new_only'],key=key)
        old_result=next(p for p in pilot['product_results'] if p['product_id']==canonical);old_cluster=old_result['clusters'][0]
        old_path=pilot_dir/canonical/'poses'/f"seed_{old_cluster['representative_seed']}_top5.sdf"
        old=next(m for m in Chem.SDMolSupplier(str(old_path)) if int(m.GetProp('pose_index'))==old_cluster['representative_pose_index'])
        pilot_xyz=old.GetConformer().GetPositions()
        summaries={};quality=True;combined_hb=defaultdict(set);rebuilt_seeds=set()
        for view,selected in views.items():
            own_leader=min(selected,key=key);own_support=support(selected,own_leader['xyz'],context,cutoff)
            common=support(selected,combined_leader['xyz'],context,cutoff);new_common=support(selected,new_leader['xyz'],context,cutoff)
            summary={'product_id':canonical,'view':view,'raw_searches':sum(belongs(r,view) for r in metrics),
                     'valid_searches':sum(belongs(r,view) for r in records),'leading_family_top1_seeds':own_support['top1'],
                     'leading_family_top5_seeds':own_support['top5'],'combined_leader_top1_seeds':common['top1'],
                     'combined_leader_top5_seeds':common['top5'],'new_leader_top1_seeds':new_common['top1'],
                     'new_leader_top5_seeds':new_common['top5'],'best_score_kcal_mol':own_leader['score'],
                     'leading_member':own_leader['member_id'],'leader_to_pilot_rmsd_A':rmsd(own_leader['xyz'],pilot_xyz,context),
                     'pilot_family_top1_seeds':support(selected,pilot_xyz,context,cutoff)['top1']}
            summaries[view]=summary;view_rows.append(summary)
            write_pose(run/'representatives'/f'{canonical}__{view}_top5.sdf',context,selected,product['aliases'])
            for record in selected:
                if record['rank']!=1:continue
                row={k:v for k,v in record.items() if k!='xyz'}
                row.update(view=view,pilot_rmsd_A=rmsd(record['xyz'],pilot_xyz,context),
                           combined_leader_rmsd_A=rmsd(record['xyz'],combined_leader['xyz'],context),
                           new_leader_rmsd_A=rmsd(record['xyz'],new_leader['xyz'],context))
                winner_rows.append(row)
                if view not in ('combined','new_core_01','new_core_02'):continue
                data,contacts,hbs=profile_record(record,cached,rich_receptor);data['view']=view;profiles.append(data)
                hbonds.extend(dict(product_id=canonical,view=view,seed=record['seed'],member_id=record['member_id'],**h) for h in hbs)
                quality=quality and data['severe_overlap_pairs_including_Cys277']==0 and record['no_severe_overlap']
                if view=='combined':
                    if data['template_repaired_contact_atoms']:rebuilt_seeds.add(record['seed'])
                    for h in hbs:combined_hb[signature(h)].add(record['seed'])
            if view=='combined':
                data,contacts,hbs=profile_record(own_leader,cached,rich_receptor)
                plot_pose(context,own_leader['xyz'],rich_receptor,
                          f"{canonical} | pooled leader top1/top5 {own_support['top1']}/5, {own_support['top5']}/5 | score {own_leader['score']:.2f}",
                          hbs,contacts,run/'views'/f'{canonical}.png',pdf)
        panel_support={v:support(views[v],new_leader['xyz'],context,cutoff) for v in ('new_core_01','new_core_02')}
        assessment=classify_panel_support(panel_support,quality)
        first=min(views['new_core_01'],key=key);second=min(views['new_core_02'],key=key)
        for assignment in product['assignments']:
            selected=top_by_seed([r for r in records if r['assignment_id']==assignment['assignment_id']],context,seeds,cutoff,top)
            lead=min(selected,key=key);sup=support(selected,lead['xyz'],context,cutoff)
            pair_views={v:top_by_seed([r for r in records if r['assignment_id']==assignment['assignment_id'] and belongs(r,v)],context,seeds,cutoff,top)
                        for v in ('new_core_01','new_core_02')}
            pair_leaders={v:min(recs,key=key) for v,recs in pair_views.items()}
            common=min(pair_leaders.values(),key=key)
            pair_members={v:next(m for m in ensemble['members'] if m['member_id']==leader['member_id']) for v,leader in pair_leaders.items()}
            starts={v:Chem.SDMolSupplier(str(ROOT/m['input_dir']/'adduct_start.sdf'))[0].GetConformer().GetPositions() for v,m in pair_members.items()}
            core_pair_rows.append({'product_id':canonical,'assignment_id':assignment['assignment_id'],
                'local_start_core_rmsd_A':core_rmsd(starts['new_core_01'],starts['new_core_02'],product['fixed_core']),
                'docked_leader_rmsd_A':rmsd(pair_leaders['new_core_01']['xyz'],pair_leaders['new_core_02']['xyz'],context),
                'shared_leader_support':{v:support(recs,common['xyz'],context,cutoff) for v,recs in pair_views.items()},
                'best_scores_kcal_mol':{v:leader['score'] for v,leader in pair_leaders.items()},
                'input_MMFF94_singlepoint_kcal_mol':{v:m['singlepoint_MMFF94_kcal_mol'] for v,m in pair_members.items()}})
            assignment_hb=defaultdict(set);assignment_rebuilt=set();assignment_clashes=set()
            for record in selected:
                if record['rank']!=1:continue
                data,contacts,hbs=profile_record(record,cached,rich_receptor)
                data['view']=assignment['assignment_id'];profiles.append(data)
                hbonds.extend(dict(product_id=canonical,view=assignment['assignment_id'],seed=record['seed'],member_id=record['member_id'],**h) for h in hbs)
                if data['template_repaired_contact_atoms']:assignment_rebuilt.add(record['seed'])
                if data['severe_overlap_pairs_including_Cys277'] or not record['no_severe_overlap']:assignment_clashes.add(record['seed'])
                for h in hbs:assignment_hb[signature(h)].add(record['seed'])
            assignment_rows.append({'product_id':canonical,'assignment_id':assignment['assignment_id'],
                'top1_rebuilt_contact_seeds':len(assignment_rebuilt),'top1_severe_overlap_seeds':len(assignment_clashes),
                'persistent_hbonds':[{'signature':list(k),'seeds':len(v)} for k,v in sorted(assignment_hb.items()) if len(v)>=4],
                'raw_searches':sum(r['assignment_id']==assignment['assignment_id'] for r in metrics),
                'valid_searches':sum(r['assignment_id']==assignment['assignment_id'] for r in records),
                'leading_family_top1_seeds':sup['top1'],'leading_family_top5_seeds':sup['top5'],
                'best_score_kcal_mol':lead['score'],'leader_to_combined_rmsd_A':rmsd(lead['xyz'],combined_leader['xyz'],context)})
        results.append({'product_id':canonical,'aliases':product['aliases'],'assessment':assessment,
            'poses':len(metrics),'chemistry_geometry_valid_poses':len(records),
            'no_severe_overlap_poses':sum(r['no_severe_overlap'] for r in records),
            'combined_leading_family_top1_seeds':summaries['combined']['leading_family_top1_seeds'],
            'combined_leading_family_top5_seeds':summaries['combined']['leading_family_top5_seeds'],
            'shared_new_leader_panel_support':panel_support,
            'new_panel_leading_pose_rmsd_A':rmsd(first['xyz'],second['xyz'],context),
            'combined_best_score_kcal_mol':combined_leader['score'],
            'combined_leading_member':combined_leader['member_id'],
            'combined_leader_to_pilot_rmsd_A':rmsd(combined_leader['xyz'],pilot_xyz,context),
            'combined_top1_rebuilt_contact_seeds':len(rebuilt_seeds),
            'shared_top1_family_assignments':[r['assignment_id'] for r in core_pair_rows if r['product_id']==canonical and
                min(v['top1'] for v in r['shared_leader_support'].values())>=4],
            'combined_persistent_hbonds':[{'signature':list(k),'seeds':len(v)} for k,v in sorted(combined_hb.items()) if len(v)>=4],
            'winning_pose_quality_ok':quality,'views':summaries})
        print(f"Analyzed {canonical}: {len(records)}/{len(metrics)} valid; {assessment}",flush=True)
    for name,rows in [('pose_metrics.csv',all_metrics),('view_summary.csv',view_rows),('winning_poses.csv',winner_rows),
                      ('winning_pose_profiles.csv',profiles),('winning_pose_hbonds.csv',hbonds),('assignment_summary.csv',assignment_rows),('core_pair_summary.csv',core_pair_rows)]:
        uniform_csv(run/name,serialize(rows))
    if len(all_metrics)!=3000:raise ValueError('Expected exactly 3,000 candidate poses')
    write_report(run,state,results)
    paths=[run/'report.md',run/'leading_ensemble_poses.pdf',*run.glob('*.csv'),*sorted((run/'views').glob('*.png')),
           *sorted((run/'representatives').glob('*.sdf')),
           *sorted((run/'9BC2_native_control').glob('*.csv')),*sorted((run/'9BC2_native_control'/'poses').glob('*.sdf'))]
    source_paths=[Path(__file__),ROOT/'scripts/docking/inspect_candidate_poses.py',ROOT/'scripts/docking/report_shortlist_followup.py',
                  ROOT/'tools/9BC2/9BC2.cif',prep/'repair_atoms.csv',pilot_dir/'docking.json']
    output={'status':'complete','source_ensemble_sha256':sha(ROOT/state['source_ensemble']),
        'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in source_paths},
        'candidate_poses':len(all_metrics),'chemistry_geometry_valid_poses':sum(r['chemistry_geometry_valid'] for r in all_metrics),
        'no_severe_overlap_poses':sum(r['chemistry_geometry_valid'] and r['no_severe_overlap'] for r in all_metrics),
        'native_results':state['native_results'],'native_control_passed':state['native_control_passed'],
        'results':results,'output_sha256':{str(p.relative_to(run)):sha(p) for p in paths},'new_docking_performed_by_report':False}
    save_json(run/'analysis.json',output)
    state['status']='complete' if all(r['winning_pose_quality_ok'] for r in results) and output['chemistry_geometry_valid_poses']==3000 else 'complete_with_quality_flags'
    state['analysis_sha256']=sha(run/'analysis.json');state['output_sha256']={**output['output_sha256'],'analysis.json':sha(run/'analysis.json')}
    save_json(manifest,state)
    print(json.dumps({'status':state['status'],'assessments':Counter(r['assessment'] for r in results),'candidate_poses':3000,'native_poses':250}),flush=True)


def write_report(run,state,results):
    native=state['native_results'];success=sum(r['passed'] for r in native);top1=sum(r['top_ranked_rmsd_angstrom']<=2 for r in native)
    total=sum(r['poses'] for r in results);valid=sum(r['chemistry_geometry_valid_poses'] for r in results);clean=sum(r['no_severe_overlap_poses'] for r in results)
    pooled=sum(r['combined_leading_family_top1_seeds']>=4 for r in results)
    robust=sum(r['assessment']=='finite_panel_agreement' for r in results)
    lines=['# Balanced ligand-ensemble docking','',
        f'Completed **3,000 candidate searches plus 250 native-control searches**, using the Apple M3 Pro GPU and unchanged 9BC2 receptor/maps, score and search limits. The fresh native control passes **{success}/5** seeds under the original top-five, 2 Å criterion (minimum 4/5); first-ranked recovery is {top1}/5.','',
        f'Candidate chemistry/geometry QC: **{valid}/{total} valid**, **{clean}/{total} valid with no severe overlap** under the existing screen. All native poses also pass the original covalent geometry and stereochemistry checks.','',
        f'Pooled leading-family support reaches at least 4/5 seeds in **{pooled}/6 products**, while **{robust}/6** meet the diagnostic shared-leader criterion across both new geometry panels. Pooled convergence alone does not resolve starting-geometry dependence.','',
        '| Product | Combined leader top1 / top5 seeds | Shared new leader top1, core panels 1 / 2 | Panel-leader RMSD (Å) | Assessment |',
        '|---|---|---|---:|---|']
    for r in results:
        a=r['shared_new_leader_panel_support'];lines.append(f"| {r['product_id']} | {r['combined_leading_family_top1_seeds']}/5 / {r['combined_leading_family_top5_seeds']}/5 | {a['new_core_01']['top1']}/5 / {a['new_core_02']['top1']}/5 | {r['new_panel_leading_pose_rmsd_A']:.2f} | {r['assessment']} |")
    lines += ['',
        'Each product receives 100 searches per seed for five fresh seeds. Search counts are stratified equally by symmetry-distinct amide assignment, then by input member, retaining both historical preparations. The original and independent historical inputs remain provenance controls; candidate 6/39 aliases are not independent hits. Five distinct views pool all valid raw poses before score ranking and 2 Å symmetry-aware clustering: combined, new only, historical only, and separate core-01/core-02 panels. Per-assignment results and matched core-01/core-02 comparisons within each assignment are reported separately. The latter compare local starting-core RMSD, docked leading-pose RMSD, direct cross-panel support, docking scores and input MMFF energies; these energies remain separate quantities.','',
        'The two new panels each contain one geometry from every supported amide assignment. Their shared reference is the lowest-scoring new-input pose. `finite_panel_agreement` requires that reference family to be first-ranked in at least 4/5 seeds in both panels, plus clean inspected winners; `ranking_sensitive` requires top-five support in both. Otherwise the result remains geometry/sampling sensitive. This is a diagnostic consistency rule, not an experimental binding-validation gate. Core 01 is the lowest-MMFF geometry within the assignment; core 02 is the most geometrically separated retained geometry inside the energy window. The panels are deliberate contrasting samples, not random samples of equilibrium populations. This tests a finite panel, not all possible ring conformers or thermodynamic states. It does not require chemically different amide assignments to give identical poses.','',
        'All pose comparisons use ligand-heavy-atom RMSD in the fixed receptor frame with symmetry correction and no ligand fitting. Local preparation-core RMSD is a different metric. The 2 Å grouping is a consistency heuristic, not candidate pose accuracy; greedy clusters are not transitive. Direct distances to both the combined and new-input reference, and to the earlier pilot, appear in `winning_poses.csv`.','',
        '## Contacts and limitations','',
        '| Product | Amide assignments with shared top1 family across cores | Combined top1 seeds contacting rebuilt atoms | Persistent combined top1 geometric H-bond candidates |',
        '|---|---|---:|---|']
    for r in results:
        contacts='; '.join(f"atom {h['signature'][0]} {h['signature'][2]}:{h['signature'][3]} ({h['seeds']}/5; {h['signature'][4]})" for h in r['combined_persistent_hbonds']) or 'None at ≥4/5'
        lines.append(f"| {r['product_id']} | {', '.join(r['shared_top1_family_assignments']) or 'None'} | {r['combined_top1_rebuilt_contact_seeds']}/5 | {contacts} |")
    lines += ['',
        'Contacts use the existing atom-origin audit and actual docked polar hydrogens, including Cys277 backbone contacts and severe-overlap review. The covalent cap is excluded from noncovalent contact statistics. Combined, both new-panel and each amide-assignment pooled winner are inspected; the assignment summary includes persistent contacts and clash flags. H-bond candidates require the established distance/angle geometry; they do not measure interaction energy.','',
        'Increasing geometry coverage can expose alternative low-scoring states. Score comparisons across conformations remain heuristic; gas-phase MMFF preparation energies are not added to docking scores or treated as state probabilities. No scores establish candidate affinity, kinetics, selectivity or efficacy. Per-input budgets are smaller than the prior paired study, so changes in consistency do not isolate a geometry effect. Shared seeds are replication blocks, not independent estimates of conformer populations.','',
        '[View summary](view_summary.csv) · [Assignment summary](assignment_summary.csv) · [Matched core pairs](core_pair_summary.csv) · [All pose QC](pose_metrics.csv) · [Winning poses and distances](winning_poses.csv) · [Contact audit](winning_pose_profiles.csv) · [Pose figures](leading_ensemble_poses.pdf) · [Provenance and results](analysis.json)','',
        '**Next step: review the competing pose families and contact evidence, then choose a focused confirmation experiment for the remaining geometry or ranking sensitivity before prioritizing candidates.**','']
    if any(r['combined_top1_rebuilt_contact_seeds'] for r in results):
        next_step='Test Glu329 side-chain sensitivity for the recurring families that contact its rebuilt atoms, retaining state-specific families without those contacts as comparisons and rechecking native recovery for each receptor variant.'
    elif not robust:
        next_step='Evaluate ligand strain and contact persistence for matched competing core families within each amide assignment before selecting a focused confirmation run.'
    else:
        next_step='Evaluate ligand strain and receptor sensitivity for the families consistent across both geometry panels before prioritizing candidates.'
    lines[-2]='**Next step: '+next_step+'**'
    (run/'report.md').write_text('\n'.join(lines))


if __name__=='__main__':main()
