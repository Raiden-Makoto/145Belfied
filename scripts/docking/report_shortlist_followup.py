"""Compare paired starting preparations, fresh-seed poses, and contact persistence."""
import argparse
import csv
import json
from pathlib import Path
from collections import defaultdict

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, save_json, symmetry_rmsd
from dock_candidates import sha, verify_hashes, context_for, cluster_poses, uniform_csv
from inspect_candidate_poses import receptor_context, inspect_one, read_atoms
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def signature(h):
    return (h['ligand_atom_index'],h['direction'],h['receptor_residue'],h['receptor_atom'],h['receptor_origin'])


def classify_support(top1,top5,best_pair_rmsd,pilot_matches,quality_ok):
    if not quality_ok:return 'pose_quality_issue'
    if min(top1.values())>=4:
        # A shared distance cluster does not prove a new family: membership
        # relative to the pilot can disagree across starts near the cutoff.
        return 'reproduced_pilot_family' if min(pilot_matches.values())>=4 else 'cross_preparation_agreement'
    if min(top5.values())>=4:return 'ranking_sensitive'
    return 'preparation_sensitive' if best_pair_rmsd>=2 else 'sampling_inconsistent'


def comparison_context(context):
    # SD/PDBQT reconstruction may attach 3D tags to symmetric cage atoms that
    # are not true stereocenters. Preserve every real center, but do not let
    # representation-only tags suppress valid graph automorphisms.
    result=dict(context);mol=Chem.Mol(context['molecule'])
    real={i for i,_ in Chem.FindMolChiralCenters(mol,includeUnassigned=True)}
    cage_query=Chem.MolFromSmiles('C1C2CC3CC1CC(C2)C3')
    cage={i for match in mol.GetSubstructMatches(cage_query) for i in match}
    for atom in mol.GetAtoms():
        if atom.GetIdx() in cage and atom.GetIdx() not in real:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    permutations=mol.GetSubstructMatches(mol,uniquify=False,useChirality=True,maxMatches=10001)
    if not permutations or len(permutations)>=10001:raise ValueError('Comparison symmetry enumeration truncated')
    result.update(molecule=mol,permutations=np.asarray(permutations,dtype=int))
    return result


def preparation_differences(first,second):
    changes=[]
    for ids,a,b in zip(first['amides'],first['amide_angles'],second['amide_angles']):
        delta=abs((a-b+180)%360-180)
        if delta<=90:continue
        carbon,nitrogen=ids[1:3]
        neighbors=[atom.GetIdx() for atom in first['molecule'].GetAtomWithIdx(nitrogen).GetNeighbors() if atom.GetIdx()!=carbon]
        can_swap=len(neighbors)==2 and any(p[carbon]==carbon and p[nitrogen]==nitrogen and
                    p[neighbors[0]]==neighbors[1] and p[neighbors[1]]==neighbors[0] for p in first['permutations'])
        changes.append({'dihedral_atom_indices':ids,'original_angle_degrees':a,'independent_angle_degrees':b,
                        'circular_change_degrees':delta,'N_substituent_exchange_symmetry':bool(can_swap),
                        'interpretation':'Index-based flip can exchange equivalent N branches' if can_swap else 'Different frozen amide orientation for nonequivalent N branches'})
    return changes


def load_case(run,case,result,config,receptor):
    context=comparison_context(context_for(case));template=read_atoms(ROOT/case['input_dir']/'adduct_flex.pdbqt')
    with (run/case['product_id']/'pose_metrics.csv').open() as handle:metrics=list(csv.DictReader(handle))
    records=[];profiles=[];hbonds=[]
    for seed in config['seeds']:
        parsed=PDBQTMolecule.from_file(str(run/case['product_id']/'raw'/f'seed_{seed}.dlg'),is_dlg=True)
        molecule=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0])
        match=molecule.GetSubstructMatch(context['molecule'],useChirality=True)
        valid=[r for r in metrics if int(r['seed'])==seed and r['chemistry_geometry_valid']=='True']
        candidates=[]
        conformers=list(molecule.GetConformers())
        for row in valid:
            index=int(row['pose_index'])
            score=float(parsed._pose_data['free_energies'][index-1])
            if abs(score-float(row['docking_score_kcal_mol']))>1e-7:raise ValueError('Saved/raw score mismatch')
            candidates.append({'seed':seed,'pose_index':index,'score':score,
                'xyz':conformers[index-1].GetPositions()[list(match)],'condition':case['preparation_condition'],'case_id':case['product_id']})
        reps=cluster_poses(candidates,context,config['evaluation']['distinct_pose_rmsd_angstrom'])
        for rank,rep in enumerate(reps[:config['evaluation']['top_poses_per_seed']],1):
            record=candidates[rep];index=record['pose_index'];record['rank']=rank
            records.append(record)
            if rank!=1:continue
            data,contacts,hbs,coords=inspect_one(case,context,seed,index,parsed,molecule,match,receptor,template)
            if np.max(np.abs(coords-record['xyz']))>.001:raise ValueError('Contact and saved-pose coordinates disagree')
            data.update(condition=case['preparation_condition'],canonical_product_id=case['canonical_product_id'],case_id=case['product_id'])
            profiles.append(data)
            hbonds.extend(dict(condition=case['preparation_condition'],canonical_product_id=case['canonical_product_id'],
                               case_id=case['product_id'],seed=seed,pose_index=index,**h) for h in hbs)
    if len(profiles)!=len(config['seeds']):raise ValueError('A seed has no valid winning pose')
    return records,profiles,hbonds


def overlay(context,pilot,first,second,profile,title,path,pdf):
    receptor=profile['heavy'];center=context['initial'][context['n']]
    models=[('pilot',pilot,'#8d9399'),('original preparation',first,'#287bc0'),('independent preparation',second,'#de7b28')]
    joined=np.concatenate([p for _,p,_ in models])
    local=[a for a in receptor if np.min(np.linalg.norm(joined-a['xyz'],axis=1))<=5]
    fig,axes=plt.subplots(1,3,figsize=(15,6))
    for ax,(x,y) in zip(axes,[(0,1),(0,2),(1,2)]):
        for i,a in enumerate(local):
            for b in local[:i]:
                if a['residue']==b['residue'] and np.linalg.norm(a['xyz']-b['xyz'])<=1.85:
                    ax.plot([a['xyz'][x]-center[x],b['xyz'][x]-center[x]],
                            [a['xyz'][y]-center[y],b['xyz'][y]-center[y]],color='#d2d6d9',lw=.6,zorder=0)
        for label,xyz,color in models:
            for i,bond in enumerate(context['molecule'].GetBonds()):
                indices=[bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()]
                ax.plot(xyz[indices,x]-center[x],xyz[indices,y]-center[y],color=color,lw=1.6,
                        label=label if i==0 else None,alpha=.9)
        residues=defaultdict(list)
        for a in local:residues[a['resname']+' '+a['residue'].replace(' ','')].append(a['xyz'])
        for label,values in residues.items():
            point=np.mean(values,axis=0);ax.annotate(label,(point[x]-center[x],point[y]-center[y]),fontsize=5.5,color='#85898c')
        ax.set_aspect('equal',adjustable='datalim');ax.set_xlabel('XYZ'[x]+' offset from Cys277 CA (Å)');ax.set_ylabel('XYZ'[y]+' (Å)');ax.grid(alpha=.1)
    axes[0].legend(fontsize=7,loc='best');fig.suptitle(title,fontsize=10)
    fig.text(.5,.02,'All models stay in the fixed receptor frame; no ligand superposition. Projections can overlap atoms at different depths.',ha='center',fontsize=8)
    fig.tight_layout(rect=(0,.06,1,.94));pdf.savefig(fig);fig.savefig(path,dpi=130);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run',type=Path)
    args=parser.parse_args();run=(ROOT/args.run).resolve();manifest=run/'followup.json';state=json.loads(manifest.read_text())
    if state['status']!='complete':raise ValueError('Follow-up has not completed successfully')
    verify_hashes(state['input_sha256'])
    verify_hashes({str((run/p).relative_to(ROOT)):h for p,h in state['output_sha256'].items()})
    config=state['configuration'];pilot_dir=ROOT/state['source_pilot'];pilot=json.loads((pilot_dir/'docking.json').read_text())
    source_shortlist=json.loads((ROOT/state['source_shortlist']).read_text())
    receptor=receptor_context(ROOT/config['reference_preparation']);results=[];all_profiles=[];all_hbonds=[];score_rows=[]
    (run/'comparison_views').mkdir(exist_ok=True)
    with PdfPages(run/'leading_pose_comparison.pdf') as pdf:
      for original in state['source_products']:
        canonical=original['product_id'];context=comparison_context(context_for(original))
        old_result=next(r for r in pilot['product_results'] if r['product_id']==canonical);old_cluster=old_result['clusters'][0]
        old_path=pilot_dir/canonical/'poses'/f"seed_{old_cluster['representative_seed']}_top5.sdf"
        old_mol=next(m for m in Chem.SDMolSupplier(str(old_path)) if int(m.GetProp('pose_index'))==old_cluster['representative_pose_index'])
        pilot_xyz=old_mol.GetConformer().GetPositions();records=[];profiles=[];hbonds=[];case_results={}
        for condition in ('original','independent'):
            case=next(p for p in state['products'] if p['canonical_product_id']==canonical and p['preparation_condition']==condition)
            case_result=next(r for r in state['product_results'] if r['product_id']==case['product_id']);case_results[condition]=case_result
            recs,profs,hbs=load_case(run,case,case_result,config,receptor);records.extend(recs);profiles.extend(profs);hbonds.extend(hbs)
            for s in case_result['seed_results']:
                score_rows.append({'product_id':canonical,'condition':condition,'seed':s['seed'],
                                   'seed_best_score_kcal_mol':s['best_score_kcal_mol']})
        contexts={c:comparison_context(context_for(next(p for p in state['products'] if p['canonical_product_id']==canonical
                                    and p['preparation_condition']==c))) for c in ('original','independent')}
        amide_changes=preparation_differences(contexts['original'],contexts['independent'])
        representatives=cluster_poses(records,context,config['evaluation']['distinct_pose_rmsd_angstrom'])
        leader=records[representatives[0]];leading=[r for r in records if r['cluster']==1]
        top1={c:len({r['seed'] for r in leading if r['condition']==c and r['rank']==1}) for c in ('original','independent')}
        top5={c:len({r['seed'] for r in leading if r['condition']==c}) for c in ('original','independent')}
        bests={c:min([r for r in records if r['condition']==c],key=lambda r:(r['score'],r['seed'],r['pose_index'])) for c in top1}
        between=symmetry_rmsd(bests['original']['xyz'],bests['independent']['xyz'],context['permutations'],context['ligand_indices'])
        cutoff=config['evaluation']['distinct_pose_rmsd_angstrom']
        pilot_distances={c:[{'seed':r['seed'],'rmsd_angstrom':symmetry_rmsd(r['xyz'],pilot_xyz,context['permutations'],context['ligand_indices'])}
                            for r in records if r['condition']==c and r['rank']==1] for c in top1}
        pilot_matches={c:sum(r['rmsd_angstrom']<cutoff for r in distances) for c,distances in pilot_distances.items()}
        pilot_distance_ranges={c:{'min':min(r['rmsd_angstrom'] for r in distances),'max':max(r['rmsd_angstrom'] for r in distances)}
                               for c,distances in pilot_distances.items()}
        signatures={}
        for c in top1:
            counts=defaultdict(set)
            for h in hbonds:
                if h['condition']==c:counts[signature(h)].add(h['seed'])
            signatures[c]={k for k,v in counts.items() if len(v)>=4}
        common=signatures['original'] & signatures['independent']
        baseline=next(p for p in source_shortlist['shortlist'] if p['product_id']==canonical)['persistent_top1_hbonds']
        baseline_keys={signature(h) for h in baseline}
        quality=all(p['severe_overlap_pairs_including_Cys277']==0 for p in profiles)
        status=classify_support(top1,top5,between,pilot_matches,quality)
        repaired={c:sum(bool(p['template_repaired_contact_atoms']) for p in profiles if p['condition']==c) for c in top1}
        if status=='reproduced_pilot_family' and not any(repaired.values()):action='retain_for_orthogonal_followup'
        elif status in ('reproduced_pilot_family','cross_preparation_agreement'):action='inspect_family_and_receptor_sensitivity'
        elif status=='ranking_sensitive':action='resolve_competing_family_ranking'
        else:action='resolve_preparation_or_sampling_sensitivity'
        row={'product_id':canonical,'aliases':original['aliases'],'role':original['followup_role'],'assessment':status,
             'recommended_next_action':action,'best_scores':{c:bests[c]['score'] for c in top1},
             'between_preparation_leading_pose_rmsd_A':between,'pooled_leading_family_top1_seeds':top1,'pooled_leading_family_top5_seeds':top5,
             'pilot_family_top1_seeds':pilot_matches,'rebuilt_atom_contact_top1_seeds':repaired,
             'pilot_rmsd_top1_by_seed':pilot_distances,'pilot_rmsd_top1_ranges':pilot_distance_ranges,
             'persistent_contacts_shared_between_preparations':[list(k) for k in sorted(common)],
             'pilot_contacts_retained_between_preparations':len(baseline_keys & common),'pilot_contact_count':len(baseline_keys),
             'frozen_amide_orientation_changes':amide_changes,
             'nonequivalent_frozen_amide_orientation_changes':sum(not a['N_substituent_exchange_symmetry'] for a in amide_changes),
             'valid_poses':sum(r['chemistry_geometry_valid_poses'] for r in case_results.values()),
             'no_severe_overlap_poses':sum(r['no_severe_overlap_poses'] for r in case_results.values()),
             'total_poses':sum(r['poses'] for r in case_results.values())}
        results.append(row);all_profiles.extend(profiles);all_hbonds.extend(hbonds)
        title=f"{canonical}: {status}\nLeading-pose RMSD {between:.2f} Å; pooled-family top1 support A/B {top1['original']}/5, {top1['independent']}/5"
        overlay(context,pilot_xyz,bests['original']['xyz'],bests['independent']['xyz'],receptor,title,run/'comparison_views'/f'{canonical}.png',pdf)
    for name,rows in [('preparation_comparison.csv',results),('winning_pose_profiles.csv',all_profiles),
                      ('winning_pose_hbond_candidates.csv',all_hbonds),('fresh_seed_scores.csv',score_rows)]:
        uniform_csv(run/name,[{k:json.dumps(v) if isinstance(v,(dict,list)) else v for k,v in r.items()} for r in rows])
    write_report(run,state,results)
    summary={'source_followup_manifest':str(manifest.relative_to(ROOT)),'source_followup_sha256':sha(manifest),
             'report_script_sha256':sha(__file__),'contact_method_sha256':sha(ROOT/'scripts/docking/inspect_candidate_poses.py'),
             'new_docking_performed_by_report':False,'results':results,
             'output_sha256':{str(p.relative_to(run)):sha(p) for p in [run/'report.md',run/'leading_pose_comparison.pdf',
                 run/'preparation_comparison.csv',run/'winning_pose_profiles.csv',run/'winning_pose_hbond_candidates.csv',run/'fresh_seed_scores.csv',
                 *sorted((run/'comparison_views').glob('*.png'))]}}
    save_json(run/'comparison.json',summary)
    print(json.dumps({'run':str(run.relative_to(ROOT)),'assessments':{r['product_id']:r['assessment'] for r in results}},indent=2))


def write_report(run,state,results):
    counts=defaultdict(int)
    for r in results:counts[r['assessment']]+=1
    lines=['# Shortlist follow-up: paired preparation and sampling test','',
           f"**{state['unique_products']} unique adducts, two starting preparations, five fresh seeds per preparation, 50 searches per seed: {state['planned_searches']} searches.** Original and independently embedded inputs retain the same product graph, stereochemistry, receptor, scoring function and search limits. Seeds are paired between preparations and do not repeat the exploratory seeds.",'',
           f"**Outcome:** {counts['reproduced_pilot_family']} products reproduce the pilot under both preparations; "
           f"{counts['cross_preparation_agreement']} show cross-preparation agreement with unresolved pilot assignment; "
           f"{counts['preparation_sensitive']} are preparation-sensitive, {counts['ranking_sensitive']} ranking-sensitive, and "
           f"{counts['sampling_inconsistent']} sampling-inconsistent. Technical pose validity alone therefore does not support score-based prioritization of the shortlist.",'',
           'A pose family is called reproducible here when the lowest-score pooled family is first-ranked in at least four seeds under each preparation. This is a fixed consistency description, not a candidate-native RMSD accuracy test or a statistical probability. Contact screening retains the same conservative geometry and atom-origin definitions as the inspection.','',
           '| Product | Assessment | Leading-pose RMSD A–B | Pooled family top 1 seeds A / B | Pilot family top 1 seeds A / B | Best scores A / B |',
           '| --- | --- | ---: | --- | --- | --- |']
    for r in results:
        lines.append(f"| {r['product_id']} | {r['assessment']} | {r['between_preparation_leading_pose_rmsd_A']:.2f} Å | "
                     f"{r['pooled_leading_family_top1_seeds']['original']}/5 / {r['pooled_leading_family_top1_seeds']['independent']}/5 | "
                     f"{r['pilot_family_top1_seeds']['original']}/5 / {r['pilot_family_top1_seeds']['independent']}/5 | "
                     f"{r['best_scores']['original']:.2f} / {r['best_scores']['independent']:.2f} |")
    lines+=['','A = reviewed original preparation; B = independent ETKDG/MMFF preparation. RMSDs are symmetry-corrected parent-heavy-atom distances in the fixed receptor frame, without superposition. The full preparation audit records seeds, convergence, trans-secondary-amide checks and initial separation.', '',
            'Distance-cutoff grouping is not transitive: a pose can lie within 2 Å of another preparation and still lie outside 2 Å of the pilot. `cross_preparation_agreement` describes the tested preparations only; it does not establish a distinct new binding mode or unqualified pilot replication.','',
            '| Product | Winning-pose RMSD range to pilot: A | Winning-pose RMSD range to pilot: B |',
            '| --- | ---: | ---: |']
    for r in results:
        a,b=r['pilot_rmsd_top1_ranges']['original'],r['pilot_rmsd_top1_ranges']['independent']
        lines.append(f"| {r['product_id']} | {a['min']:.3f}–{a['max']:.3f} Å | {b['min']:.3f}–{b['max']:.3f} Å |")
    lines+=['',
            'The cross-preparation comparison removes representation-only tetrahedral tags at symmetric cage atoms while preserving actual stereocenters. Top-five representatives are recomputed from every QC-valid raw pose with the same 2 Å cutoff. Original engine outputs and per-condition analysis files remain unchanged. This avoids counting equivalent atom labelings as different pose families.','',
            '## Contact persistence and model exposure','',
            '| Product | Pilot directional contacts retained under both preparations | Top-one seeds near rebuilt atoms A / B | Pose QC valid / total |',
            '| --- | --- | --- | ---: |']
    for r in results:
        retained=f"{r['pilot_contacts_retained_between_preparations']}/{r['pilot_contact_count']}" if r['pilot_contact_count'] else 'No pilot contacts to test'
        lines.append(f"| {r['product_id']} | {retained} | {r['rebuilt_atom_contact_top1_seeds']['original']}/5 / "
                     f"{r['rebuilt_atom_contact_top1_seeds']['independent']}/5 | {r['valid_poses']}/{r['total_poses']} |")
    lines+=['','Hydrogen-bond candidates are geometric observations using the actual modeled polar hydrogens, not measured interaction energies. Lack of a detected protein contact does not establish inactivity. Rebuilt-atom proximity does not establish that a repair caused a pose.','',
            '## Frozen preparation differences','',
            'Both inputs have checked trans-like secondary amides. Tertiary amide orientations and rigid-ring conformations can still differ between independently minimized preparations. Index-based amide flips are recorded separately when an exact molecular symmetry can exchange the nitrogen substituents, to avoid calling equivalent branch labels different chemical rotamers.','',
            '| Product | Amide index flips >90° | Nonequivalent N-branch orientation changes |',
            '| --- | ---: | ---: |']
    for r in results:
        lines.append(f"| {r['product_id']} | {len(r['frozen_amide_orientation_changes'])} | {r['nonequivalent_frozen_amide_orientation_changes']} |")
    lines+=['','These changes are associated preparation differences, not controlled proof of the cause of a pose change. Meeko retains rigidified amides during docking; more random searches cannot enumerate a frozen bond orientation. [Meeko preparation options](https://meeko.readthedocs.io/en/develop/lig_cli_options.html), [advanced rigidification](https://apidocmeeko.readthedocs.io/en/latest/lig_prep_advanced.html). Further diagnosis should compare supported rotamers/ring conformers explicitly while retaining the same scoring protocol.','',
            '[Overlay of pilot and both new leading poses, one page per product](leading_pose_comparison.pdf). Individual PNGs are under `comparison_views/`. Seed-winning contact profiles and score distributions are saved as CSVs.','',
            '## How to use the outcome','',
            '- `reproduced_pilot_family`: the same family remains supported under deeper sampling and both starting preparations. This supports retaining the pose hypothesis for orthogonal evaluation, without establishing affinity or reaction kinetics.',
            '- `cross_preparation_agreement`: both tested preparations support a shared cluster, but comparison to the pilot is not reproduced under both. Inspect distances and contacts before assigning a binding mode; cutoff membership alone does not prove a new family.',
            '- `ranking_sensitive`: a common family is sampled across preparations but its score rank is not stable.',
            '- `preparation_sensitive` or `sampling_inconsistent`: the current inputs/search do not justify narrowing the shortlist using a single best pose or score.',
            '', 'The next corrective step is an explicit ensemble of supported amide rotamers and rigid-ring conformers, with the same chemistry, receptor, seeds and scoring protocol. This should separate geometry choices from search depth; another identical-input rerun cannot explore a bond that preparation kept rigid. This report launches no additional searches.', '',
            'No stereoisomer is silently dropped; candidates 6/39 remain shared-product provenance aliases. Candidate 53 remains a bulkier comparison. The lowest-scored pooled family is a descriptive reference, not a calibrated affinity choice. Scores can shift with frozen internal geometry even within the same product, and are uncalibrated across molecules. This test changes ligand preparation and sampling only: it does not test receptor protonation, repaired-sidechain alternatives, water, solvent free energy, or experimental inhibition. Any changed receptor model needs its native control assessed before score comparison.','']
    (run/'report.md').write_text('\n'.join(lines))


if __name__=='__main__':main()
