"""Report paired native-qualified Glu329 tip sensitivity without more docking."""
import argparse
import json
from collections import defaultdict
from pathlib import Path

from rdkit import Chem
from run_redocking import ROOT,save_json
from dock_candidates import sha,verify_hashes,context_for,receptor_data,grid_box,uniform_csv
from report_shortlist_followup import comparison_context,signature
from report_ensemble_docking import load_product,top_by_seed,support,key,rmsd,profile_record,write_pose,serialize
from inspect_candidate_poses import receptor_context,plot_pose
from matplotlib.backends.backend_pdf import PdfPages


def assess(baseline_source_top1,top1,top5,quality,raw_clean=None):
    if not quality:return 'pose_quality_issue'
    if baseline_source_top1<4:return 'baseline_source_family_not_reproduced'
    if top1[0]<4:return 'baseline_leading_family_inconsistent'
    if len(top1)<2:return 'no_native_qualified_alternative'
    if min(top1)>=4:return 'family_retained_across_tested_tips'
    if min(top5)>=4:return 'tip_dependent_ranking'
    if raw_clean is not None and min(raw_clean)>=4:return 'tip_dependent_ranking_beyond_top5'
    return 'tip_dependent_family_or_sampling'


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('run');args=parser.parse_args();run=ROOT/args.run
    state=json.loads((run/'experiment.json').read_text())
    if state['status'] not in ('docking_complete_awaiting_analysis','complete','complete_with_quality_flags'):raise ValueError('Docking is incomplete')
    verify_hashes(state['input_sha256'])
    for e in state['executions']:
        if e['exit_code']!=0:raise ValueError('An execution failed')
        verify_hashes({str((run/p).relative_to(ROOT)):h for p,h in e['raw_sha256'].items()})
    source=ROOT/state['configuration']['source_run'];ensemble=json.loads((ROOT/state['source_ensemble']).read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text());sources={p['product_id']:p for p in followup['source_products']}
    native_passed=[v for v in state['variants'] if v['native_status']=='passed'];seeds=state['configuration']['seeds'];cutoff=state['configuration']['evaluation']['distinct_pose_rmsd_angstrom']
    all_metrics=[];all_views=[];all_winners=[];all_profiles=[];all_hbonds=[];results=[];raw_rows=[];expected=0
    (run/'views').mkdir(exist_ok=True);(run/'poses').mkdir(exist_ok=True)
    with PdfPages(run/'sensitivity_poses.pdf',metadata={'CreationDate':None,'ModDate':None}) as pdf:
      for product in state['products']:
        canonical=product['product_id'];context=comparison_context(context_for(sources[canonical]))
        old=Chem.SDMolSupplier(str(source/'representatives'/f'{canonical}__combined_top5.sdf'))
        old_leader=min((m for m in old if m is not None),key=lambda m:float(m.GetProp('score')))
        old_xyz=old_leader.GetConformer().GetPositions();selected_by_variant={};baseline_refs={};profiles_by_variant={};quality=True
        for variant in native_passed:
            name=variant['variant_id'];prep=ROOT/variant['preparation_dir'];directory=run/'variants'/name
            plan=[{'canonical_product_id':m['canonical_product_id'],'member_id':m['member_id'],'seed':s,'runs':state['configuration']['candidate_runs_per_seed']}
                  for m in state['members'] for s in seeds]
            local_state={'configuration':state['configuration'],'plan':plan}
            records,metrics,cached=load_product(directory,local_state,{'members':state['members']},product,context,receptor_data(prep),grid_box(prep))
            expected+=200
            if len(metrics)!=200:raise ValueError('Expected two inputs × five seeds × 20 searches')
            all_metrics.extend(dict(variant_id=name,**r) for r in metrics)
            panels={'pooled':records,'core_01':[r for r in records if r['member_id'].endswith('core_01')],
                    'core_02':[r for r in records if r['member_id'].endswith('core_02')]}
            selections={p:top_by_seed(recs,context,seeds,cutoff,5) for p,recs in panels.items()};selected_by_variant[name]=selections
            rich=receptor_context(prep);counts=defaultdict(set);repaired=set();clashed=set();tip_contacts=set()
            for panel,selected in selections.items():
                lead=min(selected,key=key)
                if name=='baseline':baseline_refs[panel]=lead['xyz']
                base_support=support(selected,baseline_refs[panel],context,cutoff);old_support=support(selected,old_xyz,context,cutoff)
                raw_matches=[r for r in panels[panel] if rmsd(r['xyz'],baseline_refs[panel],context)<cutoff]
                clean_matches=[r for r in raw_matches if r['no_severe_overlap']]
                for seed in seeds:
                    matches=[r for r in raw_matches if r['seed']==seed]
                    clean=[r for r in clean_matches if r['seed']==seed]
                    ranked=sorted([r for r in panels[panel] if r['seed']==seed],key=key)
                    best=min(matches,key=key) if matches else None
                    raw_rows.append({'product_id':canonical,'variant_id':name,'panel':panel,'seed':seed,
                        'valid_poses':len(ranked),'baseline_matching_poses':len(matches),'baseline_matching_clean_poses':len(clean),
                        'minimum_direct_baseline_rmsd_A':min(rmsd(r['xyz'],baseline_refs[panel],context) for r in ranked),
                        'best_matching_score_kcal_mol':best['score'] if best else '',
                        'matching_minus_best_score_kcal_mol':best['score']-ranked[0]['score'] if best else ''})
                row={'product_id':canonical,'variant_id':name,'panel':panel,'valid_poses':len(panels[panel]),
                     'baseline_family_top1_seeds':base_support['top1'],'baseline_family_top5_seeds':base_support['top5'],
                     'baseline_family_any_pose_seeds':len({r['seed'] for r in raw_matches}),
                     'baseline_family_any_clean_pose_seeds':len({r['seed'] for r in clean_matches}),
                     'source_family_top1_seeds':old_support['top1'],'source_family_top5_seeds':old_support['top5'],
                     'best_score_kcal_mol':lead['score'],'leader_to_baseline_rmsd_A':rmsd(lead['xyz'],baseline_refs[panel],context),
                     'leader_to_source_rmsd_A':rmsd(lead['xyz'],old_xyz,context)}
                all_views.append(row)
                write_pose(run/'poses'/f'{canonical}__{name}__{panel}.sdf',context,selected,product['aliases'])
                for record in selected:
                    if record['rank']!=1:continue
                    base=next(r for r in selected_by_variant['baseline'][panel] if r['seed']==record['seed'] and r['rank']==1)
                    all_winners.append({k:v for k,v in dict(variant_id=name,panel=panel,**record,
                        paired_baseline_winner_rmsd_A=rmsd(record['xyz'],base['xyz'],context),
                        paired_baseline_score_delta_kcal_mol=record['score']-base['score'],
                        baseline_reference_rmsd_A=rmsd(record['xyz'],baseline_refs[panel],context)).items() if k!='xyz'})
                    if panel!='pooled':continue
                    data,contacts,hbs=profile_record(record,cached,rich);data.update(variant_id=name);all_profiles.append(data)
                    all_hbonds.extend(dict(product_id=canonical,variant_id=name,seed=record['seed'],**h) for h in hbs)
                    if data['template_repaired_contact_atoms']:repaired.add(record['seed'])
                    if any(c['receptor_residue']=='A329' and c['receptor_atom'] in ('CD','OE1','OE2') for c in contacts):tip_contacts.add(record['seed'])
                    if data['severe_overlap_pairs_including_Cys277'] or not record['no_severe_overlap']:clashed.add(record['seed'])
                    for h in hbs:counts[signature(h)].add(record['seed'])
                if panel=='pooled':
                    data,contacts,hbs=profile_record(lead,cached,rich)
                    plot_pose(context,lead['xyz'],rich,f'{canonical} | Glu329 {name} | score {lead["score"]:.2f}',hbs,contacts,run/'views'/f'{canonical}__{name}.png',pdf)
            quality=quality and not clashed
            profiles_by_variant[name]={'tip_contact_top1_seeds':len(tip_contacts),'rebuilt_contact_top1_seeds':len(repaired),
                'severe_overlap_top1_seeds':len(clashed),'persistent_hbonds':[{'signature':list(k),'seeds':len(v)} for k,v in sorted(counts.items()) if len(v)>=4]}
            print(f'Analyzed {canonical} / {name}: {len(records)}/{len(metrics)} valid',flush=True)
        rows=[r for r in all_views if r['product_id']==canonical and r['panel']=='pooled'];base=next(r for r in rows if r['variant_id']=='baseline')
        classification=assess(base['source_family_top1_seeds'],[r['baseline_family_top1_seeds'] for r in rows],
                              [r['baseline_family_top5_seeds'] for r in rows],quality,[r['baseline_family_any_clean_pose_seeds'] for r in rows])
        stable_panels=[]
        for panel in ('core_01','core_02'):
            panel_rows=[r for r in all_views if r['product_id']==canonical and r['panel']==panel]
            if len(panel_rows)>=2 and min(r['baseline_family_top1_seeds'] for r in panel_rows)>=4:stable_panels.append(panel)
        results.append({'product_id':canonical,'aliases':product['aliases'],'role':'pose_consistent_comparison' if canonical.endswith('053_site_01_stereo_01') else 'Glu329_contact_target',
            'assessment':classification,'receptor_stable_input_panels':stable_panels,'qualified_variants':[v['variant_id'] for v in native_passed],
            'pooled_views':rows,'contacts':profiles_by_variant,'quality_ok':quality})
    if len(all_metrics)!=expected:raise ValueError('Candidate scope mismatch')
    for name,rows in [('pose_metrics.csv',all_metrics),('view_summary.csv',all_views),('winning_poses.csv',all_winners),
                      ('winning_pose_profiles.csv',all_profiles),('winning_pose_hbonds.csv',all_hbonds),('raw_family_recovery.csv',raw_rows)]:uniform_csv(run/name,serialize(rows))
    write_report(run,state,results,all_metrics)
    native_paths=[p for p in (run/'variants').rglob('*') if p.is_file() and 'raw' not in p.relative_to(run).parts]
    outputs=[run/'report.md',run/'sensitivity_poses.pdf',*run.glob('*.csv'),*sorted((run/'views').glob('*.png')),*sorted((run/'poses').glob('*.sdf')),*native_paths]
    audit={'source_input_sha256':sha(run/'experiment.json'),'analysis_script_sha256':sha(Path(__file__)),
           'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in [Path(__file__),ROOT/'scripts/docking/report_ensemble_docking.py',ROOT/'scripts/docking/inspect_candidate_poses.py',ROOT/'scripts/docking/report_shortlist_followup.py']},
           'candidate_poses':len(all_metrics),'valid_candidate_poses':sum(r['chemistry_geometry_valid'] for r in all_metrics),
           'no_severe_overlap_candidate_poses':sum(r['chemistry_geometry_valid'] and r['no_severe_overlap'] for r in all_metrics),
           'results':results,'native_variants':state['variants'],'new_docking_performed_by_report':False,
           'output_sha256':{str(p.relative_to(run)):sha(p) for p in outputs}}
    # The mutable execution manifest is identified by its stable frozen inputs and raw execution hashes instead of a circular self-hash.
    audit.pop('source_input_sha256');audit['execution_input_sha256']=state['input_sha256']
    save_json(run/'analysis.json',audit)
    state['status']='complete' if all(r['quality_ok'] for r in results) and audit['valid_candidate_poses']==expected else 'complete_with_quality_flags'
    state['output_sha256']={**audit['output_sha256'],'analysis.json':sha(run/'analysis.json')};save_json(run/'experiment.json',state)
    print(json.dumps({'status':state['status'],'candidate_poses':expected,'assessments':{r['product_id']:r['assessment'] for r in results}}),flush=True)


def write_report(run,state,results,metrics):
    target_results=[r for r in results if r['role']=='Glu329_contact_target']
    comparison=next(r for r in results if r['role']=='pose_consistent_comparison')
    loss=all(len(r['pooled_views'])==3 and all(v['baseline_family_any_clean_pose_seeds']==0 for v in r['pooled_views'] if v['variant_id']!='baseline') for r in target_results)
    stable=len(comparison['pooled_views'])>=2 and all(v['baseline_family_top1_seeds']>=4 for v in comparison['pooled_views'])
    summary=('Both flagged original families were recovered under the baseline receptor but were absent from all clean raw search outputs under both alternate tips (0/5 seeds each). ' if loss else 'The paired receptor results are summarized below. ')
    if stable:summary+='The 53 stereo 01 comparison retained its leading family in at least 4/5 first-ranked seeds under every qualified receptor. '
    summary+='These results flag receptor-dependent pose hypotheses within the tested tip panel and finite search budget.'
    lines=['# Glu329 distal-tip sensitivity','',summary,'',
        f"Executed **{state['executed_searches']} searches** from a predeclared maximum of 2,550. The receptor panel contains the original preparation plus CCTBX library `mm-30` and `mp0` distal-tip alternatives. Only Glu329 CD/OE1/OE2 coordinates change in each PDBQT; charges, types and all observed protein coordinates are fixed. Protein-H HG2/HG3 rotate with the missing tip to preserve local geometry. No new protonation assignment or receptor-wide preparation is performed.",'',
        'Library chi1 is used to choose the family nearest the observed N–CA–CB–CG torsion. The observed CG remains fixed; only library chi2/chi3 targets are applied. The two alternatives were chosen using protein-only clash checks, without native or candidate coordinates or scores. These are constrained-tip hypotheses, not full experimentally observed rotamers or an exhaustive receptor ensemble. [CCTBX side-chain angle library](https://cctbx.github.io/mmtbx/mmtbx.rotamer.html).','',
        '| Receptor | Native top-five recovery | First-ranked recovery | Native gate |', '|---|---:|---:|---|']
    for v in state['variants']:lines.append(f"| {v['variant_id']} | {sum(r['passed'] for r in v['native_results'])}/5 | {sum(r['top_ranked_rmsd_angstrom']<=2 for r in v['native_results'])}/5 | {v['native_status']} |")
    lines += ['', 'Each native gate retains the original five-seed, 50-search-per-seed protocol, 2 Å top-five criterion and 4/5 minimum. Candidates run only for native-qualified receptors; failed receptors are reported and excluded without replacement.','',
        f"Candidate QC: **{sum(r['chemistry_geometry_valid'] for r in metrics)}/{len(metrics)}** poses pass chemistry/geometry checks; **{sum(r['chemistry_geometry_valid'] and r['no_severe_overlap'] for r in metrics)}/{len(metrics)}** also pass the severe-overlap screen.",'',
        '| Product | Receptor | Baseline-family top1 / top5 seeds | Baseline-family any clean pose seeds | Source-family top1 seeds | Rebuilt-tip contact seeds |',
        '|---|---|---|---:|---:|---:|']
    for r in results:
        for row in r['pooled_views']:
            name=row['variant_id'];lines.append(f"| {r['product_id']} | {name} | {row['baseline_family_top1_seeds']}/5 / {row['baseline_family_top5_seeds']}/5 | {row['baseline_family_any_clean_pose_seeds']}/5 | {row['source_family_top1_seeds']}/5 | {r['contacts'][name]['tip_contact_top1_seeds']}/5 |")
    lines += ['', '## Interpretation','']
    for r in results:lines.append(f"- **{r['product_id']}: {r['assessment']}** ({r['role']}).")
    lines += ['', '| Product | Input panels retaining their own baseline family across receptors (≥4/5 top1 each) |', '|---|---|']
    for r in results:lines.append(f"| {r['product_id']} | {', '.join(r['receptor_stable_input_panels']) or 'None'} |")
    lines += ['', 'Each input panel uses its own baseline reference; separate panel entries need not represent the same pose family. Stable alternative-input families remain hypotheses for strain/contact review even when the originally pooled winning family is tip-sensitive. This experiment flags particular pose families rather than excluding their parent compounds.']
    lines += ['',
        'For each product, two unchanged geometries from its previously winning amide assignment receive 20 searches each per seed. The same five fresh seeds, six ligand inputs, grid dimensions, docking score and other search limits are used across receptor variants. The stable 53 stereo 01 family is a comparison, not an affinity standard. This is a focused same-assignment experiment; it does not rerun the full amide ensemble or resolve its other geometry sensitivities. Five seeds at 20 runs per input provide a sensitivity screen; a 4-versus-3 split can reflect sampling variation. Retention/loss labels do not estimate statistical significance or equilibrium populations.','',
        'Every family comparison uses direct symmetry-aware ligand-heavy-atom RMSD below 2 Å in the fixed receptor frame without ligand fitting. Baseline-family support uses the fresh baseline leading pose; source-family support uses the prior ensemble leading pose. If the baseline does not reproduce the source family in at least 4/5 first-ranked seeds, or its own leading family lacks 4/5 first-ranked support, changes are not classified as a clean Glu329-specific effect. With source reproduction and clean winners, retained family means baseline-family first-ranked support in at least 4/5 seeds for all qualified tips; retained top-five support with changed ranking is reported separately.','',
        'Per-core tables and paired-seed winner distances show changes for identical ligand preparations. Paired score differences compare separately optimized poses, not fixed-pose interaction energies or affinity changes. Raw family recovery examines every valid search output, separately counting the subset without severe overlap. A family found in clean raw poses in at least 4/5 seeds under every receptor but absent from the top-five criterion is flagged as ranking beyond top five; its absence from selected poses alone is not evidence that it was never sampled. Geometric contacts use actual docked polar hydrogens and the original atom-origin audit; proximity to a modeled atom does not itself prove a favorable interaction.','',
        '[View and core summaries](view_summary.csv) · [Raw family recovery and score gaps](raw_family_recovery.csv) · [Paired winner distances](winning_poses.csv) · [All-pose QC](pose_metrics.csv) · [Contact audit](winning_pose_profiles.csv) · [Pose figures](sensitivity_poses.pdf) · [Provenance/results](analysis.json)','',
        '**Next step: assess ligand strain and persistent observed-atom contacts for the receptor-stable input families listed above before selecting a small confirmation shortlist.**','']
    (run/'report.md').write_text('\n'.join(lines))


if __name__=='__main__':main()
