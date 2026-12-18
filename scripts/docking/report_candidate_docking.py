"""Summarize an existing exploratory docking run without launching searches."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

from run_redocking import ROOT, save_json, write_csv, redact_paths


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    args=parser.parse_args()
    output=(ROOT/args.run).resolve()
    manifest=output/'docking.json'
    state=json.loads(manifest.read_text())
    if state['status'] not in ('complete','complete_with_errors'):
        raise ValueError('Wait for the docking batch to finish')
    first=state['products'][0]['product_id']
    first_seed=state['configuration']['seeds'][0]
    log=(output/first/'raw'/f'seed_{first_seed}.log').read_text()
    device_match=re.search(r'OpenCL device:\s*([^\n]+)',log)
    device=device_match.group(1).strip() if device_match else 'not recorded'
    for p,h in state['input_sha256'].items():
        if sha(ROOT/p)!=h:raise ValueError('Docking input changed: '+p)
    for p,h in state['output_sha256'].items():
        if sha(output/p)!=h:raise ValueError('Docking output changed: '+p)
    repair_path=ROOT/state['configuration']['reference_preparation']/'repair_atoms.csv'
    with repair_path.open() as handle:
        repaired_residues={'A'+r['residue'] for r in csv.DictReader(handle)}
    rows=[]
    for result in state['product_results']:
        first_cluster=result['clusters'][0] if result['clusters'] else {}
        bests=[r['best_score_kcal_mol'] for r in result['seed_results'] if r.get('best_score_kcal_mol') is not None]
        aliases=sorted({a['candidate_index'] for a in result['aliases']})
        label='/'.join(map(str,aliases))+' '+result['product_id'].split('_stereo_')[-1]
        repaired_contacts=[]
        if first_cluster:
            with (output/result['product_id']/'pose_metrics.csv').open() as handle:
                metrics=list(csv.DictReader(handle))
            best=next(r for r in metrics if int(r['seed'])==first_cluster['representative_seed']
                      and int(r['pose_index'])==first_cluster['representative_pose_index'])
            repaired_contacts=sorted(r.replace(' ','') for r in best['contact_residues_4A'].split(';')
                                     if r.replace(' ','') in repaired_residues)
        row={'product_id':result['product_id'],'candidate_ids':'/'.join(map(str,aliases)),
             'stereo_variant':result['product_id'].split('_stereo_')[-1], 'label':label,
             'status':result['status'],'ligand_heavy_atoms':result['ligand_heavy_atoms'],
             'poses':result['poses'],'chemistry_geometry_valid_poses':result['chemistry_geometry_valid_poses'],
             'no_severe_overlap_poses':result['no_severe_overlap_poses'],
             'best_score_kcal_mol':result['best_score_kcal_mol'],
             'median_seed_best_score_kcal_mol':result['median_seed_best_score_kcal_mol'],
             'best_seed_score_min':min(bests) if bests else None, 'best_seed_score_max':max(bests) if bests else None,
             'best_no_severe_overlap_score_kcal_mol':result['best_no_severe_overlap_score_kcal_mol'],
             'best_score_cluster_seed_support_top1':first_cluster.get('seed_support_top1',0),
             'best_score_cluster_seed_support_top5':result['best_score_cluster_seed_support_top5'],
             'largest_cluster_seed_support_top5':result['largest_cluster_seed_support_top5'],
             'best_pose_contacts_repaired_residues_4A':';'.join(repaired_contacts),
             'best_pose_severe_receptor_overlap_pairs':result['best_pose_severe_receptor_overlap_pairs']}
        rows.append(row)
    rows.sort(key=lambda r:(r['best_score_kcal_mol'] is None,r['best_score_kcal_mol'] or 0,r['product_id']))
    write_csv(output/'product_summary.csv',rows)
    plot_rows=[]
    for i,row in enumerate(rows,1):
        result=next(r for r in state['product_results'] if r['product_id']==row['product_id'])
        for seed in result['seed_results']:
            if seed.get('best_score_kcal_mol') is not None:
                plot_rows.append({'row':i,'label':row['label'],'seed':seed['seed'],
                                  'seed_best_score_kcal_mol':seed['best_score_kcal_mol'],
                                  'best_cluster_top1_seed_support':row['best_score_cluster_seed_support_top1']})
    write_csv(output/'seed_score_plot_data.csv',plot_rows)
    if plot_rows:
        proc=subprocess.run(['Rscript',str(ROOT/'scripts/docking/plot_candidate_docking.r'),
                             str(output/'seed_score_plot_data.csv'),str(output/'seed_score_variability.pdf')],
                            cwd=ROOT,capture_output=True,text=True,timeout=60)
        if proc.returncode:raise RuntimeError(redact_paths(proc.stdout+proc.stderr))
    valid=sum(r['chemistry_geometry_valid_poses'] for r in rows)
    clean=sum(r['no_severe_overlap_poses'] for r in rows)
    total=sum(r['poses'] for r in rows)
    strong_top1=sum(r['best_score_cluster_seed_support_top1']>=4 for r in rows)
    strong_top5=sum(r['best_score_cluster_seed_support_top5']>=4 for r in rows)
    technical_errors=[r['product_id'] for r in rows if r['status']!='complete']
    repaired_proximity=sum(bool(r['best_pose_contacts_repaired_residues_4A']) for r in rows)
    lines=['# Exploratory docking against 9BC2','',
           f"**{state['candidate_count']} reviewed candidates, {state['variant_records']} variant records, {state['unique_products']} unique adduct products.** "
           f"Completed {len(state['executions'])} seed jobs / {total} searches with {state['configuration']['search']['runs_per_seed']} searches per seed and five fixed seeds.",'',
           f'Backend: AutoDock-GPU v1.6, OpenCL device **{device}**.','',
           f'Chemistry/geometry-valid poses: **{valid}/{total}**. Poses without severe overlaps under the defined cutoff: **{clean}/{total}**. '
           'Overlap counts are review flags, not unreported deletions. Both all-valid and no-severe-overlap scores are retained.','',
           f'The lowest-score cluster appears among first-ranked poses in at least four seeds for **{strong_top1}/{len(rows)} products**; '
           f'among top-five distinct poses for **{strong_top5}/{len(rows)} products**. These are exploratory consistency measures, not native RMSD accuracy tests.','',
           'Candidates 6 and 39 lead to the same two saturated adducts after their alkene geometry is removed. Each shared product was docked once; both candidate/variant provenance links remain in `variant_summary.csv` and pose SDF properties. Those aliases are not independent hits.','',
           f'The best-scored pose lies within 4 Å of a receptor residue with repaired sidechain atoms for **{repaired_proximity}/{len(rows)} products**. '
           'The affected residue IDs are recorded in `product_summary.csv`. This is residue-level proximity, not proof that the contact is specifically to a rebuilt atom; it identifies receptor-model sensitivity to inspect.','',
           '## Product results','',
           'Rows are ordered by the best reported AutoDock-GPU score for inspection. Different molecules and sizes are not calibrated into affinities by this ordering. '
           'Stereo numbers identify separate prepared configurations, not confidence rankings.','',
           '| Candidate(s) / stereo | Best score | Median seed-best | Lowest-score cluster: top 1 / top 5 seeds | No severe overlap poses |',
           '| --- | ---: | ---: | --- | ---: |']
    fmt=lambda v:'—' if v is None else f'{v:.2f}'
    for r in rows:
        lines.append(f"| {r['candidate_ids']} / {r['stereo_variant']} | {fmt(r['best_score_kcal_mol'])} | "
                     f"{fmt(r['median_seed_best_score_kcal_mol'])} | {r['best_score_cluster_seed_support_top1']}/5 / "
                     f"{r['best_score_cluster_seed_support_top5']}/5 | {r['no_severe_overlap_poses']}/{r['poses']} |")
    lines+=['','Scores are reported in kcal/mol using the original engine scoring function. They do not estimate reaction rates or establish potency.','',
            '[Best docking score per seed: standalone figure (PDF)](seed_score_variability.pdf). Ranges describe search variability, not confidence intervals.','',
            '## Pose quality and interpretation','',
            '- Chemical graph, stereochemistry, fixed protein CA/CB anchors, covalent sulfur–beta bond, rigid-amide geometry, and map bounds are checked for every reconstructed pose. Invalid poses remain in pose metrics with reasons and are excluded from clustering/selected SDFs.',
            '- Severe nonbonded overlaps use heavy-atom vdW overlap greater than 1 Å. Receptor counts exclude covalently linked Cys277; intraligand counts exclude atom pairs separated by three or fewer bonds. This coarse screen is not a complete energetic or chemical validation.',
            '- Pose agreement uses symmetry-corrected inhibitor-heavy-atom RMSD within each product, in the fixed receptor frame, without superposition. The 2 Å cutoff measures clustering; no candidate has a known native pose for an accuracy test.',
            '- Per-seed top-five distinct poses are saved under each product’s `poses/`. `pose_metrics.csv` retains every reconstructed pose, `seed_metrics.csv` records independent-seed results, and `cluster_metrics.csv` gives cross-seed agreement.',
            '- The receptor, maps, executable, and candidate inputs are hashed and shared with the passed 9BC2 native reference. The reduced ten-search exploratory budget is recorded explicitly; candidates are not assigned the native benchmark’s 4/5 recovery pass/fail label.',
            '- Rigid-receptor assumptions, repaired sidechains, His335 HIP, omitted waters, input protonation states, single starting amide rotamers, original-score ranking limits, and limited sampling remain. The deferred candidates were not docked.',
            '', '## Next interpretation step','',
            'Inspect representative poses and their contacts in the consistent clusters, especially score outliers or products whose best-scored pose has overlaps or poor seed agreement. Any larger follow-up should preserve stereoisomer identity, consider preparation sensitivity, and avoid treating duplicate aliases or raw docking-score order as independent biological evidence.','']
    if technical_errors:lines+=['Technical execution/analysis errors: '+', '.join(technical_errors)+'.','']
    (output/'report.md').write_text('\n'.join(lines))
    summary={'source_docking_manifest':str(manifest.relative_to(ROOT)), 'source_docking_manifest_sha256':sha(manifest),
             'report_script_sha256':sha(__file__), 'plot_script_sha256':sha(ROOT/'scripts/docking/plot_candidate_docking.r'),
             'candidate_count':state['candidate_count'],'variant_records':state['variant_records'],'unique_products':state['unique_products'],
             'opencl_device':device,
             'seed_jobs':len(state['executions']),'searches':total,'valid_poses':valid,'no_severe_overlap_poses':clean,
             'lowest_score_cluster_top1_four_seeds':strong_top1,'lowest_score_cluster_top5_four_seeds':strong_top5,
             'best_pose_near_repaired_residue_products':repaired_proximity,'repair_audit_sha256':sha(repair_path),
             'execution_or_analysis_errors':technical_errors,
             'output_sha256':{name:sha(output/name) for name in ('report.md','product_summary.csv','seed_score_plot_data.csv','seed_score_variability.pdf')}}
    save_json(output/'report.json',summary)
    print(json.dumps({k:v for k,v in summary.items() if k not in ('output_sha256',)},indent=2))


if __name__=='__main__':main()
