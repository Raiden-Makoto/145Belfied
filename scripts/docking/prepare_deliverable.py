"""Verify upstream manifests, export lead poses/views, and stage/finalize Deliverable #1."""
import argparse
import csv
import io
import json
import shutil
import tomllib
from pathlib import Path
from statistics import median
from rdkit import Chem

from run_redocking import ROOT, save_json, verify_benchmark_inputs
from dock_candidates import sha, verify_hashes
from review_shortlist import checked_manifest, P6, P53


def _select_baseline_leader(sdf_path, winners_csv, is_6):
    mols = [m for m in Chem.SDMolSupplier(str(sdf_path)) if m is not None and m.GetProp('rank') == '1']
    if len(mols) != 5:
        raise ValueError(f'Expected 5 baseline rank-1 winners in {sdf_path}, found {len(mols)}')
    best = min(mols, key=lambda m: (float(m.GetProp('score')), int(m.GetProp('seed')), int(m.GetProp('pose_index'))))
    seed = int(best.GetProp('seed'))
    pose_idx = int(best.GetProp('pose_index'))
    score = float(best.GetProp('score'))
    rows = list(csv.DictReader(io.StringIO(winners_csv.read_text())))
    match = next(
        json.loads(r['winner'])
        for r in rows
        if r['variant_id'] == 'baseline' and r['member_id'] == 'refined' and int(r['seed']) == seed
    )
    if int(match['pose_index']) != pose_idx:
        raise ValueError(f'SDF/CSV leader pose_index mismatch for seed {seed}')
    return best, {
        'seed': seed,
        'pose_index': pose_idx,
        'docking_score_kcal_mol': score,
        'reference_penalty_kcal_mol': float(match['reference_penalty_kcal_mol']),
        'Gln276_contact': bool(match['Gln276_contact']) if is_6 else None,
    }


def _export_pose(mol, dest, meta):
    out = Chem.Mol(mol)
    out.SetProp('_Name', f"{meta['product_id']} | priority {meta['priority']} | {meta['selected_panel']} | 9BC2 baseline seed {meta['seed']} pose {meta['pose_index']}")
    for k, v in meta.items():
        if v is not None:
            out.SetProp(k, json.dumps(v) if isinstance(v, (dict, list)) else str(v))
    dest.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(dest))
    writer.write(out)
    writer.close()


def stage(config_path, out_dir, staging_path):
    cfg = tomllib.loads(config_path.read_text())
    gen_run = ROOT / cfg['generation_run']
    run_id = gen_run.name
    shortlist_path = ROOT / cfg['active_shortlist']
    review_path = shortlist_path.parent / 'review.json'
    review = checked_manifest(review_path)
    shortlist = json.loads(shortlist_path.read_text())
    prev_review_path = ROOT / shortlist['previous_review']
    checked_manifest(prev_review_path)

    p6_dir = ROOT / cfg['paired_6_run']
    p53_dir = ROOT / cfg['paired_53_run']
    his_dir = ROOT / cfg['his335_run']

    p6_exp = checked_manifest(p6_dir / 'experiment.json')
    p6_ana = checked_manifest(p6_dir / 'analysis.json')
    p53_exp = checked_manifest(p53_dir / 'experiment.json')
    p53_ana = checked_manifest(p53_dir / 'analysis.json')
    his_exp = checked_manifest(his_dir / 'experiment.json')
    his_ana = checked_manifest(his_dir / 'analysis.json')

    for label, exp, ana in (
        ('paired_6', p6_exp, p6_ana),
        ('paired_53', p53_exp, p53_ana),
        ('his335', his_exp, his_ana),
    ):
        if exp['status'] != 'complete' or ana['valid_candidate_poses'] != 1500 or ana['no_severe_overlap_candidate_poses'] != 1500:
            raise ValueError(f'Expected complete 1500/1500 clean run for {label}')
        if any(v['native_status'] != 'passed' for v in exp['variants']):
            raise ValueError(f'Native gate failed in {label}')

    active_ref_path = ROOT / 'tools/docking/active_reference.json'
    active_ref = json.loads(active_ref_path.read_text())
    benchmark_path = ROOT / active_ref['benchmark']
    benchmark = json.loads(benchmark_path.read_text())
    if active_ref['entry'] != '9BC2' or not benchmark['passed'] or sha(benchmark_path) != active_ref['benchmark_sha256']:
        raise ValueError('Active 9BC2 native benchmark verification failed')
    verify_benchmark_inputs(benchmark)

    # Export representative 3D pose SDFs and orthographic views for both validated leads.
    poses_dir = out_dir / 'poses'
    views_dir = out_dir / 'views'
    poses_dir.mkdir(parents=True, exist_ok=True)
    views_dir.mkdir(parents=True, exist_ok=True)

    lead_files = {}
    lead_meta_by_pid = {
        P6: {
            'pose_rel': 'poses/priority1_6_39_stereo01_core02_refined_baseline_leader.sdf',
            'view_rel': 'views/priority1_6_39_baseline.png',
            'src_sdf': p6_dir / 'poses/baseline__refined_top5.sdf',
            'src_winners': p6_dir / 'seed_winners.csv',
            'src_view': p6_dir / 'views/baseline__refined.png',
            'his_lead_id': 'lead_6_39_refined',
            'exp': p6_exp,
            'ana': p6_ana,
            'is_6': True,
        },
        P53: {
            'pose_rel': 'poses/priority2_53_stereo01_core01_refined_baseline_leader.sdf',
            'view_rel': 'views/priority2_53_baseline.png',
            'src_sdf': p53_dir / 'poses/baseline__refined_top5.sdf',
            'src_winners': p53_dir / 'seed_winners.csv',
            'src_view': p53_dir / 'views/baseline__refined.png',
            'his_lead_id': 'lead_53_refined',
            'exp': p53_exp,
            'ana': p53_ana,
            'is_6': False,
        },
    }

    for pid, info in lead_meta_by_pid.items():
        item = next(x for x in shortlist['shortlist'] if x['product_id'] == pid)
        mol, leader = _select_baseline_leader(info['src_sdf'], info['src_winners'], info['is_6'])
        ref_energy = float(info['exp']['reference_energy_kcal_mol'])
        _export_pose(mol, out_dir / info['pose_rel'], {
            'product_id': pid,
            'candidate_aliases': [a['candidate_index'] for a in item['aliases']],
            'priority': item['priority'],
            'role': item['role'],
            'selected_panel': item['selected_panel'],
            'target_pdb': '9BC2',
            'receptor_variant': 'baseline_HIP',
            'seed': leader['seed'],
            'pose_index': leader['pose_index'],
            'docking_score_kcal_mol': round(leader['docking_score_kcal_mol'], 4),
            'reference_penalty_kcal_mol': round(leader['reference_penalty_kcal_mol'], 4),
            'mmff_reference_kcal_mol': round(ref_energy, 6),
            'caveat': 'Geometry-conditional pose hypothesis; not measured potency or efficacy',
        })
        shutil.copyfile(info['src_view'], out_dir / info['view_rel'])
        lead_files[pid] = leader

    shortlist_sha = sha(shortlist_path)
    his_sha = sha(his_dir / 'analysis.json')

    # Build 8 flat candidate-product evidence rows covering all 6 unique shortlist products.
    rows = []
    for item in shortlist['shortlist']:
        pid = item['product_id']
        aliases = sorted(item['aliases'], key=lambda a: int(a['candidate_index']))
        alias_indices = [int(a['candidate_index']) for a in aliases]
        alias_group = '/'.join(str(i) for i in alias_indices)
        is_lead = pid in lead_meta_by_pid

        base_stats = {}
        if is_lead:
            info = lead_meta_by_pid[pid]
            exp, ana = info['exp'], info['ana']
            paired_cases = {r['variant_id']: r for r in ana['case_results'] if r['member_id'] == 'refined'}
            glu_top1 = ' / '.join(
                f"{paired_cases[v]['clean_target_and_Gln276_top1_seeds'] if info['is_6'] else paired_cases[v]['clean_target_top1_seeds']}/5"
                for v in ('baseline', 'mm_30', 'mp0')
            )
            glu_top5 = ' / '.join(f"{paired_cases[v]['top5_target_recovery_seeds']}/5" for v in ('baseline', 'mm_30', 'mp0'))
            his_cases = {r['state']: r for r in his_ana['case_results'] if r['lead_id'] == info['his_lead_id']}
            his_top1 = ' / '.join(
                f"{his_cases[s]['clean_target_and_Gln276_top1_seeds'] if info['is_6'] else his_cases[s]['clean_target_top1_seeds']}/5"
                for s in ('HIP', 'HID', 'HIE')
            )
            deltas = his_ana['paired_state_deltas'][info['his_lead_id']]
            max_abs_shift = round(max(abs(float(deltas[s]['score_delta_kcal_mol']['median'])) for s in ('HID', 'HIE')), 4)

            if info['is_6']:
                obs_hb = 'N5->Gln276 OE1 (5/5, 5/5, 4/5 Glu329; 5/5, 5/5, 5/5 His335)'
                his_contact = '0/5'
                exc_text = 'mp0 refined seed 5101: repaired Glu329 CD/OE2 winner (penalty 32.46); Gln276 family rank 2 (+0.06 kcal/mol, penalty 15.43)'
            else:
                obs_hb = 'None detected (0/5 across all Glu329 and His335 states)'
                his_contact = '5/5 (<=4 A, 0/5 H-bond)'
                exc_text = 'None'

            win_rows = list(csv.DictReader(io.StringIO(info['src_winners'].read_text())))
            base_scores = [
                float(json.loads(r['winner'])['docking_score_kcal_mol'])
                for r in win_rows
                if r['variant_id'] == 'baseline' and r['member_id'] == 'refined'
            ]
            refined_member = next(m for m in exp['members'] if m['member_id'] == 'refined')
            pen_base = paired_cases['baseline']['winner_reference_penalty_kcal_mol']
            pen_all_min = min(paired_cases[v]['winner_reference_penalty_kcal_mol']['minimum'] for v in ('baseline', 'mm_30', 'mp0'))
            pen_all_max = max(paired_cases[v]['winner_reference_penalty_kcal_mol']['maximum'] for v in ('baseline', 'mm_30', 'mp0'))
            delta_med = float(ana['paired_penalty_delta_kcal_mol']['median'])

            base_stats = {
                'paired_budget_runs_per_seed': 50,
                'glu329_clean_top1': glu_top1,
                'glu329_top5': glu_top5,
                'his335_clean_top1': his_top1,
                'his335_max_abs_score_shift_kcal_mol': max_abs_shift,
                'observed_hbonds': obs_hb,
                'his335_contact_4a': his_contact,
                'baseline_docking_score_median_kcal_mol': round(float(median(base_scores)), 4),
                'mmff_reference_energy_kcal_mol': round(float(exp['reference_energy_kcal_mol']), 6),
                'prepared_refined_penalty_kcal_mol': round(float(refined_member['checks']['sampled_reference_penalty_kcal_mol']), 4),
                'post_docking_penalty_baseline_median_kcal_mol': round(float(pen_base['median']), 4),
                'post_docking_penalty_range_kcal_mol': f'{pen_all_min:.2f}-{pen_all_max:.2f}',
                'paired_penalty_delta_median_kcal_mol': round(delta_med, 4),
                'ranking_exceptions': exc_text,
                'representative_pose_file': info['pose_rel'],
                'representative_view_file': info['view_rel'],
            }
        else:
            base_stats = {
                'paired_budget_runs_per_seed': None,
                'glu329_clean_top1': None,
                'glu329_top5': None,
                'his335_clean_top1': None,
                'his335_max_abs_score_shift_kcal_mol': None,
                'observed_hbonds': None,
                'his335_contact_4a': None,
                'baseline_docking_score_median_kcal_mol': None,
                'mmff_reference_energy_kcal_mol': None,
                'prepared_refined_penalty_kcal_mol': None,
                'post_docking_penalty_baseline_median_kcal_mol': None,
                'post_docking_penalty_range_kcal_mol': None,
                'paired_penalty_delta_median_kcal_mol': None,
                'ranking_exceptions': None,
                'representative_pose_file': None,
                'representative_view_file': None,
            }

        for idx_pos, alias in enumerate(aliases):
            rows.append({
                'deliverable_id': cfg['deliverable_id'],
                'run_id': run_id,
                'product_id': pid,
                'candidate_index': int(alias['candidate_index']),
                'alias_group': alias_group,
                'is_saturated_alias': bool(idx_pos > 0),
                'priority': int(item['priority']) if item['priority'] is not None else None,
                'decision_role': item['role'],
                'selected_panel': item['selected_panel'],
                'ensemble_assessment': item['ensemble_assessment'],
                'target_pdb': '9BC2',
                'native_benchmark_gate': '5/5 (1.34-1.35 A)',
                **base_stats,
                'rationale': item['rationale'],
                'limitations': ' | '.join(item['limitations']),
                'source_shortlist_sha256': shortlist_sha,
                'source_his335_sha256': his_sha,
            })

    input_paths = [
        config_path,
        Path(__file__),
        ROOT / 'scripts/docking/export_deliverable.r',
        shortlist_path,
        review_path,
        prev_review_path,
        p6_dir / 'experiment.json',
        p6_dir / 'analysis.json',
        p6_dir / 'seed_winners.csv',
        p6_dir / 'poses/baseline__refined_top5.sdf',
        p6_dir / 'views/baseline__refined.png',
        p53_dir / 'experiment.json',
        p53_dir / 'analysis.json',
        p53_dir / 'seed_winners.csv',
        p53_dir / 'poses/baseline__refined_top5.sdf',
        p53_dir / 'views/baseline__refined.png',
        his_dir / 'experiment.json',
        his_dir / 'analysis.json',
        active_ref_path,
        benchmark_path,
    ]
    input_sha256 = {str(p.relative_to(ROOT)): sha(p) for p in input_paths}

    payload = {
        'config': cfg,
        'run_id': run_id,
        'rows': rows,
        'input_sha256': input_sha256,
        'native_benchmark': {
            'entry': '9BC2',
            'path': active_ref['benchmark'],
            'sha256': active_ref['benchmark_sha256'],
            'result': '5/5 top-five and top-1 (1.34-1.35 A)',
        },
        'source_runs': {
            'active_shortlist': cfg['active_shortlist'],
            'paired_6_run': cfg['paired_6_run'],
            'paired_53_run': cfg['paired_53_run'],
            'his335_run': cfg['his335_run'],
        },
        'his335_summary': {
            'native_gates': {r['state']: f"{r['top5_recovered_seeds']}/5 ({r['gate']})" for r in his_ana['native_results']},
            'valid_poses': his_ana['valid_candidate_poses'],
            'candidate_poses': his_ana['candidate_poses'],
            'exceptions': len(his_ana['winner_exceptions']),
        },
        'representative_leaders': {
            pid: {
                'pose_file': lead_meta_by_pid[pid]['pose_rel'],
                'view_file': lead_meta_by_pid[pid]['view_rel'],
                **lead_files[pid],
            }
            for pid in (P6, P53)
        },
        'other_catalog_products_count': len(shortlist['other_catalog_products']['product_ids']),
    }
    save_json(staging_path, payload)
    print(f"Staged Deliverable #1: {len(rows)} candidate rows covering {len(shortlist['shortlist'])} unique products; 2 representative poses exported.", flush=True)


def finalize(out_dir, staging_path, pointer_path=None):
    payload = json.loads(staging_path.read_text())
    cfg = payload['config']
    output_files = sorted(
        p for p in out_dir.rglob('*')
        if p.is_file() and p.name != 'deliverable.json'
    )
    manifest = {
        'deliverable_id': cfg['deliverable_id'],
        'run_id': payload['run_id'],
        'status': 'complete',
        'db_view': 'portfolio_candidates',
        'db_table': 'docking_shortlist_evidence',
        'unique_shortlist_products': 6,
        'shortlist_candidate_rows': len(payload['rows']),
        'prioritized_unique_leads': 2,
        'prioritized_candidate_rows': sum(r['priority'] is not None for r in payload['rows']),
        'other_catalog_products_count': payload['other_catalog_products_count'],
        'new_docking_performed': False,
        'new_refinement_performed': False,
        'native_benchmark': payload['native_benchmark'],
        'source_runs': payload['source_runs'],
        'his335_summary': payload['his335_summary'],
        'input_sha256': payload['input_sha256'],
        'output_sha256': {str(p.relative_to(out_dir)): sha(p) for p in output_files},
    }
    manifest_path = out_dir / 'deliverable.json'
    save_json(manifest_path, manifest)

    if pointer_path is not None:
        tmp_ptr = pointer_path.with_suffix('.json.tmp')
        save_json(tmp_ptr, {
            'deliverable_id': cfg['deliverable_id'],
            'manifest': str(manifest_path.relative_to(ROOT)),
            'manifest_sha256': sha(manifest_path),
            'report': str((out_dir / 'report.md').relative_to(ROOT)),
            'candidates_csv': str((out_dir / 'deliverable_candidates.csv').relative_to(ROOT)),
            'leads_csv': str((out_dir / 'deliverable_leads.csv').relative_to(ROOT)),
            'leads_smi': str((out_dir / 'deliverable_leads.smi').relative_to(ROOT)),
            'db_view': 'portfolio_candidates',
            'active_shortlist': cfg['active_shortlist'],
        })
        tmp_ptr.replace(pointer_path)
    rel_out = str(out_dir.relative_to(ROOT)) if out_dir.is_relative_to(ROOT) else '[external]/' + out_dir.name
    print(json.dumps({'output': rel_out, 'manifest_sha256': sha(manifest_path), 'files': len(output_files)}), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=('stage', 'finalize'), required=True)
    parser.add_argument('--config', default='runs/deliverable.toml')
    parser.add_argument('--out-dir', required=True)
    parser.add_argument('--staging', required=True)
    parser.add_argument('--pointer', help='Optional active_deliverable.json path to update on finalize')
    args = parser.parse_args()
    out_dir = Path(args.out_dir) if Path(args.out_dir).is_absolute() else (ROOT / args.out_dir)
    staging = Path(args.staging)
    if args.mode == 'stage':
        stage(ROOT / args.config, out_dir, staging)
    else:
        finalize(out_dir, staging, ROOT / args.pointer if args.pointer else None)


if __name__ == '__main__':
    main()
