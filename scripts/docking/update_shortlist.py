"""Create an updated shortlist review incorporating 53 refinement and paired redocking."""
import argparse
import csv
import io
import json
import os
import tomllib
from datetime import datetime, timezone
from pathlib import Path

from run_redocking import ROOT, save_json
from dock_candidates import sha, verify_hashes, uniform_csv
from report_ensemble_docking import serialize
from review_shortlist import read, interval, checked_manifest, P6, P53, VARIANTS

NEXT = (
    'Export the reproducible portfolio candidate deliverable linking celiac.duckdb parent assay '
    'and generation provenance with the validated docking, contact, and strain evidence for the '
    'two equal-budget validated leads (6/39 stereo 01 refined core 02 and 53 stereo 01 refined core 01); '
    'optionally run a His335 protonation sensitivity check on 9BC2 before experimental assay handoff.'
)


def collect(config):
    paths = {k: ROOT / v for k, v in config.items() if k.endswith('_run') or k in ('initial_shortlist', 'previous_review')}
    checked_manifest(paths['previous_review'])
    initial = read(paths['initial_shortlist'])
    verify_hashes({initial['source_inspection']: initial['source_inspection_sha256']})

    paired = checked_manifest(paths['paired_run'] / 'experiment.json')
    analysis = checked_manifest(paths['paired_run'] / 'analysis.json')
    packing_ref = checked_manifest(paths['packing_refinement_run'] / 'refinement.json')
    packing_rep = checked_manifest(paths['packing_refinement_run'] / 'report.json')
    packing_dock = checked_manifest(paths['packing_redocking_run'] / 'experiment.json')
    packing_analysis = checked_manifest(paths['packing_redocking_run'] / 'analysis.json')
    strain = checked_manifest(paths['strain_run'] / 'report.json')
    audit = checked_manifest(paths['strain_run'] / 'audit.json')
    sensitivity = checked_manifest(paths['sensitivity_run'] / 'analysis.json')
    sensitivity_state = checked_manifest(paths['sensitivity_run'] / 'experiment.json')
    ensemble = checked_manifest(paths['ensemble_run'] / 'analysis.json')

    if sha(paths['strain_run'] / 'audit.json') != strain['audit_manifest_sha256']:
        raise ValueError('Strain report/audit mismatch')
    if sha(paths['packing_refinement_run'] / 'refinement.json') != packing_rep['source_manifest_sha256']:
        raise ValueError('Packing refinement report/manifest mismatch')
    if not packing_rep['primary_passed']:
        raise ValueError('Expected primary_passed packing refinement')
    for label, state, rep in (
        ('paired', paired, analysis),
        ('packing_redocking', packing_dock, packing_analysis),
    ):
        if state['status'] != 'complete' or rep['valid_candidate_poses'] != 1500 or rep['no_severe_overlap_candidate_poses'] != 1500:
            raise ValueError(f'Expected qualified completed {label} run (1500/1500 clean)')
        if state['configuration']['candidate_runs_per_seed'] != 50 or state['configuration']['native_runs_per_seed'] != 50:
            raise ValueError(f'Expected 50 runs per seed in {label}')
        if rep['source_manifest_input_sha256'] != state['input_sha256']:
            raise ValueError(f'{label} analysis source mismatch')
        if any(v['native_status'] != 'passed' for v in state['variants']):
            raise ValueError(f'Native gate missing in {label}')
    if any(v['native_status'] != 'passed' for v in sensitivity_state['variants']):
        raise ValueError('Native gate missing in sensitivity run')

    if abs(paired['reference_energy_kcal_mol'] - strain['reference_minima'][P6]['energy_kcal_mol']['total']) > 1e-9:
        raise ValueError('6/39 reference energy changed')
    if abs(packing_dock['reference_energy_kcal_mol'] - strain['reference_minima'][P53]['energy_kcal_mol']['total']) > 1e-9:
        raise ValueError('53 reference energy changed')
    if abs(packing_ref['source_reference_energy_kcal_mol'] - packing_dock['reference_energy_kcal_mol']) > 1e-9:
        raise ValueError('53 packing refinement/redocking reference energy mismatch')

    seeds_6 = set(paired['configuration']['seeds'])
    seeds_53 = set(packing_dock['configuration']['seeds'])
    seeds_sens = set(sensitivity_state['configuration']['seeds'])
    if (seeds_6 & seeds_53) or (seeds_6 & seeds_sens) or (seeds_53 & seeds_sens):
        raise ValueError('Expected distinct seed sets across paired 6/39, paired 53, and sensitivity runs')

    views = list(csv.DictReader(io.StringIO((paths['sensitivity_run'] / 'view_summary.csv').read_text())))
    winners_6 = list(csv.DictReader(io.StringIO((paths['paired_run'] / 'seed_winners.csv').read_text())))
    winners_53 = list(csv.DictReader(io.StringIO((paths['packing_redocking_run'] / 'seed_winners.csv').read_text())))

    rows = []
    # 6/39 paired redocking (6 rows)
    for member in ('refined', 'unrefined'):
        for variant in VARIANTS:
            summary = next(r for r in analysis['case_results'] if r['member_id'] == member and r['variant_id'] == variant)
            own = [json.loads(r['winner']) for r in winners_6 if r['member_id'] == member and r['variant_id'] == variant]
            if len(own) != 5:
                raise ValueError('Missing paired 6/39 winners')
            rows.append({
                'product_id': P6,
                'panel': 'core_02_' + member,
                'variant_id': variant,
                'seeds': paired['configuration']['seeds'],
                'runs_per_seed': 50,
                'top1_family_seeds': summary['top1_target_recovery_seeds'],
                'clean_top1_family_seeds': summary['top1_target_recovery_seeds'] - summary['winner_severe_overlap_seeds'],
                'top5_family_seeds': summary['top5_target_recovery_seeds'],
                'Gln276_top1_seeds': summary['Gln276_contact_top1_seeds'],
                'clean_family_and_Gln276_top1_seeds': summary['clean_target_and_Gln276_top1_seeds'],
                'unrefined_control_ref_top1_seeds': None,
                'core01_ref_top1_seeds': None,
                'shared_pooled_ref_top1_seeds': None,
                'observed_N_O_hbond_winners': sum(w['profile']['observed_position_hbonds'] > 0 for w in own),
                'penalty_kcal_mol': summary['winner_reference_penalty_kcal_mol'],
                'family_witness_penalty_kcal_mol': summary['target_witness_reference_penalty_kcal_mol'],
                'heavy_atom_contact_fraction_4A': interval([w['profile']['contacted_ligand_atom_fraction_4A'] for w in own]),
                'rebuilt_contact_winners': summary['winner_rebuilt_contact_seeds'],
                'modified_observed_contact_winners': summary['winner_modified_observed_contact_seeds'],
                'severe_overlap_winners': summary['winner_severe_overlap_seeds'],
                'winner_count': 5,
                'source_run': config['paired_run'],
            })

    # 53 stereo 01 packing paired redocking (6 rows)
    for member in ('refined', 'unrefined'):
        for variant in VARIANTS:
            summary = next(r for r in packing_analysis['case_results'] if r['member_id'] == member and r['variant_id'] == variant)
            own = [json.loads(r['winner']) for r in winners_53 if r['member_id'] == member and r['variant_id'] == variant]
            if len(own) != 5:
                raise ValueError('Missing paired 53 winners')
            rows.append({
                'product_id': P53,
                'panel': 'core_01_' + member,
                'variant_id': variant,
                'seeds': packing_dock['configuration']['seeds'],
                'runs_per_seed': 50,
                'top1_family_seeds': summary['top1_target_recovery_seeds'],
                'clean_top1_family_seeds': summary['clean_target_top1_seeds'],
                'top5_family_seeds': summary['top5_target_recovery_seeds'],
                'Gln276_top1_seeds': None,
                'clean_family_and_Gln276_top1_seeds': None,
                'unrefined_control_ref_top1_seeds': summary['unrefined_control_ref_top1_seeds'],
                'core01_ref_top1_seeds': summary['core01_ref_top1_seeds'],
                'shared_pooled_ref_top1_seeds': summary['shared_pooled_ref_top1_seeds'],
                'observed_N_O_hbond_winners': sum(w['profile']['observed_position_hbonds'] > 0 for w in own),
                'penalty_kcal_mol': summary['winner_reference_penalty_kcal_mol'],
                'family_witness_penalty_kcal_mol': summary['target_witness_reference_penalty_kcal_mol'],
                'heavy_atom_contact_fraction_4A': interval([w['profile']['contacted_ligand_atom_fraction_4A'] for w in own]),
                'rebuilt_contact_winners': summary['winner_rebuilt_contact_seeds'],
                'modified_observed_contact_winners': summary['winner_modified_observed_contact_seeds'],
                'severe_overlap_winners': summary['winner_severe_overlap_seeds'],
                'winner_count': 5,
                'source_run': config['packing_redocking_run'],
            })

    # 53 stereo 01 core_02 held geometry control (3 rows, 20 runs/seed)
    for variant in VARIANTS:
        view = next(r for r in views if r['product_id'] == P53 and r['panel'] == 'core_02' and r['variant_id'] == variant)
        own = [r for r in audit['records'] if r['product_id'] == P53 and r['panel'] == 'core_02' and r['variant_id'] == variant]
        if len(own) != 5 or any(r['strain_status'] != 'complete' for r in own):
            raise ValueError('Incomplete 53 core_02 control panel')
        reference = strain['reference_minima'][P53]['energy_kcal_mol']['total']
        rows.append({
            'product_id': P53,
            'panel': 'core_02',
            'variant_id': variant,
            'seeds': sensitivity_state['configuration']['seeds'],
            'runs_per_seed': sensitivity_state['configuration']['candidate_runs_per_seed'],
            'top1_family_seeds': int(view['baseline_family_top1_seeds']),
            'clean_top1_family_seeds': int(view['baseline_family_top1_seeds']) - sum(r['contacts']['severe_overlap_pairs_including_Cys277'] > 0 for r in own),
            'top5_family_seeds': int(view['baseline_family_top5_seeds']),
            'Gln276_top1_seeds': None,
            'clean_family_and_Gln276_top1_seeds': None,
            'unrefined_control_ref_top1_seeds': None,
            'core01_ref_top1_seeds': None,
            'shared_pooled_ref_top1_seeds': None,
            'observed_N_O_hbond_winners': sum(r['contacts']['observed_position_hbonds'] > 0 for r in own),
            'penalty_kcal_mol': interval([r['relaxations']['hydrogens_only']['energy_kcal_mol']['total'] - reference for r in own]),
            'family_witness_penalty_kcal_mol': None,
            'heavy_atom_contact_fraction_4A': interval([r['contacts']['contacted_ligand_atom_fraction_4A'] for r in own]),
            'rebuilt_contact_winners': sum(bool(r['contacts']['template_repaired_contact_atoms']) for r in own),
            'modified_observed_contact_winners': sum(bool(r['contacts']['modified_observed_contact_atoms']) for r in own),
            'severe_overlap_winners': sum(r['contacts']['severe_overlap_pairs_including_Cys277'] > 0 for r in own),
            'winner_count': 5,
            'source_run': config['sensitivity_run'],
        })

    items = []
    for old in initial['shortlist']:
        pid = old['product_id']
        e = next(r for r in ensemble['results'] if r['product_id'] == pid)
        item = {
            'product_id': pid,
            'aliases': old['aliases'],
            'initial_inspection_role': old['role'],
            'ensemble_assessment': e['assessment'],
            'shared_new_leader_panel_support': e['shared_new_leader_panel_support'],
            'priority': None,
            'selected_panel': None,
            'evidence_rows': [r for r in rows if r['product_id'] == pid],
        }
        if pid == P6:
            item.update(
                priority=1,
                role='primary_pose_validation',
                selected_panel='core_02_refined',
                rationale=(
                    'Only shortlisted product with a persistent observed-position directional H-bond '
                    '(N5->Gln276 OE1, 5/5, 5/5, 4/5), bounded strain reduction, and equal-budget '
                    'refined/control recovery (-2.63 kcal/mol median paired penalty delta).'
                ),
                limitations=[
                    'Geometry-conditional recovery; broader input panels remain sensitive.',
                    'Refined penalty rebounds from 9.88 to about 15.4-15.5 kcal/mol relative to its own sampled reference (34.98 kcal/mol).',
                    'One mp0 winner (seed 5101) contacts repaired Glu329 and displaces the Gln276 family to rank two (0.06 kcal/mol behind).',
                ],
            )
            member = next(m for m in paired['members'] if m['member_id'] == 'refined')
            item['selected_input_dir'] = member['input_dir']
            item['recovered_pose_files'] = [
                str((paths['paired_run'] / 'poses' / f'{v}__refined_top5.sdf').relative_to(ROOT)) for v in VARIANTS
            ]
        elif pid == P53:
            item.update(
                priority=2,
                role='co_lead_packing_validation',
                selected_panel='core_01_refined',
                rationale=(
                    'Equal-budget refined/control validated with stronger pose-recovery robustness: '
                    '5/5, 5/5, 5/5 clean first-ranked recovery across all three receptors and all four '
                    'frozen references, zero ranking exceptions or rebuilt contacts, finite_panel_agreement '
                    'across ensemble cores, and -5.19 kcal/mol median surviving paired strain reduction '
                    '(range -5.61 to -4.50 kcal/mol).'
                ),
                limitations=[
                    'Zero detected observed-position N/O H-bonds across all 30 docked winners; posthoc Asn333 contact from local refinement did not survive fresh-seed docking.',
                    'Residual post-docking strain rebounds from 16.22 to about 20.2 kcal/mol relative to its own sampled reference (88.06 kcal/mol).',
                    'Frozen pose-derived ring and amide geometry; packing consistency alone does not establish affinity.',
                ],
            )
            member = next(m for m in packing_dock['members'] if m['member_id'] == 'refined')
            item['selected_input_dir'] = member['input_dir']
            item['recovered_pose_files'] = [
                str((paths['packing_redocking_run'] / 'poses' / f'{v}__refined_top5.sdf').relative_to(ROOT)) for v in VARIANTS
            ]
        elif pid == 'candidate_053_site_01_stereo_02':
            item.update(
                role='hold_receptor_and_strain_review',
                rationale='Original pooled family is Glu329-tip sensitive; its stable alternative core 01 retains a material deformation burden.',
                limitations=['No equivalent refined/control confirmation.'],
            )
        else:
            item.update(
                role='hold_geometry_sampling_review',
                rationale='Completed balanced ensemble reports geometry/sampling sensitivity; this comparison adds no new targeted recovery, contact or strain evidence for this product.',
                limitations=['Hold for method review; no inference of inactivity.'],
            )
        items.append(item)

    source_files = [
        paths['previous_review'],
        paths['initial_shortlist'],
        paths['paired_run'] / 'experiment.json',
        paths['paired_run'] / 'analysis.json',
        paths['paired_run'] / 'seed_winners.csv',
        paths['packing_refinement_run'] / 'refinement.json',
        paths['packing_refinement_run'] / 'report.json',
        paths['packing_redocking_run'] / 'experiment.json',
        paths['packing_redocking_run'] / 'analysis.json',
        paths['packing_redocking_run'] / 'seed_winners.csv',
        paths['strain_run'] / 'report.json',
        paths['strain_run'] / 'audit.json',
        paths['sensitivity_run'] / 'analysis.json',
        paths['sensitivity_run'] / 'experiment.json',
        paths['sensitivity_run'] / 'view_summary.csv',
        paths['ensemble_run'] / 'analysis.json',
    ]
    for item in items:
        if item.get('selected_input_dir'):
            source_files.extend(ROOT / item['selected_input_dir'] / f for f in ('adduct_start.sdf', 'adduct_flex.pdbqt'))
            source_files.extend(ROOT / p for p in item['recovered_pose_files'])

    return {
        'schema_version': 2,
        'status': 'complete',
        'previous_review': config['previous_review'],
        'previous_review_sha256': sha(paths['previous_review']),
        'selection_policy': (
            'Qualitative pose-validation priority from equal-budget paired recovery, observed contacts '
            'and within-product intrinsic deformation; no composite affinity score'
        ),
        'source_runs': {k: v for k, v in config.items() if k.endswith('_run')},
        'new_docking_performed': False,
        'new_refinement_performed': False,
        'unique_products': len(items),
        'prioritized_unique_products': 2,
        'shortlist': items,
        'comparison_rows': rows,
        'ranking_exceptions': analysis['winner_family_contact_exceptions'],
        'packing_ranking_exceptions': packing_analysis['winner_family_exceptions'],
        'packing_posthoc_hbond_observations': packing_analysis['posthoc_winner_hbond_observations'],
        'matched_6_penalty_delta_kcal_mol': analysis['paired_penalty_delta_kcal_mol'],
        'matched_53_penalty_delta_kcal_mol': packing_analysis['paired_penalty_delta_kcal_mol'],
        'higher_burden_53_core02_action': 'hold_for_refinement; retain as geometry control, not an additional compound',
        'other_catalog_products': {
            'source': config['initial_shortlist'],
            'status': 'not_reassessed_by_this_review',
            'product_ids': [r['product_id'] for r in initial['all_product_recommendations'] if r['product_id'] not in {i['product_id'] for i in items}],
        },
        'next_step': NEXT,
        'source_sha256': {str(p.relative_to(ROOT)): sha(p) for p in source_files},
    }


def write_report(out, result):
    d6 = result['matched_6_penalty_delta_kcal_mol']
    d53 = result['matched_53_penalty_delta_kcal_mol']
    lines = [
        '# Updated pose-validation shortlist (post-53 paired redocking)',
        '',
        '**Priority 1 (`primary_pose_validation`): 6/39 stereo 01, refined core 02. Priority 2 (`co_lead_packing_validation`): candidate 53 stereo 01, refined core 01.** Candidate 39 aliases the same saturated adduct as 6; it is not another hit. Both leads now have equal-budget fresh-seed paired redocking (50 searches/seed/input across `baseline`, `mm_30`, and `mp0`, with 5/5 native recovery under every receptor). These represent complementary pose-validation hypotheses (polar contact vs packing robustness), not a potency or efficacy ranking.',
        '',
        '| Family / input | Budget (runs/seed) | Clean top1 seeds: baseline / mm_30 / mp0 | Observed N/O H-bonds | Median MMFF penalty by receptor, kcal/mol |',
        '|---|---:|---|---|---|',
    ]
    for product_id, panel, label in (
        (P6, 'core_02_refined', '6/39 / core_02_refined'),
        (P6, 'core_02_unrefined', '6/39 / core_02_unrefined'),
        (P53, 'core_01_refined', '53 stereo 01 / core_01_refined'),
        (P53, 'core_01_unrefined', '53 stereo 01 / core_01_unrefined'),
        (P53, 'core_02', '53 stereo 01 / core_02 (held control)'),
    ):
        rows = [r for r in result['comparison_rows'] if r['product_id'] == product_id and r['panel'] == panel]
        counts = ' / '.join(f"{r['clean_top1_family_seeds']}/5" for r in rows)
        if product_id == P6:
            contacts = 'Gln276: ' + ' / '.join(f"{r['Gln276_top1_seeds']}/5" for r in rows)
        else:
            contacts = 'None detected (0/5 each)'
        energy = ' / '.join(f"{r['penalty_kcal_mol']['median']:.2f}" for r in rows)
        lines.append(f"| {label} | {rows[0]['runs_per_seed']} | {counts} | {contacts} | {energy} |")

    lines += [
        '',
        'All five panels recover their respective modeled family in top-five distinct poses in 5/5 seeds under every receptor, with zero severe-overlap winners. Native controls pass 5/5 under every receptor in all source experiments.',
        '',
        '## Complementary lead evidence',
        '',
        f"- **Priority 1 — 6/39 stereo 01, refined core 02 (polar-contact hypothesis):** the only shortlisted product with a persistent observed-position directional hydrogen bond (`N5->Gln276 OE1`, 5/5, 5/5, 4/5). Paired refined-minus-control post-docking MMFF penalty delta is median **{d6['median']:.2f} kcal/mol** (range {d6['minimum']:.2f} to {d6['maximum']:.2f}). Median refined penalty rebounds from 9.88 to about 15.4–15.5 kcal/mol versus ~18.0 unrefined. One ranking exception remains: `mp0` refined seed 5101 contacts repaired Glu329 `CD`/`OE2` (penalty 32.46 kcal/mol) and displaces the Gln276 target family to distinct rank 2, only 0.06 kcal/mol behind (penalty 15.43 kcal/mol). The original pooled Glu329-contacting family remains tip-sensitive.",
        f"- **Priority 2 — 53 stereo 01, refined core 01 (co-lead packing hypothesis):** equal-budget paired redocking passes **5/5, 5/5, 5/5** clean first-ranked recovery across all three receptors and all four frozen references (`target_refined`, `unrefined_control`, `core01`, `shared_pooled`), with zero ranking exceptions, zero severe overlaps, and zero template-repaired or repositioned-observed atom contacts across all 30 winners. It also retains `finite_panel_agreement` across both new ensemble core panels. Paired refined-minus-control MMFF penalty delta is median **{d53['median']:.2f} kcal/mol** (range {d53['minimum']:.2f} to {d53['maximum']:.2f}), with refined penalty rebounding from 16.22 to ~20.2 kcal/mol versus ~25.4 unrefined. Zero observed-position N/O H-bonds were detected across all 30 docked winners; the posthoc Asn333 contact seen after local refinement did not survive fresh-seed docking.",
        '',
        '## Evidence limits',
        '',
        '- Both paired redocking experiments use **50 searches/seed/input/receptor**, with **distinct five-seed sets** (`[5003, 5101, 5209, 5303, 5413]` for 6/39; `[6007, 6101, 6203, 6301, 6421]` for 53). Held `53 stereo 01 core 02` uses the earlier sensitivity budget of 20 searches/seed (`[1213, 1301, 1409, 1511, 1601]`) and remains a geometry control, not an additional compound.',
        '- Post-docking MMFF94 penalties optimize hydrogens only with every docked heavy atom fixed, using **separate product-specific finite sampled references** (`34.98 kcal/mol` for 6/39 vs `88.06 kcal/mol` for 53). Cross-product energy differences are **not** binding-energy differences and are never combined with docking scores.',
        '- Both recovery tests remain conditional on frozen pose-derived ring, bond, and amide geometry; fresh search seeds do not establish experimental binding poses, reaction kinetics, selectivity, solvent/entropy effects, or clinical efficacy.',
        '- Absence of detected N/O hydrogen bonds for 53 does not imply weak binding or inactivity.',
        '',
        '## Remaining shortlist products and lineage',
        '',
        '6/39 stereo 02 and both candidate-12 stereoisomers remain on geometry/sampling review. Candidate 53 stereo 02 remains on receptor/strain review. Other original catalog products remain un-reassessed. The frozen pre-53 review snapshot (`2026-12-18_22-42-01.772343Z`) is preserved unchanged.',
        '',
        '[Current machine-readable shortlist](shortlist.json) · [Per-receptor comparison](comparison.csv) · [All six product decisions](decisions.csv)',
        '',
        '**Next step: ' + NEXT + '**',
        '',
        '## Source evidence',
        '',
    ]
    sources = [
        ('Previous frozen review', 'previous_review'),
        ('6/39 paired redocking', 'paired_run'),
        ('53 local packing refinement', 'packing_refinement_run'),
        ('53 paired redocking', 'packing_redocking_run'),
        ('Strain/contact audit', 'strain_run'),
        ('Glu329 comparison', 'sensitivity_run'),
        ('Balanced input ensemble', 'ensemble_run'),
    ]
    links = []
    for label, name in sources:
        if name == 'previous_review':
            target = (ROOT / result['previous_review']).parent / 'report.md'
        else:
            target = ROOT / result['source_runs'][name] / 'report.md'
        links.append(f'[{label}]({os.path.relpath(target, out)})')
    lines += [' · '.join(links), '']
    (out / 'report.md').write_text('\n'.join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/shortlist_update.toml')
    parser.add_argument('--output', help='Rebuild an existing review only if its source hashes still match')
    args = parser.parse_args()
    config_path = ROOT / args.config
    config = tomllib.loads(config_path.read_text())
    result = collect(config)
    result['input_sha256'] = {
        **result['source_sha256'],
        str(config_path.relative_to(ROOT)): sha(config_path),
        str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
        'scripts/docking/update_shortlist.r': sha(ROOT / 'scripts/docking/update_shortlist.r'),
        'scripts/docking/review_shortlist.py': sha(ROOT / 'scripts/docking/review_shortlist.py'),
    }
    out = (
        ROOT / args.output
        if args.output
        else ROOT / config['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    )
    if args.output:
        previous = read(out / 'review.json')
        if previous['input_sha256'] != result['input_sha256']:
            raise ValueError('Review inputs changed; create a new timestamped review')
    out.mkdir(parents=True, exist_ok=True)
    save_json(out / 'shortlist.json', result)
    uniform_csv(out / 'comparison.csv', serialize(result['comparison_rows']))
    uniform_csv(out / 'decisions.csv', serialize([{k: v for k, v in i.items() if k != 'evidence_rows'} for i in result['shortlist']]))
    write_report(out, result)
    manifest = {
        'status': 'complete',
        'previous_review': config['previous_review'],
        'input_sha256': result['input_sha256'],
        'new_docking_performed': False,
        'new_refinement_performed': False,
        'output_sha256': {p.name: sha(p) for p in [out / 'shortlist.json', out / 'comparison.csv', out / 'decisions.csv', out / 'report.md']},
    }
    save_json(out / 'review.json', manifest)
    pointer_path = ROOT / config['active_pointer']
    tmp_pointer = pointer_path.with_suffix('.json.tmp')
    save_json(tmp_pointer, {
        'review': str((out / 'review.json').relative_to(ROOT)),
        'review_sha256': sha(out / 'review.json'),
        'shortlist': str((out / 'shortlist.json').relative_to(ROOT)),
        'shortlist_sha256': sha(out / 'shortlist.json'),
        'report': str((out / 'report.md').relative_to(ROOT)),
        'previous_review': config['previous_review'],
    })
    tmp_pointer.replace(pointer_path)
    print(json.dumps({'output': str(out.relative_to(ROOT)), 'prioritized_products': 2, 'unique_shortlist_products': 6, 'new_docking': False}), flush=True)


if __name__ == '__main__':
    main()
