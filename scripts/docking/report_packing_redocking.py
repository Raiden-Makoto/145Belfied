"""Evaluate fresh-seed recovery, sensitivity references, contacts, and post-docking MMFF burden for 53 stereo 01."""
import argparse
import json
from collections import defaultdict
from pathlib import Path
from statistics import median
import numpy as np
from rdkit import Chem
from matplotlib.backends.backend_pdf import PdfPages

from run_redocking import ROOT, save_json
from dock_candidates import sha, verify_hashes, context_for, receptor_data, grid_box, uniform_csv
from report_shortlist_followup import comparison_context
from report_ensemble_docking import load_product, top_by_seed, support, key, rmsd, profile_record, write_pose, serialize
from inspect_candidate_poses import receptor_context, plot_pose
from audit_strain_contacts import canonical_pose, relax
from prepare_ligand_ensemble import amide_model


def interval(values):
    return {'minimum': min(values), 'median': median(values), 'maximum': max(values)} if values else None


def classify_packing(top1, top5, raw, clean_top1):
    if top1 >= 4 and clean_top1 >= 4:
        return 'top_ranked_family_recovered'
    if top5 >= 4:
        return 'family_sampled_but_ranking_or_quality_sensitive'
    if raw >= 4:
        return 'family_sampled_beyond_top_five'
    return 'family_recovery_inconsistent'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run')
    args = parser.parse_args()
    run = ROOT / args.run
    state = json.loads((run / 'experiment.json').read_text())
    if state['status'] not in ('docking_complete_awaiting_analysis', 'complete', 'complete_with_quality_flags'):
        raise ValueError('Docking is incomplete')
    verify_hashes(state['input_sha256'])
    for e in state['executions']:
        if e['exit_code'] != 0:
            raise ValueError('Failed execution')
        verify_hashes({str((run / p).relative_to(ROOT)): h for p, h in e['raw_sha256'].items()})

    config = state['configuration']
    seeds = config['seeds']
    product = state['source_product']
    context = comparison_context(context_for(product))
    model = amide_model(context)
    cutoff = config['evaluation']['distinct_pose_rmsd_angstrom']
    expected = tuple(int(v) for v in state['expected_orbit'])
    audit = json.loads((ROOT / state['source_strain_audit'] / 'audit.json').read_text())
    strain_settings = audit['configuration']

    source_refs = {}
    for member in state['members']:
        mol = Chem.SDMolSupplier(str(ROOT / member['source_sdf']))[0]
        source_refs[member['member_id']] = mol.GetConformer().GetPositions()
    target = source_refs['refined']
    unrefined_control = source_refs['unrefined']
    core01_ref = np.asarray(state['family_references']['core01'])
    shared_pooled_ref = np.asarray(state['family_references']['shared_pooled'])

    summaries = []
    all_metrics = []
    all_winners = []
    all_hbs = []
    all_profiles = []
    all_contacts = []
    energy_rows = []
    paired_rows = []
    native_rows = []
    hbond_support = defaultdict(lambda: defaultdict(set))

    (run / 'poses').mkdir(exist_ok=True)
    (run / 'views').mkdir(exist_ok=True)
    energy_writer = Chem.SDWriter(str(run / 'H_optimized_docked_geometries.sdf'))
    with PdfPages(run / 'packing_recovery.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        for variant in state['variants']:
            name = variant['variant_id']
            native_pass = variant['native_status'] == 'passed'
            native_rows.append({
                'variant_id': name,
                'gate': variant['native_status'],
                'top5_recovered_seeds': sum(r['passed'] for r in variant['native_results']),
                'first_ranked_recovered_seeds': sum(r['top_ranked_rmsd_angstrom'] <= 2.0 for r in variant['native_results']),
                'first_ranked_rmsd_A': interval([r['top_ranked_rmsd_angstrom'] for r in variant['native_results']]),
            })
            if not native_pass:
                continue
            prep = ROOT / variant['preparation_dir']
            directory = run / 'variants' / name
            rich = receptor_context(prep)
            plan = [
                {'canonical_product_id': product['product_id'], 'member_id': m['member_id'], 'seed': seed, 'runs': 50}
                for m in state['members']
                for seed in seeds
            ]
            records, metrics, cached = load_product(
                directory, {'configuration': config, 'plan': plan}, {'members': state['members']}, product, context, receptor_data(prep), grid_box(prep)
            )
            all_metrics.extend(dict(variant_id=name, **r) for r in metrics)
            energy_cache = {}
            case_stats = {}
            witness_stats = {}

            def inspect_and_energy(record):
                identity = (record['member_id'], record['seed'], record['pose_index'])
                if identity in energy_cache:
                    return energy_cache[identity]
                profile, contacts, hbs = profile_record(record, cached, rich)
                observed_hbs = [h for h in hbs if h['receptor_origin'] == 'observed_position']
                data = {
                    'variant_id': name,
                    'member_id': record['member_id'],
                    'seed': record['seed'],
                    'pose_index': record['pose_index'],
                    'docking_score_kcal_mol': record['score'],
                    'target_rmsd_A': rmsd(record['xyz'], target, context),
                    'unrefined_control_rmsd_A': rmsd(record['xyz'], unrefined_control, context),
                    'core01_ref_rmsd_A': rmsd(record['xyz'], core01_ref, context),
                    'shared_pooled_ref_rmsd_A': rmsd(record['xyz'], shared_pooled_ref, context),
                    'no_severe_overlap_basic': record['no_severe_overlap'],
                    'observed_position_hbonds': len(observed_hbs),
                    'profile': profile,
                    'observed_hbond_list': observed_hbs,
                }
                try:
                    mol, checks = relax(canonical_pose(context, record['xyz']), context, model, expected, strain_settings, 'hydrogens_only')
                    data.update(
                        strain_status='complete',
                        H_optimized_MMFF_energy_kcal_mol=checks['energy_kcal_mol'],
                        reference_penalty_kcal_mol=checks['energy_kcal_mol']['total'] - state['reference_energy_kcal_mol'],
                    )
                    mol.SetProp('_Name', f"{name} {record['member_id']} seed {record['seed']} pose {record['pose_index']}")
                    for k in ('variant_id', 'member_id', 'seed', 'pose_index'):
                        mol.SetProp(k, str(data[k]))
                    mol.SetProp('candidate_aliases', json.dumps(product['aliases']))
                    energy_writer.write(mol)
                except Exception as error:
                    data.update(strain_status='held', strain_error=str(error))
                all_profiles.append({**{k: v for k, v in data.items() if k not in ('profile', 'observed_hbond_list')}, **profile})
                all_hbs.extend(
                    dict(variant_id=name, member_id=record['member_id'], seed=record['seed'], pose_index=record['pose_index'], **h)
                    for h in hbs
                )
                all_contacts.extend(
                    dict(variant_id=name, member_id=record['member_id'], seed=record['seed'], pose_index=record['pose_index'], **c)
                    for c in contacts
                )
                energy_rows.append({k: v for k, v in data.items() if k != 'observed_hbond_list'})
                energy_cache[identity] = data
                return data

            for member in state['members']:
                member_id = member['member_id']
                own = [r for r in records if r['member_id'] == member_id]
                selected = top_by_seed(own, context, seeds, cutoff, 5)
                write_pose(run / 'poses' / f'{name}__{member_id}_top5.sdf', context, selected, product['aliases'])
                recov = support(selected, target, context, cutoff)
                unrefined_recov = support(selected, unrefined_control, context, cutoff)
                core01_recov = support(selected, core01_ref, context, cutoff)
                pooled_recov = support(selected, shared_pooled_ref, context, cutoff)
                raw_seed_support = {r['seed'] for r in own if r['no_severe_overlap'] and rmsd(r['xyz'], target, context) < cutoff}

                winners = []
                target_best = []
                witness_rows = []
                winner_by_seed = {}
                witness_by_seed = {}
                for seed in seeds:
                    winner = next(r for r in selected if r['seed'] == seed and r['rank'] == 1)
                    win = inspect_and_energy(winner)
                    winners.append(win)
                    winner_by_seed[seed] = win
                    for h in win['observed_hbond_list']:
                        sig = (h['ligand_atom_index'], h['direction'], h['receptor_residue'], h['receptor_atom'], h['receptor_origin'])
                        hbond_support[(member_id, sig)][name].add(seed)
                    matching = [r for r in own if r['seed'] == seed and r['no_severe_overlap'] and rmsd(r['xyz'], target, context) < cutoff]
                    witness = min(matching, key=key) if matching else None
                    wit = inspect_and_energy(witness) if witness else None
                    witness_by_seed[seed] = wit
                    if wit:
                        target_best.append(wit)
                    witness_rows.append({
                        'variant_id': name,
                        'member_id': member_id,
                        'seed': seed,
                        'winner_pose_index': win['pose_index'],
                        'target_matching_raw_poses': len(matching),
                        'best_target_pose_index': wit['pose_index'] if wit else '',
                        'best_target_score_gap_kcal_mol': wit['docking_score_kcal_mol'] - win['docking_score_kcal_mol'] if wit else '',
                        'target_matching_selected_distinct_ranks': [
                            r['rank'] for r in selected if r['seed'] == seed and rmsd(r['xyz'], target, context) < cutoff
                        ],
                    })
                    all_winners.append({
                        'variant_id': name,
                        'member_id': member_id,
                        'seed': seed,
                        'winner': {k: v for k, v in win.items() if k != 'observed_hbond_list'},
                        'best_target_family_pose': {k: v for k, v in wit.items() if k != 'observed_hbond_list'} if wit else None,
                    })
                for record in selected:
                    inspect_and_energy(record)

                good = [r for r in winners if r.get('strain_status') == 'complete']
                wgood = [r for r in target_best if r.get('strain_status') == 'complete']
                clean_top1 = sum(
                    r['target_rmsd_A'] < cutoff and r['no_severe_overlap_basic'] and r['profile']['severe_overlap_pairs_including_Cys277'] == 0
                    for r in winners
                )
                row = {
                    'variant_id': name,
                    'member_id': member_id,
                    'valid_poses': len(own),
                    'requested_poses': 250,
                    'top1_target_recovery_seeds': recov['top1'],
                    'top5_target_recovery_seeds': recov['top5'],
                    'any_clean_raw_target_recovery_seeds': len(raw_seed_support),
                    'clean_target_top1_seeds': clean_top1,
                    'unrefined_control_ref_top1_seeds': unrefined_recov['top1'],
                    'unrefined_control_ref_top5_seeds': unrefined_recov['top5'],
                    'core01_ref_top1_seeds': core01_recov['top1'],
                    'core01_ref_top5_seeds': core01_recov['top5'],
                    'shared_pooled_ref_top1_seeds': pooled_recov['top1'],
                    'shared_pooled_ref_top5_seeds': pooled_recov['top5'],
                    'top5_recovery_criterion_passed': recov['top5'] >= 4,
                    'assessment': classify_packing(recov['top1'], recov['top5'], len(raw_seed_support), clean_top1),
                    'winner_reference_penalty_kcal_mol': interval([r['reference_penalty_kcal_mol'] for r in good]),
                    'target_witness_reference_penalty_kcal_mol': interval([r['reference_penalty_kcal_mol'] for r in wgood]),
                    'winner_observed_hbond_seeds': sum(r['observed_position_hbonds'] > 0 for r in winners),
                    'winner_severe_overlap_seeds': sum(
                        r['profile']['severe_overlap_pairs_including_Cys277'] > 0 or not r['no_severe_overlap_basic'] for r in winners
                    ),
                    'winner_rebuilt_contact_seeds': sum(bool(r['profile']['template_repaired_contact_atoms']) for r in winners),
                    'winner_modified_observed_contact_seeds': sum(bool(r['profile']['modified_observed_contact_atoms']) for r in winners),
                    'strain_holds': len(winners) - len(good),
                    'family_witnesses': witness_rows,
                }
                summaries.append(row)
                case_stats[member_id] = winner_by_seed
                witness_stats[member_id] = witness_by_seed
                leader = min(selected, key=key)
                profile, contacts, hbs = profile_record(leader, cached, rich)
                plot_pose(
                    context,
                    leader['xyz'],
                    rich,
                    f"{name} / {member_id}: target top1 {recov['top1']}/5, top5 {recov['top5']}/5 | core01 {core01_recov['top1']}/5 | pooled {pooled_recov['top1']}/5",
                    hbs,
                    contacts,
                    run / 'views' / f'{name}__{member_id}.png',
                    pdf,
                )
                print(
                    f"Analyzed {name} / {member_id}: target top1/top5 {recov['top1']}/5, {recov['top5']}/5; "
                    f"clean_top1 {clean_top1}/5; core01 top1 {core01_recov['top1']}/5; pooled top1 {pooled_recov['top1']}/5",
                    flush=True,
                )

            for seed in seeds:
                refined = case_stats['refined'][seed]
                control_win = case_stats['unrefined'][seed]
                ref_wit = witness_stats['refined'][seed]
                ctrl_wit = witness_stats['unrefined'][seed]
                paired_rows.append({
                    'variant_id': name,
                    'seed': seed,
                    'refined_target_rmsd_A': refined['target_rmsd_A'],
                    'unrefined_target_rmsd_A': control_win['target_rmsd_A'],
                    'refined_core01_rmsd_A': refined['core01_ref_rmsd_A'],
                    'unrefined_core01_rmsd_A': control_win['core01_ref_rmsd_A'],
                    'refined_shared_pooled_rmsd_A': refined['shared_pooled_ref_rmsd_A'],
                    'unrefined_shared_pooled_rmsd_A': control_win['shared_pooled_ref_rmsd_A'],
                    'refined_observed_hbonds': refined['observed_position_hbonds'],
                    'unrefined_observed_hbonds': control_win['observed_position_hbonds'],
                    'refined_reference_penalty_kcal_mol': refined.get('reference_penalty_kcal_mol', ''),
                    'unrefined_reference_penalty_kcal_mol': control_win.get('reference_penalty_kcal_mol', ''),
                    'paired_penalty_delta_refined_minus_control_kcal_mol': (
                        refined['reference_penalty_kcal_mol'] - control_win['reference_penalty_kcal_mol']
                        if 'reference_penalty_kcal_mol' in refined and 'reference_penalty_kcal_mol' in control_win
                        else ''
                    ),
                    'refined_target_witness_penalty_kcal_mol': ref_wit.get('reference_penalty_kcal_mol', '') if ref_wit else '',
                    'unrefined_target_witness_penalty_kcal_mol': ctrl_wit.get('reference_penalty_kcal_mol', '') if ctrl_wit else '',
                    'paired_target_witness_penalty_delta_kcal_mol': (
                        ref_wit['reference_penalty_kcal_mol'] - ctrl_wit['reference_penalty_kcal_mol']
                        if ref_wit and ctrl_wit and 'reference_penalty_kcal_mol' in ref_wit and 'reference_penalty_kcal_mol' in ctrl_wit
                        else ''
                    ),
                    'docking_score_delta_refined_minus_control_kcal_mol': (
                        refined['docking_score_kcal_mol'] - control_win['docking_score_kcal_mol']
                    ),
                })

    energy_writer.close()
    for fname, rows in [
        ('pose_metrics.csv', all_metrics),
        ('case_summary.csv', summaries),
        ('seed_winners.csv', all_winners),
        ('post_docking_strain.csv', energy_rows),
        ('paired_seed_comparison.csv', paired_rows),
        ('pose_contact_profiles.csv', all_profiles),
        ('hydrogen_bond_candidates.csv', all_hbs),
        ('atom_contacts.csv', all_contacts),
        ('native_summary.csv', native_rows),
    ]:
        uniform_csv(run / fname, serialize(rows))

    expected_poses = 500 * sum(v['native_status'] == 'passed' for v in state['variants'])
    if len(all_metrics) != expected_poses:
        raise ValueError('Candidate pose scope mismatch')

    passed_variants = [v['variant_id'] for v in state['variants'] if v['native_status'] == 'passed']
    hbond_observations = [
        {
            'member_id': member_id,
            'signature': list(sig),
            'support_by_receptor': {v: len(support_map[v]) for v in passed_variants},
            'persistent_in_all_qualified_receptors': all(len(support_map[v]) >= 4 for v in passed_variants),
        }
        for (member_id, sig), support_map in sorted(hbond_support.items())
    ]

    exceptions = [
        r
        for r in all_winners
        if r['winner']['target_rmsd_A'] >= cutoff
        or not r['winner']['no_severe_overlap_basic']
        or r['winner']['profile']['severe_overlap_pairs_including_Cys277'] > 0
    ]

    report_data = {
        'status': 'complete',
        'source_manifest_input_sha256': state['input_sha256'],
        'source_refinement_report_sha256': sha(ROOT / config['source_refinement'] / 'report.json'),
        'input_sha256': {
            str(p.relative_to(ROOT)): sha(p)
            for p in [
                Path(__file__),
                ROOT / 'scripts/docking/report_packing_redocking.r',
                ROOT / 'scripts/docking/report_ensemble_docking.py',
                ROOT / 'scripts/docking/audit_strain_contacts.py',
                ROOT / 'scripts/docking/inspect_candidate_poses.py',
            ]
        },
        'candidate_poses': len(all_metrics),
        'valid_candidate_poses': sum(r['chemistry_geometry_valid'] for r in all_metrics),
        'no_severe_overlap_candidate_poses': sum(r['chemistry_geometry_valid'] and r['no_severe_overlap'] for r in all_metrics),
        'reference_energy_kcal_mol': state['reference_energy_kcal_mol'],
        'reference_names': ['target_refined', 'unrefined_control', 'core01', 'shared_pooled'],
        'case_results': summaries,
        'native_results': native_rows,
        'winner_family_exceptions': exceptions,
        'posthoc_winner_hbond_observations': hbond_observations,
        'new_docking_performed_by_report': False,
        'paired_penalty_delta_kcal_mol': interval(
            [r['paired_penalty_delta_refined_minus_control_kcal_mol'] for r in paired_rows if r['paired_penalty_delta_refined_minus_control_kcal_mol'] != '']
        ),
        'paired_target_witness_penalty_delta_kcal_mol': interval(
            [r['paired_target_witness_penalty_delta_kcal_mol'] for r in paired_rows if r['paired_target_witness_penalty_delta_kcal_mol'] != '']
        ),
    }
    write_report(run, state, report_data)
    outputs = [
        run / 'report.md',
        run / 'packing_recovery.pdf',
        *sorted(run.glob('*.csv')),
        run / 'H_optimized_docked_geometries.sdf',
        *sorted((run / 'poses').glob('*.sdf')),
        *sorted((run / 'views').glob('*.png')),
        *sorted(p for p in (run / 'variants').rglob('*') if p.is_file() and 'raw' not in p.relative_to(run).parts),
    ]
    report_data['output_sha256'] = {str(p.relative_to(run)): sha(p) for p in outputs}
    save_json(run / 'analysis.json', report_data)
    state.update(
        status=(
            'complete'
            if report_data['valid_candidate_poses'] == expected_poses
            and not any(r['strain_holds'] or r['winner_severe_overlap_seeds'] for r in summaries)
            else 'complete_with_quality_flags'
        ),
        output_sha256={**report_data['output_sha256'], 'analysis.json': sha(run / 'analysis.json')},
    )
    save_json(run / 'experiment.json', state)
    print(
        json.dumps({
            'status': state['status'],
            'candidate_poses': expected_poses,
            'case_assessments': {r['variant_id'] + '/' + r['member_id']: r['assessment'] for r in summaries},
        }),
        flush=True,
    )


def write_report(run, state, result):
    refined_member = next(m for m in state['members'] if m['member_id'] == 'refined')
    unrefined_member = next(m for m in state['members'] if m['member_id'] == 'unrefined')
    ref_pen = refined_member['checks']['sampled_reference_penalty_kcal_mol']
    ctrl_pen = unrefined_member['checks']['sampled_reference_penalty_kcal_mol']

    lines = [
        '# Fresh-seed redocking of the 53 stereo 01 refined/control pair',
        '',
        f"Executed **{state['executed_searches']} searches** from a predeclared maximum of 2,250: 750 native-control searches and up to 1,500 paired candidate searches. The two chemically identical inputs differ in their fixed geometry, and share candidate-53 stereo 01 core 01 provenance (`{state['source_selected_refinement']}`). Receptor grids, protonation, score and search limits remain unchanged. No hydrogen-bond contact is required as a gate.",
        '',
        '| Receptor | Native top-five / first-ranked recovery | Gate |',
        '|---|---|---|',
    ]
    for r in result['native_results']:
        lines.append(f"| {r['variant_id']} | {r['top5_recovered_seeds']}/5 / {r['first_ranked_recovered_seeds']}/5 | {r['gate']} |")
    lines += [
        '',
        f"Candidate QC: {result['valid_candidate_poses']}/{result['candidate_poses']} chemistry/geometry valid; {result['no_severe_overlap_candidate_poses']}/{result['candidate_poses']} also pass the existing severe-overlap screen.",
        '',
        '## Primary target-family recovery and post-docking MMFF strain',
        '',
        '| Receptor | Input | Target top1 / top5 seeds | Clean top1 seeds | Any clean raw target seeds | Winner MMFF penalty median [range], kcal/mol | Target-witness penalty median [range], kcal/mol |',
        '|---|---|---|---:|---:|---|---|',
    ]
    for r in result['case_results']:
        ew = r['winner_reference_penalty_kcal_mol']
        et = r['target_witness_reference_penalty_kcal_mol']
        wval = f"{ew['median']:.1f} [{ew['minimum']:.1f}–{ew['maximum']:.1f}]" if ew else 'Held'
        tval = f"{et['median']:.1f} [{et['minimum']:.1f}–{et['maximum']:.1f}]" if et else 'None'
        lines.append(
            f"| {r['variant_id']} | {r['member_id']} | {r['top1_target_recovery_seeds']}/5 / {r['top5_target_recovery_seeds']}/5 "
            f"| {r['clean_target_top1_seeds']}/5 | {r['any_clean_raw_target_recovery_seeds']}/5 | {wval} | {tval} |"
        )

    lines += [
        '',
        '## Reference-definition sensitivity (ligand-heavy RMSD < 2 Å, fixed frame)',
        '',
        '| Receptor | Input | Unrefined control top1 / top5 | Core-01 baseline leader top1 / top5 | Shared pooled baseline leader top1 / top5 |',
        '|---|---|---|---|---|',
    ]
    for r in result['case_results']:
        lines.append(
            f"| {r['variant_id']} | {r['member_id']} "
            f"| {r['unrefined_control_ref_top1_seeds']}/5 / {r['unrefined_control_ref_top5_seeds']}/5 "
            f"| {r['core01_ref_top1_seeds']}/5 / {r['core01_ref_top5_seeds']}/5 "
            f"| {r['shared_pooled_ref_top1_seeds']}/5 / {r['shared_pooled_ref_top5_seeds']}/5 |"
        )

    successful = all(r['clean_target_top1_seeds'] >= 4 for r in result['case_results'])
    top5_ok = all(r['top5_recovery_criterion_passed'] for r in result['case_results'])
    paired = result['paired_penalty_delta_kcal_mol']
    paired_wit = result['paired_target_witness_penalty_delta_kcal_mol']
    lines += ['', '## Interpretation', '']
    if successful:
        lines.append(
            'Both prepared geometries recover the modeled packing family in at least 4/5 clean first-ranked poses under every qualified receptor. Re-preparation and fresh stochastic search therefore retain this family within the tested frozen geometries. This does not establish a candidate experimental pose or binding affinity.'
        )
    elif top5_ok:
        lines.append(
            'Both prepared geometries sample the modeled packing family within top-five distinct poses in at least 4/5 seeds under every qualified receptor, but clean first-ranked recovery falls below 4/5 in at least one condition.'
        )
    else:
        lines.append(
            'Family recovery is inconsistent across at least one prepared-input/receptor combination. The separate primary, sensitivity and quality counts above determine the failure; native success does not override candidate sensitivity.'
        )
    if paired:
        lines += [
            '',
            f"Across the matched seed/receptor winner pairs, the refined-minus-control MMFF penalty difference has median **{paired['median']:.2f} kcal/mol** (range {paired['minimum']:.2f} to {paired['maximum']:.2f}); negative values favor lower intrinsic deformation for the refined input. This describes the finite matched comparison, without treating receptor variants as independent biological replicates.",
        ]
    if paired_wit:
        lines += [
            '',
            f"Across matched target-family witness pairs, the refined-minus-control MMFF penalty difference has median **{paired_wit['median']:.2f} kcal/mol** (range {paired_wit['minimum']:.2f} to {paired_wit['maximum']:.2f}).",
        ]

    for exception in result['winner_family_exceptions']:
        win = exception['winner']
        wit = exception['best_target_family_pose']
        case = next(r for r in result['case_results'] if r['variant_id'] == exception['variant_id'] and r['member_id'] == exception['member_id'])
        evidence = next(r for r in case['family_witnesses'] if r['seed'] == exception['seed'])
        wpen = f"{win['reference_penalty_kcal_mol']:.2f}" if 'reference_penalty_kcal_mol' in win else 'held'
        repaired = ', '.join(win['profile']['template_repaired_contact_atoms']) or 'none'
        modified = ', '.join(win['profile']['modified_observed_contact_atoms']) or 'none'
        if wit is not None:
            tpen = f"{wit['reference_penalty_kcal_mol']:.2f}" if 'reference_penalty_kcal_mol' in wit else 'held'
            witness_text = (
                f"The best clean target-family witness remains at distinct rank {evidence['target_matching_selected_distinct_ranks'] or 'beyond top 5'}, "
                f"{evidence['best_target_score_gap_kcal_mol']:.2f} kcal/mol behind in docking score, with penalty {tpen} kcal/mol."
            )
        else:
            witness_text = 'No clean raw target-family witness was sampled in this seed.'
        lines += [
            '',
            f"**Family/QC exception — {exception['variant_id']} / {exception['member_id']}, seed {exception['seed']}:** "
            f"the first-ranked pose lies {win['target_rmsd_A']:.2f} Å from the target (severe overlap pairs including Cys277: "
            f"{win['profile']['severe_overlap_pairs_including_Cys277']}), with intrinsic penalty {wpen} kcal/mol. "
            f"Repaired-atom contacts: {repaired}; repositioned-observed contacts: {modified}. {witness_text}",
        ]

    lines += [
        '',
        f"The prepared refined penalty was **{ref_pen:.2f} kcal/mol** versus **{ctrl_pen:.2f} kcal/mol** for the matched unrefined control (frozen sampled reference `{result['reference_energy_kcal_mol']:.2f} kcal/mol`). Post-docking penalties must be compared with those starting values: preservation of the family alone does not mean that the full local-refinement strain reduction survived. This product-specific reference cannot be subtracted against candidate 6/39's separate reference (`34.98 kcal/mol`) to compare affinity.",
        '',
        '## Posthoc polar-H contact observations (not a gate)',
        '',
    ]
    if result['posthoc_winner_hbond_observations']:
        for item in result['posthoc_winner_hbond_observations']:
            lines.append(
                f"- `{item['member_id']}` signature `{item['signature']}`: support {item['support_by_receptor']}; "
                f"persistent in ≥4/5 seeds under every qualified receptor: {item['persistent_in_all_qualified_receptors']}."
            )
    else:
        lines.append('- No observed-position geometric N/O hydrogen-bond candidates were detected across rank-1 winners.')
    lines += [
        '',
        'Hydrogen-bond geometry (D–A ≤3.5 Å, H–A ≤2.6 Å, D–H–A ≥120°) uses actual docked polar H coordinates and unchanged prepared receptor donors/acceptors. These are posthoc observations only; they were never required for qualification or classification.',
        '',
        '## Preparation and recovery definition',
        '',
    ]
    for member in state['members']:
        c = member['checks']
        rot = c['rigid_frame_restoration']
        rot_text = (
            f"proper rigid-body frame restoration applied (internal fit error {rot['internal_fit_max_error_A']:.4f} Å)"
            if rot
            else 'no frame restoration rotation needed'
        )
        lines.append(
            f"- **{member['member_id']}**: maximum receptor-frame preparation error {c['max_preparation_frame_error_A']:.4f} Å ({rot_text}); "
            f"prepared H-optimized MMFF penalty {c['sampled_reference_penalty_kcal_mol']:.2f} kcal/mol; "
            f"preserved amide orbit {c['preserved_amide_orbit']}; observed H-bond candidates {c['prepared_contact_profile']['observed_position_hbonds']}."
        )

    lines += [
        '',
        'Unique Cys277 tether identity, true graph/stereochemistry, rigid amides, amide orbit, cap anchors, covalent bond length, full coordinate-frame preservation and zero severe full-pocket/Cys277 overlaps were verified. Prepared `adduct_flex.pdbqt` files are identical outside XYZ coordinates. Preparation-only contact helper score slots were discarded and are not docking scores.',
        '',
        'Each input receives 50 searches per seed for five fresh paired seeds under every native-qualified receptor. This is ordinary stochastic torsion search, without loading a prior population or adding contact/position restraints. Frozen rings, bond geometry and amide states remain pose-derived: this tests recovery conditional on those geometries, not independent molecular-geometry generation. [AutoDock-GPU options](https://github.com/ccsb-scripps/AutoDock-GPU/blob/develop/README.md).',
        '',
        'The primary common modeled-family reference is the checked refined SDF (`target_refined`). Recovery against the unrefined control SDF, the core-01 baseline leader, and the shared pooled baseline leader is tabulated as explicit sensitivity checks. All comparisons use symmetry-aware ligand-heavy-atom RMSD below 2 Å in the fixed receptor frame without fitting. Native controls retain the original ≥4/5 top-five, ≤2 Å gate; failed receptors are excluded without replacement.',
        '',
        '## Intrinsic-energy follow-up',
        '',
        'Post-docking strain is measured by regenerating/optimizing hydrogens while fixing every docked heavy atom, with the same MMFF94 constant-dielectric capped-adduct model and fixed sampled reference used before refinement (`88.06 kcal/mol`). No post-docking heavy-atom relaxation improves these diagnostic energies. Top-five representatives and raw target-family witnesses are included. Winner penalties and recovered-family penalties are kept separate when a competing family wins. MMFF energies are never added to docking scores.',
        '',
        '[Case recovery](case_summary.csv) · [Paired seeds](paired_seed_comparison.csv) · [All pose QC](pose_metrics.csv) · [Post-docking strain](post_docking_strain.csv) · [Raw contacts](atom_contacts.csv) · [Polar-H geometry](hydrogen_bond_candidates.csv) · [Preparation/input provenance](experiment.json) · [Pose figures](packing_recovery.pdf)',
        '',
        '**Next step: review the 53 stereo 01 post-docking recovery, strain and contact results alongside the completed 6/39 paired redocking results, then decide whether to write an updated shortlist-review snapshot.**',
        '',
    ]
    (run / 'report.md').write_text('\n'.join(lines))


if __name__ == '__main__':
    main()
