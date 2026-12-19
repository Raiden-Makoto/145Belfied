"""Analyze 9BC2 His335 HIP/HID/HIE protonation sensitivity for both validated leads."""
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
from report_paired_redocking import classify as classify_6
from report_packing_redocking import classify_packing


def interval(values):
    return {'minimum': min(values), 'median': median(values), 'maximum': max(values)} if values else None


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
    cutoff = config['evaluation']['distinct_pose_rmsd_angstrom']
    leads = state['leads']
    passed_variants = [v['variant_id'] for v in state['variants'] if v['native_status'] == 'passed']

    lead_ctx = {}
    for lead in leads:
        prod = lead['source_product']
        ctx = comparison_context(context_for(prod))
        audit = json.loads((ROOT / lead['source_strain_audit'] / 'audit.json').read_text())
        target = Chem.SDMolSupplier(str(ROOT / lead['source_sdf']))[0].GetConformer().GetPositions()
        unrefined = Chem.SDMolSupplier(str(ROOT / lead['unrefined_source_sdf']))[0].GetConformer().GetPositions()
        lead_ctx[lead['lead_id']] = {
            'lead': lead,
            'product': prod,
            'context': ctx,
            'model': amide_model(ctx),
            'expected': tuple(int(v) for v in lead['expected_orbit']),
            'strain_settings': audit['configuration'],
            'target': target,
            'unrefined': unrefined,
            'core01': np.asarray(lead['family_references']['core01']) if lead['family_references'] else None,
            'shared_pooled': np.asarray(lead['family_references']['shared_pooled']) if lead['family_references'] else None,
        }

    native_rows = []
    summaries = []
    all_metrics = []
    all_winners = []
    all_hbs = []
    all_profiles = []
    all_contacts = []
    energy_rows = []
    winner_by_lead_state_seed = {}
    hbond_support = defaultdict(lambda: defaultdict(set))

    (run / 'poses').mkdir(exist_ok=True)
    (run / 'views').mkdir(exist_ok=True)
    energy_writer = Chem.SDWriter(str(run / 'H_optimized_docked_geometries.sdf'))
    with PdfPages(run / 'his335_sensitivity.pdf', metadata={'CreationDate': None, 'ModDate': None}) as pdf:
        for variant in state['variants']:
            st = variant['variant_id']
            native_rows.append({
                'state': st,
                'gate': variant['native_status'],
                'top5_recovered_seeds': sum(r['passed'] for r in variant['native_results']),
                'first_ranked_recovered_seeds': sum(r['top_ranked_rmsd_angstrom'] <= 2.0 for r in variant['native_results']),
                'first_ranked_rmsd_A': interval([r['top_ranked_rmsd_angstrom'] for r in variant['native_results']]),
            })
            if variant['native_status'] != 'passed':
                continue
            prep = ROOT / variant['preparation_dir']
            directory = run / 'variants' / st
            rich = receptor_context(prep)
            rdata = receptor_data(prep)
            gbox = grid_box(prep)

            for lead in leads:
                lid = lead['lead_id']
                lc = lead_ctx[lid]
                prod = lc['product']
                ctx = lc['context']
                is_6 = (lead['product_id'] == 'candidate_006_site_01_stereo_01')
                plan = [{'canonical_product_id': prod['product_id'], 'member_id': lid, 'seed': seed, 'runs': 50} for seed in seeds]
                member_entry = {**lead, 'canonical_product_id': prod['product_id']}
                records, metrics, cached = load_product(
                    directory, {'configuration': config, 'plan': plan}, {'members': [member_entry]}, prod, ctx, rdata, gbox
                )
                all_metrics.extend(dict(state=st, lead_id=lid, **r) for r in metrics)
                energy_cache = {}

                def inspect_and_energy(record):
                    identity = (record['seed'], record['pose_index'])
                    if identity in energy_cache:
                        return energy_cache[identity]
                    profile, contacts, hbs = profile_record(record, cached, rich)
                    obs_hbs = [h for h in hbs if h['receptor_origin'] == 'observed_position']
                    gln_hbs = [
                        h for h in obs_hbs
                        if h['ligand_atom_index'] == 5 and h['direction'] == 'ligand_donor'
                        and h['receptor_residue'] == 'A276' and h['receptor_atom'] == 'OE1'
                    ]
                    his_contacts = [c for c in contacts if c['receptor_residue'] == 'A335']
                    his_hbs = [h for h in hbs if h['receptor_residue'] == 'A335']
                    data = {
                        'state': st,
                        'lead_id': lid,
                        'seed': record['seed'],
                        'pose_index': record['pose_index'],
                        'docking_score_kcal_mol': record['score'],
                        'target_rmsd_A': rmsd(record['xyz'], lc['target'], ctx),
                        'unrefined_control_rmsd_A': rmsd(record['xyz'], lc['unrefined'], ctx),
                        'core01_ref_rmsd_A': rmsd(record['xyz'], lc['core01'], ctx) if lc['core01'] is not None else '',
                        'shared_pooled_ref_rmsd_A': rmsd(record['xyz'], lc['shared_pooled'], ctx) if lc['shared_pooled'] is not None else '',
                        'no_severe_overlap_basic': record['no_severe_overlap'],
                        'Gln276_contact': bool(gln_hbs) if is_6 else None,
                        'His335_contact_4A': bool(his_contacts),
                        'His335_hbond': bool(his_hbs),
                        'observed_position_hbonds': len(obs_hbs),
                        'profile': profile,
                        'observed_hbond_list': obs_hbs,
                    }
                    try:
                        mol, checks = relax(canonical_pose(ctx, record['xyz']), ctx, lc['model'], lc['expected'], lc['strain_settings'], 'hydrogens_only')
                        data.update(
                            strain_status='complete',
                            H_optimized_MMFF_energy_kcal_mol=checks['energy_kcal_mol'],
                            reference_penalty_kcal_mol=checks['energy_kcal_mol']['total'] - lead['reference_energy_kcal_mol'],
                        )
                        mol.SetProp('_Name', f"{st} {lid} seed {record['seed']} pose {record['pose_index']}")
                        for k in ('state', 'lead_id', 'seed', 'pose_index'):
                            mol.SetProp(k, str(data[k]))
                        mol.SetProp('candidate_aliases', json.dumps(prod['aliases']))
                        energy_writer.write(mol)
                    except Exception as error:
                        data.update(strain_status='held', strain_error=str(error))
                    all_profiles.append({**{k: v for k, v in data.items() if k not in ('profile', 'observed_hbond_list')}, **profile})
                    all_hbs.extend(dict(state=st, lead_id=lid, seed=record['seed'], pose_index=record['pose_index'], **h) for h in hbs)
                    all_contacts.extend(dict(state=st, lead_id=lid, seed=record['seed'], pose_index=record['pose_index'], **c) for c in contacts)
                    energy_rows.append({k: v for k, v in data.items() if k != 'observed_hbond_list'})
                    energy_cache[identity] = data
                    return data

                selected = top_by_seed(records, ctx, seeds, cutoff, 5)
                write_pose(run / 'poses' / f'{st}__{lid}_top5.sdf', ctx, selected, prod['aliases'])
                recov = support(selected, lc['target'], ctx, cutoff)
                unrefined_recov = support(selected, lc['unrefined'], ctx, cutoff)
                core01_recov = support(selected, lc['core01'], ctx, cutoff) if lc['core01'] is not None else None
                pooled_recov = support(selected, lc['shared_pooled'], ctx, cutoff) if lc['shared_pooled'] is not None else None
                raw_seed_support = {r['seed'] for r in records if r['no_severe_overlap'] and rmsd(r['xyz'], lc['target'], ctx) < cutoff}

                winners = []
                target_best = []
                witness_rows = []
                for seed in seeds:
                    winner = next(r for r in selected if r['seed'] == seed and r['rank'] == 1)
                    win = inspect_and_energy(winner)
                    winners.append(win)
                    winner_by_lead_state_seed[(lid, st, seed)] = win
                    for h in win['observed_hbond_list']:
                        sig = (h['ligand_atom_index'], h['direction'], h['receptor_residue'], h['receptor_atom'], h['receptor_origin'])
                        hbond_support[(lid, sig)][st].add(seed)
                    matching = [r for r in records if r['seed'] == seed and r['no_severe_overlap'] and rmsd(r['xyz'], lc['target'], ctx) < cutoff]
                    witness = min(matching, key=key) if matching else None
                    wit = inspect_and_energy(witness) if witness else None
                    if wit:
                        target_best.append(wit)
                    witness_rows.append({
                        'state': st,
                        'lead_id': lid,
                        'seed': seed,
                        'winner_pose_index': win['pose_index'],
                        'target_matching_raw_poses': len(matching),
                        'best_target_pose_index': wit['pose_index'] if wit else '',
                        'best_target_score_gap_kcal_mol': wit['docking_score_kcal_mol'] - win['docking_score_kcal_mol'] if wit else '',
                        'target_matching_selected_distinct_ranks': [
                            r['rank'] for r in selected if r['seed'] == seed and rmsd(r['xyz'], lc['target'], ctx) < cutoff
                        ],
                    })
                    all_winners.append({
                        'state': st,
                        'lead_id': lid,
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
                gln_top1 = sum(bool(r['Gln276_contact']) for r in winners) if is_6 else None
                joint_top1 = sum(
                    bool(r['Gln276_contact']) and r['target_rmsd_A'] < cutoff and r['no_severe_overlap_basic']
                    and r['profile']['severe_overlap_pairs_including_Cys277'] == 0
                    for r in winners
                ) if is_6 else None
                assessment = (
                    classify_6(recov['top1'], recov['top5'], len(raw_seed_support), gln_top1, joint_top1)
                    if is_6
                    else classify_packing(recov['top1'], recov['top5'], len(raw_seed_support), clean_top1)
                )
                summaries.append({
                    'state': st,
                    'lead_id': lid,
                    'product_id': lead['product_id'],
                    'valid_poses': len(records),
                    'requested_poses': 250,
                    'top1_target_recovery_seeds': recov['top1'],
                    'top5_target_recovery_seeds': recov['top5'],
                    'clean_target_top1_seeds': clean_top1,
                    'any_clean_raw_target_recovery_seeds': len(raw_seed_support),
                    'unrefined_control_ref_top1_seeds': unrefined_recov['top1'],
                    'core01_ref_top1_seeds': core01_recov['top1'] if core01_recov else None,
                    'shared_pooled_ref_top1_seeds': pooled_recov['top1'] if pooled_recov else None,
                    'Gln276_contact_top1_seeds': gln_top1,
                    'clean_target_and_Gln276_top1_seeds': joint_top1,
                    'winner_His335_contact_seeds': sum(r['His335_contact_4A'] for r in winners),
                    'winner_His335_hbond_seeds': sum(r['His335_hbond'] for r in winners),
                    'winner_observed_hbond_seeds': sum(r['observed_position_hbonds'] > 0 for r in winners),
                    'winner_severe_overlap_seeds': sum(
                        r['profile']['severe_overlap_pairs_including_Cys277'] > 0 or not r['no_severe_overlap_basic'] for r in winners
                    ),
                    'winner_rebuilt_contact_seeds': sum(bool(r['profile']['template_repaired_contact_atoms']) for r in winners),
                    'winner_modified_observed_contact_seeds': sum(bool(r['profile']['modified_observed_contact_atoms']) for r in winners),
                    'strain_holds': len(winners) - len(good),
                    'winner_reference_penalty_kcal_mol': interval([r['reference_penalty_kcal_mol'] for r in good]),
                    'target_witness_reference_penalty_kcal_mol': interval([r['reference_penalty_kcal_mol'] for r in wgood]),
                    'winner_docking_score_kcal_mol': interval([r['docking_score_kcal_mol'] for r in winners]),
                    'assessment': assessment,
                    'family_witnesses': witness_rows,
                })
                leader = min(selected, key=key)
                _, contacts, hbs = profile_record(leader, cached, rich)
                title = f"{st} / {lid}: target top1 {recov['top1']}/5, top5 {recov['top5']}/5"
                if is_6:
                    title += f" | Gln276 {gln_top1}/5"
                else:
                    title += f" | His335<=4A {sum(r['His335_contact_4A'] for r in winners)}/5"
                plot_pose(ctx, leader['xyz'], rich, title, hbs, contacts, run / 'views' / f'{st}__{lid}.png', pdf)
                print(f"Analyzed {st} / {lid}: top1/top5 {recov['top1']}/5, {recov['top5']}/5; assessment={assessment}", flush=True)

    energy_writer.close()

    paired_state_rows = []
    for lead in leads:
        lid = lead['lead_id']
        for st in passed_variants:
            if st == 'HIP':
                continue
            for seed in seeds:
                base_w = winner_by_lead_state_seed.get((lid, 'HIP', seed))
                alt_w = winner_by_lead_state_seed.get((lid, st, seed))
                if not base_w or not alt_w:
                    continue
                paired_state_rows.append({
                    'lead_id': lid,
                    'state': st,
                    'baseline_state': 'HIP',
                    'seed': seed,
                    'HIP_target_rmsd_A': base_w['target_rmsd_A'],
                    'alt_target_rmsd_A': alt_w['target_rmsd_A'],
                    'score_delta_alt_minus_HIP_kcal_mol': alt_w['docking_score_kcal_mol'] - base_w['docking_score_kcal_mol'],
                    'penalty_delta_alt_minus_HIP_kcal_mol': (
                        alt_w['reference_penalty_kcal_mol'] - base_w['reference_penalty_kcal_mol']
                        if 'reference_penalty_kcal_mol' in alt_w and 'reference_penalty_kcal_mol' in base_w
                        else ''
                    ),
                    'HIP_His335_contact_4A': base_w['His335_contact_4A'],
                    'alt_His335_contact_4A': alt_w['His335_contact_4A'],
                })

    for fname, rows in [
        ('native_summary.csv', native_rows),
        ('case_summary.csv', summaries),
        ('paired_state_comparison.csv', paired_state_rows),
        ('pose_metrics.csv', all_metrics),
        ('seed_winners.csv', all_winners),
        ('post_docking_strain.csv', energy_rows),
        ('pose_contact_profiles.csv', all_profiles),
        ('hydrogen_bond_candidates.csv', all_hbs),
        ('atom_contacts.csv', all_contacts),
    ]:
        uniform_csv(run / fname, serialize(rows))

    expected_poses = 500 * len(passed_variants)
    if len(all_metrics) != expected_poses:
        raise ValueError(f'Expected {expected_poses} candidate poses, found {len(all_metrics)}')

    hbond_observations = [
        {
            'lead_id': lid,
            'signature': list(sig),
            'support_by_state': {s: len(smap[s]) for s in passed_variants},
            'persistent_in_all_states': all(len(smap[s]) >= 4 for s in passed_variants),
        }
        for (lid, sig), smap in sorted(hbond_support.items())
    ]

    exceptions = []
    for row in all_winners:
        win = row['winner']
        is_6 = (row['lead_id'] == 'lead_6_39_refined')
        bad = (
            win['target_rmsd_A'] >= cutoff
            or not win['no_severe_overlap_basic']
            or win['profile']['severe_overlap_pairs_including_Cys277'] > 0
            or (is_6 and not win['Gln276_contact'])
        )
        if bad:
            exceptions.append(row)

    delta_summary = {}
    for lead in leads:
        lid = lead['lead_id']
        delta_summary[lid] = {}
        for st in passed_variants:
            if st == 'HIP':
                continue
            sub = [r for r in paired_state_rows if r['lead_id'] == lid and r['state'] == st]
            delta_summary[lid][st] = {
                'score_delta_kcal_mol': interval([r['score_delta_alt_minus_HIP_kcal_mol'] for r in sub]),
                'penalty_delta_kcal_mol': interval([r['penalty_delta_alt_minus_HIP_kcal_mol'] for r in sub if r['penalty_delta_alt_minus_HIP_kcal_mol'] != '']),
            }

    report_data = {
        'status': 'complete',
        'source_manifest_input_sha256': state['input_sha256'],
        'input_sha256': {
            str(p.relative_to(ROOT)): sha(p)
            for p in [
                Path(__file__),
                ROOT / 'scripts/docking/report_his335_sensitivity.r',
                ROOT / 'scripts/docking/report_ensemble_docking.py',
                ROOT / 'scripts/docking/audit_strain_contacts.py',
                ROOT / 'scripts/docking/inspect_candidate_poses.py',
                ROOT / 'scripts/docking/report_paired_redocking.py',
                ROOT / 'scripts/docking/report_packing_redocking.py',
            ]
        },
        'candidate_poses': len(all_metrics),
        'valid_candidate_poses': sum(r['chemistry_geometry_valid'] for r in all_metrics),
        'no_severe_overlap_candidate_poses': sum(r['chemistry_geometry_valid'] and r['no_severe_overlap'] for r in all_metrics),
        'native_results': native_rows,
        'case_results': summaries,
        'winner_exceptions': exceptions,
        'observed_hbond_observations': hbond_observations,
        'paired_state_deltas': delta_summary,
        'new_docking_performed_by_report': False,
    }
    write_report(run, state, report_data)
    outputs = [
        run / 'report.md',
        run / 'his335_sensitivity.pdf',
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
            'case_assessments': {r['state'] + '/' + r['lead_id']: r['assessment'] for r in summaries},
        }),
        flush=True,
    )


def write_report(run, state, result):
    lines = [
        '# 9BC2 His335 protonation sensitivity (HIP / HID / HIE)',
        '',
        f"Executed **{state['executed_searches']} searches** across three His335 protonation states (`HIP` +1 baseline, neutral `HID`, neutral `HIE`), using the exact prepared refined inputs for both validated leads and five fresh paired seeds (`{state['configuration']['seeds']}`). Only His335 protonation, atom types, partial charges, and AutoGrid maps changed; all other receptor atoms and all 10 His335 heavy-atom coordinates stayed identical (`0.0 Å` shift).",
        '',
        '| His335 state | Formal charge | Native top-five / top-1 recovery | Gate |',
        '|---|---:|---|---|',
    ]
    for r in result['native_results']:
        v = next(x for x in state['variants'] if x['variant_id'] == r['state'])
        lines.append(f"| {r['state']} | {v['audit']['formal_charge']:+d} | {r['top5_recovered_seeds']}/5 / {r['first_ranked_recovered_seeds']}/5 | {r['gate']} |")
    lines += [
        '',
        f"Candidate QC: {result['valid_candidate_poses']}/{result['candidate_poses']} chemistry/geometry valid; {result['no_severe_overlap_candidate_poses']}/{result['candidate_poses']} also pass the severe-overlap screen.",
        '',
        '## Lead recovery, contacts, and post-docking MMFF strain',
        '',
        '| Lead | State | Target top1 / top5 | Clean top1 | Gln276 top1 | His335 <=4 Å / H-bond | Winner MMFF penalty median [range], kcal/mol |',
        '|---|---|---|---|---:|---|---|',
    ]
    for r in result['case_results']:
        e = r['winner_reference_penalty_kcal_mol']
        eval_s = f"{e['median']:.2f} [{e['minimum']:.2f}–{e['maximum']:.2f}]" if e else 'Held'
        gln_s = f"{r['Gln276_contact_top1_seeds']}/5" if r['Gln276_contact_top1_seeds'] is not None else 'n/a'
        lines.append(
            f"| {r['lead_id']} | {r['state']} | {r['top1_target_recovery_seeds']}/5 / {r['top5_target_recovery_seeds']}/5 "
            f"| {r['clean_target_top1_seeds']}/5 | {gln_s} "
            f"| {r['winner_His335_contact_seeds']}/5 / {r['winner_His335_hbond_seeds']}/5 | {eval_s} |"
        )
    lines += ['', '## Within-lead paired shifts vs HIP baseline', '']
    for lid, states in result['paired_state_deltas'].items():
        for st, d in states.items():
            sd = d['score_delta_kcal_mol']
            pd = d['penalty_delta_kcal_mol']
            pd_s = f"{pd['median']:+.2f} [{pd['minimum']:+.2f} to {pd['maximum']:+.2f}]" if pd else 'n/a'
            lines.append(
                f"- **{lid}, {st} − HIP:** docking score Δ median **{sd['median']:+.2f} kcal/mol** "
                f"(range {sd['minimum']:+.2f} to {sd['maximum']:+.2f}); MMFF penalty Δ median **{pd_s} kcal/mol**."
            )
    if result['winner_exceptions']:
        lines += ['', '## Exceptions', '']
        for exc in result['winner_exceptions']:
            win = exc['winner']
            wit = exc['best_target_family_pose']
            case = next(r for r in result['case_results'] if r['state'] == exc['state'] and r['lead_id'] == exc['lead_id'])
            ev = next(r for r in case['family_witnesses'] if r['seed'] == exc['seed'])
            wpen = f"{win['reference_penalty_kcal_mol']:.2f}" if 'reference_penalty_kcal_mol' in win else 'held'
            repaired = ', '.join(win['profile']['template_repaired_contact_atoms']) or 'none'
            if wit is not None:
                tpen = f"{wit['reference_penalty_kcal_mol']:.2f}" if 'reference_penalty_kcal_mol' in wit else 'held'
                wtext = f"Best clean target witness rank {ev['target_matching_selected_distinct_ranks'] or 'beyond top 5'}, {ev['best_target_score_gap_kcal_mol']:.2f} kcal/mol behind (penalty {tpen})."
            else:
                wtext = 'No clean target witness sampled.'
            lines.append(
                f"- **{exc['state']} / {exc['lead_id']}, seed {exc['seed']}:** RMSD {win['target_rmsd_A']:.2f} Å, "
                f"Gln276={win['Gln276_contact']}, penalty {wpen} kcal/mol, repaired contacts: {repaired}. {wtext}"
            )
    else:
        lines += ['', '## Exceptions', '', '- Zero recovery, overlap, or target-contact exceptions across all rank-1 winners.', '']

    lines += ['', '## Observed-position polar-H signatures', '']
    if result['observed_hbond_observations']:
        for item in result['observed_hbond_observations']:
            lines.append(
                f"- `{item['lead_id']}` `{item['signature']}`: support {item['support_by_state']}; "
                f"persistent ≥4/5 in all states: {item['persistent_in_all_states']}."
            )
    else:
        lines.append('- No observed-position geometric N/O hydrogen-bond candidates detected.')

    lines += [
        '',
        '## Limits',
        '',
        '- Controlled protonation sensitivity only; this does **not** predict His335 pKa, binding free energy, or relative potency between 6/39 and 53.',
        '- Separate product-specific MMFF94 references (`34.98 kcal/mol` for 6/39, `88.06 kcal/mol` for 53) are never subtracted across compounds or added to docking scores.',
        '- Frozen pose-derived ligand geometry, dry receptor, and static side chains remain unchanged.',
        '',
        '[Case summary](case_summary.csv) · [Paired state deltas](paired_state_comparison.csv) · [Native summary](native_summary.csv) · [His335 atom table](his335_atoms.csv) · [Post-docking strain](post_docking_strain.csv) · [Polar-H geometry](hydrogen_bond_candidates.csv) · [Provenance](experiment.json) · [Pose figures](his335_sensitivity.pdf)',
        '',
        '**Next step: review whether both leads remain stable across HIP/HID/HIE and proceed to exporting the reproducible portfolio candidate deliverable joining `celiac.duckdb` provenance with the validated docking, contact, and strain evidence.**',
        '',
    ]
    (run / 'report.md').write_text('\n'.join(lines))


if __name__ == '__main__':
    main()
