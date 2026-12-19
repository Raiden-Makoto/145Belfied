"""Re-prepare the 53 stereo-01 refined/control pair and run fresh-seed recovery."""
import argparse
import json
import shutil
import tomllib
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, save_json, verify_benchmark_inputs
from dock_candidates import sha, verify_hashes, context_for
from prepare_ligand_ensemble import prepare_input, amide_model
from report_shortlist_followup import comparison_context
from prepare_candidate_adducts import plain_smiles
from analyze_ranking import write_pose, read_atoms
from inspect_candidate_poses import receptor_context, inspect_one
from audit_strain_contacts import canonical_pose, relax, bits_for
from glu329_sensitivity import run_job, native_gate
from redock_refined_pair import rigid_fit, match_frame


def prepare_packing_case(source_path, folder, case, context, expected_orbit, protein, reference_energy, settings, strain_settings):
    mol = Chem.SDMolSupplier(str(source_path), removeHs=False)[0]
    if mol is None or plain_smiles(Chem.RemoveHs(mol)) != case['canonical_product_smiles']:
        raise ValueError('Pair SDF graph differs from assessed product')
    heavy = Chem.RemoveHs(mol)
    normalized = comparison_context({'molecule': heavy})['molecule']
    if [a.GetAtomicNum() > 1 for a in mol.GetAtoms()][:heavy.GetNumAtoms()] != [True] * heavy.GetNumAtoms():
        raise ValueError('Unexpected interleaved hydrogen atom order')
    for i in range(heavy.GetNumAtoms()):
        mol.GetAtomWithIdx(i).SetChiralTag(normalized.GetAtomWithIdx(i).GetChiralTag())
    source_match = heavy.GetSubstructMatch(context['molecule'], useChirality=True)
    if len(source_match) != heavy.GetNumAtoms():
        raise ValueError('Source SDF atom mapping failed')
    reference = heavy.GetConformer().GetPositions()[list(source_match)]
    if source_match != tuple(range(heavy.GetNumAtoms())):
        if plain_smiles(heavy) != plain_smiles(context['molecule']):
            raise ValueError('Unexpected source graph')
        reference = heavy.GetConformer().GetPositions()
    expected_tuple = tuple(int(v) for v in expected_orbit)
    model = amide_model(context)
    if bits_for(heavy, model) != expected_tuple:
        raise ValueError('Source SDF amide orbit changed')

    checks = prepare_input({'molecule': mol}, folder, case, protein)
    pdbqt = folder / 'adduct_flex.pdbqt'
    parsed = PDBQTMolecule.from_file(str(pdbqt))
    rebuilt = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
    mapping, xyz, error = match_frame(rebuilt, context, reference)
    transform = None
    if error > settings['max_preparation_frame_error_angstrom']:
        rotations = []
        base = rebuilt.GetSubstructMatch(context['molecule'], useChirality=True)
        base_xyz = rebuilt.GetConformer().GetPositions()[list(base)]
        for permutation in context['permutations']:
            rotation, translation, residual = rigid_fit(base_xyz[permutation], reference)
            rotations.append((residual, rotation, translation))
        residual, rotation, translation = min(rotations, key=lambda v: v[0])
        if residual > settings['max_preparation_frame_error_angstrom']:
            raise ValueError('Meeko changed internal geometry, not only orientation')
        shutil.copyfile(pdbqt, folder / 'raw/meeko_original_frame.pdbqt')
        positions = np.asarray([a['xyz'] for a in read_atoms(pdbqt)])
        write_pose(pdbqt, positions @ rotation + translation, folder / 'adduct_restored_frame.pdbqt')
        (folder / 'adduct_restored_frame.pdbqt').replace(pdbqt)
        transform = {
            'rotation': rotation.tolist(),
            'translation': translation.tolist(),
            'internal_fit_max_error_A': residual,
        }
        parsed = PDBQTMolecule.from_file(str(pdbqt))
        rebuilt = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
        mapping, xyz, error = match_frame(rebuilt, context, reference)
    if error > settings['max_preparation_frame_error_angstrom']:
        raise ValueError('Receptor-frame coordinates not preserved')

    stereo = Chem.Mol(rebuilt)
    Chem.AssignStereochemistryFrom3D(stereo, replaceExistingTags=True)
    if plain_smiles(stereo) != case['canonical_product_smiles']:
        raise ValueError('Prepared 3D stereochemistry changed')
    canonical_rebuilt = canonical_pose(context, xyz)
    if bits_for(Chem.RemoveHs(canonical_rebuilt), model) != expected_tuple:
        raise ValueError('Prepared PDBQT amide orbit changed')

    n = case['ligand_heavy_atoms']
    beta = case['site_atom_indices'][0]
    anchor_error = float(np.max(np.linalg.norm(xyz[[n, n + 1]] - reference[[n, n + 1]], axis=1)))
    if anchor_error > 0.01:
        raise ValueError(f'Cap anchor moved by {anchor_error:.4f} A')
    cov_ref = float(np.linalg.norm(reference[n + 2] - reference[beta]))
    cov_prep = float(np.linalg.norm(xyz[n + 2] - xyz[beta]))
    cov_change = abs(cov_prep - cov_ref)
    if cov_change > 0.03:
        raise ValueError(f'Covalent SG-beta bond changed by {cov_change:.4f} A')

    # inspect_one requires a score slot; immediately discard this preparation-only placeholder.
    parsed._pose_data['free_energies'] = [0.0]
    profile, contacts, hbonds, coords = inspect_one(
        case, context, 0, 1, parsed, rebuilt, mapping, receptor_context(protein.parent), read_atoms(pdbqt)
    )
    profile.pop('score_kcal_mol')
    if profile['severe_overlap_pairs_including_Cys277']:
        raise ValueError('Preparation created a severe full-pocket/Cys277 overlap')

    hmol, hdata = relax(canonical_rebuilt, context, model, expected_tuple, strain_settings, 'hydrogens_only')
    return {
        **checks,
        'pdbqt_sha256': sha(pdbqt),
        'max_preparation_frame_error_A': error,
        'rigid_frame_restoration': transform,
        'preserved_amide_orbit': list(expected_tuple),
        'anchor_max_error_A': anchor_error,
        'covalent_bond_length_A': cov_prep,
        'covalent_bond_change_A': cov_change,
        'prepared_contact_profile': profile,
        'prepared_hbond_candidates': hbonds,
        'H_optimized_prepared_MMFF_energy_kcal_mol': hdata['energy_kcal_mol'],
        'sampled_reference_penalty_kcal_mol': hdata['energy_kcal_mol']['total'] - reference_energy,
    }


def _without_coordinates(line):
    return line[:30] + line[54:] if line.startswith(('ATOM  ', 'HETATM')) else line


def initialize(config_path):
    settings = tomllib.loads(config_path.read_text())
    source = ROOT / settings['source_refinement']
    refinement = json.loads((source / 'refinement.json').read_text())
    report = json.loads((source / 'report.json').read_text())
    if refinement['configuration']['product_id'] != 'candidate_053_site_01_stereo_01' or refinement['configuration']['panel'] != 'core_01':
        raise ValueError('Expected the checked 53 stereo-01 core-01 packing refinement')
    if not report['primary_passed']:
        raise ValueError('Refined pair was not qualified by the local packing test')
    if sha(source / 'refinement.json') != report['source_manifest_sha256']:
        raise ValueError('Refinement report does not match source manifest hash')
    verify_hashes(refinement['input_sha256'])
    verify_hashes(report['input_sha256'])
    verify_hashes({str((source / p).relative_to(ROOT)): h for p, h in refinement['output_sha256'].items()})
    verify_hashes({str((source / p).relative_to(ROOT)): h for p, h in report['output_sha256'].items()})

    audit_dir = ROOT / refinement['configuration']['source_audit']
    audit = json.loads((audit_dir / 'audit.json').read_text())
    strain_report = json.loads((audit_dir / 'report.json').read_text())
    sensitivity = ROOT / audit['configuration']['source_run']
    old = json.loads((sensitivity / 'experiment.json').read_text())
    ensemble = json.loads((ROOT / old['source_ensemble']).read_text())
    followup = json.loads((ROOT / ensemble['source_followup']).read_text())
    product = next(p for p in followup['source_products'] if p['product_id'] == refinement['configuration']['product_id'])
    expected_orbit = next(p['expected_orbit'] for p in audit['products'] if p['product_id'] == product['product_id'])
    ref_energy = refinement['source_reference_energy_kcal_mol']
    if ref_energy != strain_report['reference_minima'][product['product_id']]['energy_kcal_mol']['total']:
        raise ValueError('Frozen sampled reference energy does not match strain audit')
    context = comparison_context(context_for(product))

    shared = tomllib.loads((ROOT / settings['search_config']).read_text())
    evaluation = tomllib.loads((ROOT / settings['evaluation_config']).read_text())['evaluation']
    seeds = settings['seeds']
    prior_seeds = (
        set(old['configuration']['seeds'])
        | set(ensemble['configuration']['planned_docking']['seeds'])
        | set(followup['configuration']['seeds'])
        | set(shared['seeds'])
    )
    if len(seeds) != 5 or len(set(seeds)) != 5 or set(seeds) & prior_seeds:
        raise ValueError('Need five distinct fresh paired docking seeds')
    if shared['search'] != old['configuration']['search'] or settings['candidate_runs_per_seed'] != 50 or settings['native_runs_per_seed'] != 50:
        raise ValueError('Unexpected search protocol or budget')

    active_path = ROOT / 'tools/docking/active_reference.json'
    active = json.loads(active_path.read_text())
    benchmark_path = ROOT / active['benchmark']
    benchmark = json.loads(benchmark_path.read_text())
    if active['entry'] != '9BC2' or not benchmark['passed'] or sha(benchmark_path) != active['benchmark_sha256']:
        raise ValueError('Native benchmark no longer verified')
    verify_benchmark_inputs(benchmark)

    out = ROOT / settings['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    out.mkdir(parents=True)
    state = {
        'status': 'preparing',
        'configuration': {
            **settings,
            'search': shared['search'],
            'evaluation': evaluation,
            'native_evaluation': shared['evaluation'],
        },
        'source_product': product,
        'expected_orbit': expected_orbit,
        'source_strain_audit': str(audit_dir.relative_to(ROOT)),
        'source_sensitivity': str(sensitivity.relative_to(ROOT)),
        'source_selected_refinement': report['representative_refinement_id'],
        'reference_energy_kcal_mol': ref_energy,
        'family_references': refinement['family_references'],
        'variants': [
            {'variant_id': v['variant_id'], 'preparation_dir': v['preparation_dir'], 'native_status': 'pending'}
            for v in old['variants']
        ],
        'members': [],
        'executions': [],
        'docking_performed': False,
        'planned_jobs': 45,
        'planned_searches': 2250,
        'scope': (
            'Fresh-seed torsion search conditional on two pose-derived fixed geometries for 53 stereo 01 core 01; '
            'no docking contact/position restraints; no obligatory hydrogen-bond gate; not independent geometry generation'
        ),
    }
    save_json(out / 'experiment.json', state)

    protein = ROOT / old['variants'][0]['preparation_dir'] / 'protein_H.pdb'
    for name, file in [('refined', 'refined_representative.sdf'), ('unrefined', 'unrefined_matched_control.sdf')]:
        case = {
            **product,
            'product_id': name,
            'member_id': name,
            'canonical_product_id': product['product_id'],
            'role': 'paired_' + name,
            'assignment_id': 'preserved_source_orbit',
        }
        folder = out / 'inputs' / name
        checks = prepare_packing_case(
            source / file, folder, case, context, expected_orbit, protein, ref_energy, settings, audit['configuration']
        )
        case.update(
            input_dir=str(folder.relative_to(ROOT)),
            checks=checks,
            source_sdf=str((source / file).relative_to(ROOT)),
        )
        context_for(case)
        state['members'].append(case)
        print(
            f"Prepared {name}: max frame error {checks['max_preparation_frame_error_A']:.4f} A; "
            f"MMFF penalty {checks['sampled_reference_penalty_kcal_mol']:.2f} kcal/mol; "
            f"observed H-bonds {checks['prepared_contact_profile']['observed_position_hbonds']}",
            flush=True,
        )

    texts = [(ROOT / m['input_dir'] / 'adduct_flex.pdbqt').read_text().splitlines() for m in state['members']]
    if list(map(_without_coordinates, texts[0])) != list(map(_without_coordinates, texts[1])):
        raise ValueError('Prepared refined and unrefined PDBQT files differ in topology, types, charges, or torsions')
    if texts[0] == texts[1]:
        raise ValueError('Prepared refined and unrefined PDBQT files have identical coordinates')

    paths = [
        config_path,
        Path(__file__),
        ROOT / 'scripts/docking/redock_packing_pair.r',
        source / 'refinement.json',
        source / 'report.json',
        source / 'refined_representative.sdf',
        source / 'unrefined_matched_control.sdf',
        sensitivity / 'experiment.json',
        audit_dir / 'audit.json',
        audit_dir / 'report.json',
        ROOT / settings['search_config'],
        ROOT / settings['evaluation_config'],
        active_path,
        benchmark_path,
        ROOT / 'scripts/docking/redock_refined_pair.py',
        ROOT / 'scripts/docking/glu329_sensitivity.py',
        ROOT / 'scripts/docking/prepare_ligand_ensemble.py',
        ROOT / 'scripts/docking/dock_candidates.py',
        ROOT / 'scripts/docking/inspect_candidate_poses.py',
        ROOT / 'scripts/docking/audit_strain_contacts.py',
    ]
    hashes = {str(p.relative_to(ROOT)): sha(p) for p in paths}
    hashes.update(refinement['input_sha256'])
    hashes.update(old['input_sha256'])
    for member in state['members']:
        for file in ('adduct_start.sdf', 'adduct_flex.pdbqt'):
            path = ROOT / member['input_dir'] / file
            hashes[str(path.relative_to(ROOT))] = sha(path)
    state.update(status='running', input_sha256=hashes)
    save_json(out / 'experiment.json', state)
    return out, state


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/packing_redocking.toml')
    parser.add_argument('--resume')
    args = parser.parse_args()
    if args.resume:
        out = ROOT / args.resume
        state = json.loads((out / 'experiment.json').read_text())
        verify_hashes(state['input_sha256'])
        state['status'] = 'running'
    else:
        out, state = initialize(ROOT / args.config)
    print(json.dumps({'output': str(out.relative_to(ROOT)), 'planned_searches': state['planned_searches']}), flush=True)
    for variant in state['variants']:
        for seed in state['configuration']['seeds']:
            run_job(out, state, variant, '9BC2_native_control', variant['preparation_dir'], seed, 50, 'native_reference_control')
        native_gate(out, state, variant)
        if variant['variant_id'] == 'baseline' and variant['native_status'] != 'passed':
            state['status'] = 'paused_native_gate_failure'
            save_json(out / 'experiment.json', state)
            raise RuntimeError('Baseline native recovery gate failed')
    for variant in state['variants']:
        if variant['native_status'] != 'passed':
            continue
        for member in state['members']:
            for seed in state['configuration']['seeds']:
                run_job(out, state, variant, member['member_id'], member['input_dir'], seed, 50, 'paired_candidate')
    state.update(status='docking_complete_awaiting_analysis', executed_searches=sum(e['runs'] for e in state['executions']))
    save_json(out / 'experiment.json', state)
    print('Paired packing redocking complete; ready for analysis.', flush=True)


if __name__ == '__main__':
    main()
