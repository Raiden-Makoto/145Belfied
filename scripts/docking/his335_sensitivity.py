"""Controlled 9BC2 His335 HIP/HID/HIE protonation sensitivity for both validated leads."""
import argparse
import json
import shutil
import tomllib
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from rdkit import Chem

from run_redocking import ROOT, save_json, redact_paths, verify_benchmark_inputs
from dock_candidates import sha, verify_hashes, uniform_csv
from analyze_protonation import fingerprint
from analyze_ranking import read_atoms
from validate_ranking import execute
from glu329_sensitivity import run_job, native_gate
from review_shortlist import checked_manifest, P6, P53

STATES = ('HIP', 'HID', 'HIE')
HEAVY_NAMES = {'N', 'CA', 'C', 'O', 'CB', 'CG', 'ND1', 'CD2', 'CE1', 'NE2'}


def _a335_records(atoms):
    return [
        {'name': a['name'], 'type': a['type'], 'charge': float(a['charge']), 'xyz': [float(v) for v in a['xyz']]}
        for a in atoms
        if a['residue'].replace(' ', '') == 'A335'
    ]


def prepare_his335_state(folder, base, state):
    if state not in ('HID', 'HIE'):
        raise ValueError(f'Unsupported neutral His335 state: {state}')
    grid = folder / 'grids'
    raw = folder / 'raw'
    grid.mkdir(parents=True)
    raw.mkdir(parents=True)

    lines = []
    for line in (base / 'protein_H.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ', 'HETATM')) and line[21] == 'A' and int(line[22:26]) == 335 and line[76:78].strip() == 'H':
            continue
        lines.append(line)
    stripped = raw / 'protein_H_stripped.pdb'
    stripped.write_text('\n'.join(lines) + '\n')

    gpf_src = base / 'grids/receptor_rigid.gpf'
    gpf_data = {l.split()[0]: l.split()[1:] for l in gpf_src.read_text().splitlines() if l.strip()}
    npts = list(map(int, gpf_data['npts']))
    spacing = float(gpf_data['spacing'][0])
    center = list(map(float, gpf_data['gridcenter']))
    box_size = [str(n * spacing) for n in npts]

    execute(
        [
            'mk_prepare_receptor.py',
            '-i', str(stripped),
            '-o', str(raw / 'receptor'),
            '-p', '-g', '-j',
            '-f', 'A:277',
            '--set_template', f'A:277=CYS,A:335={state}',
            '--box_center', *map(str, center),
            '--box_size', *box_size,
        ],
        raw,
        raw / 'receptor.log',
    )

    shutil.copyfile(raw / 'receptor_rigid.pdbqt', folder / 'receptor_rigid.pdbqt')
    shutil.copyfile(raw / 'receptor_rigid.pdbqt', grid / 'receptor_rigid.pdbqt')

    base_atoms = read_atoms(base / 'receptor_rigid.pdbqt')
    new_atoms = read_atoms(folder / 'receptor_rigid.pdbqt')
    if fingerprint(new_atoms) != fingerprint(base_atoms):
        raise ValueError(f'Protonation state {state} changed atoms outside His335')

    base_heavy = {a['name']: np.asarray(a['xyz']) for a in base_atoms if a['residue'].replace(' ', '') == 'A335' and a['type'] != 'HD'}
    new_heavy = {a['name']: np.asarray(a['xyz']) for a in new_atoms if a['residue'].replace(' ', '') == 'A335' and a['type'] != 'HD'}
    if set(base_heavy) != HEAVY_NAMES or set(new_heavy) != HEAVY_NAMES:
        raise ValueError(f'Unexpected His335 heavy atom set for {state}')
    heavy_err = max(float(np.linalg.norm(new_heavy[k] - base_heavy[k])) for k in HEAVY_NAMES)
    if heavy_err > 1e-6:
        raise ValueError(f'His335 heavy atoms moved by {heavy_err:.6f} A for {state}')

    polymer = json.loads((raw / 'receptor.json').read_text())
    monomer = polymer['monomers']['A:335']
    if monomer['residue_template_key'] != state:
        raise ValueError(f'Incorrect His335 template: {monomer["residue_template_key"]}')
    formal_charge = Chem.GetFormalCharge(Chem.JSONToMols(monomer['rdkit_mol'])[0])
    if formal_charge != 0:
        raise ValueError(f'Neutral His335 state {state} has formal charge {formal_charge}')

    for file in ('receptor_rigid.gpf', 'boron-silicon-atom_par.dat'):
        shutil.copyfile(base / 'grids' / file, grid / file)
    execute(['autogrid4', '-p', 'receptor_rigid.gpf', '-l', 'autogrid.glg'], grid, raw / 'grid.log')
    for p in grid.iterdir():
        if p.is_file():
            p.write_text(redact_paths(p.read_text()))

    for file in ('repair_atoms.csv', 'native_adduct_bound.sdf', 'native_adduct_start.sdf', 'native_atom_mapping.csv', 'adduct_flex.pdbqt'):
        shutil.copyfile(base / file, folder / file)

    return {
        'template': state,
        'formal_charge': int(formal_charge),
        'non_A335_atoms_identical': True,
        'A335_heavy_max_diff_A': heavy_err,
        'A335_atoms': _a335_records(new_atoms),
        'receptor_sha256': sha(folder / 'receptor_rigid.pdbqt'),
        'gpf_sha256': sha(grid / 'receptor_rigid.gpf'),
    }


def initialize(config_path):
    settings = tomllib.loads(config_path.read_text())
    if tuple(settings['states']) != STATES:
        raise ValueError('Expected states ["HIP", "HID", "HIE"]')
    if settings['candidate_runs_per_seed'] != 50 or settings['native_runs_per_seed'] != 50:
        raise ValueError('Expected 50 runs per seed for candidates and native controls')

    shortlist_path = ROOT / settings['source_shortlist']
    checked_manifest(shortlist_path.parent / 'review.json')
    shortlist = json.loads(shortlist_path.read_text())
    paired_6 = checked_manifest(ROOT / settings['paired_6_run'] / 'experiment.json')
    checked_manifest(ROOT / settings['paired_6_run'] / 'analysis.json')
    paired_53 = checked_manifest(ROOT / settings['paired_53_run'] / 'experiment.json')
    checked_manifest(ROOT / settings['paired_53_run'] / 'analysis.json')

    shared = tomllib.loads((ROOT / settings['search_config']).read_text())
    evaluation = tomllib.loads((ROOT / settings['evaluation_config']).read_text())['evaluation']
    base = ROOT / shared['preparation_dir']
    if shared['search'] != paired_6['configuration']['search'] or shared['search'] != paired_53['configuration']['search']:
        raise ValueError('Search protocol differs from paired redocking runs')

    seeds = settings['seeds']
    sens_seeds = set(tomllib.loads((ROOT / 'runs/glu329_sensitivity.toml').read_text())['seeds'])
    prior_seeds = (
        set(shared['seeds'])
        | set(paired_6['configuration']['seeds'])
        | set(paired_53['configuration']['seeds'])
        | sens_seeds
    )
    if len(seeds) != 5 or len(set(seeds)) != 5 or (set(seeds) & prior_seeds):
        raise ValueError('Need five distinct fresh seeds disjoint from prior experiments')

    active_path = ROOT / 'tools/docking/active_reference.json'
    active = json.loads(active_path.read_text())
    benchmark_path = ROOT / active['benchmark']
    benchmark = json.loads(benchmark_path.read_text())
    if active['entry'] != '9BC2' or not benchmark['passed'] or sha(benchmark_path) != active['benchmark_sha256']:
        raise ValueError('Active 9BC2 benchmark not verified')
    verify_benchmark_inputs(benchmark)

    out = ROOT / settings['output_base'] / datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    out.mkdir(parents=True)

    m6_ref = next(m for m in paired_6['members'] if m['member_id'] == 'refined')
    m6_ctrl = next(m for m in paired_6['members'] if m['member_id'] == 'unrefined')
    m53_ref = next(m for m in paired_53['members'] if m['member_id'] == 'refined')
    m53_ctrl = next(m for m in paired_53['members'] if m['member_id'] == 'unrefined')

    leads = [
        {
            'lead_id': 'lead_6_39_refined',
            'member_id': 'lead_6_39_refined',
            'role': 'protonation_lead',
            'assignment_id': 'preserved_source_orbit',
            'priority': 1,
            'product_id': P6,
            'source_product': paired_6['source_product'],
            'expected_orbit': [0, 0] if P6 != P53 else [],
            'reference_energy_kcal_mol': paired_6['reference_energy_kcal_mol'],
            'source_strain_audit': paired_6['source_strain_audit'],
            'source_run': settings['paired_6_run'],
            'input_dir': m6_ref['input_dir'],
            'source_sdf': m6_ref['source_sdf'],
            'unrefined_source_sdf': m6_ctrl['source_sdf'],
            'family_references': None,
        },
        {
            'lead_id': 'lead_53_refined',
            'member_id': 'lead_53_refined',
            'role': 'protonation_lead',
            'assignment_id': 'preserved_source_orbit',
            'priority': 2,
            'product_id': P53,
            'source_product': paired_53['source_product'],
            'expected_orbit': paired_53['expected_orbit'],
            'reference_energy_kcal_mol': paired_53['reference_energy_kcal_mol'],
            'source_strain_audit': paired_53['source_strain_audit'],
            'source_run': settings['paired_53_run'],
            'input_dir': m53_ref['input_dir'],
            'source_sdf': m53_ref['source_sdf'],
            'unrefined_source_sdf': m53_ctrl['source_sdf'],
            'family_references': paired_53['family_references'],
        },
    ]
    # Read 6/39 expected_orbit authoritatively from its strain audit.
    audit_6 = json.loads((ROOT / paired_6['source_strain_audit'] / 'audit.json').read_text())
    leads[0]['expected_orbit'] = next(p['expected_orbit'] for p in audit_6['products'] if p['product_id'] == P6)

    state = {
        'status': 'preparing',
        'configuration': {
            **settings,
            'search': shared['search'],
            'evaluation': evaluation,
            'native_evaluation': shared['evaluation'],
        },
        'variants': [],
        'leads': leads,
        'executions': [],
        'docking_performed': False,
        'planned_jobs': 45,
        'planned_searches': 2250,
        'scope': (
            'Controlled 9BC2 His335 HIP/HID/HIE protonation sensitivity for both equal-budget validated leads; '
            'only His335 protonation, types, charges, and grid maps change; not a pKa calculation or affinity prediction'
        ),
    }
    save_json(out / 'experiment.json', state)

    base_atoms = read_atoms(base / 'receptor_rigid.pdbqt')
    state['variants'].append({
        'variant_id': 'HIP',
        'preparation_dir': str(base.relative_to(ROOT)),
        'native_status': 'pending',
        'audit': {
            'template': 'HIP',
            'formal_charge': 1,
            'non_A335_atoms_identical': True,
            'A335_heavy_max_diff_A': 0.0,
            'A335_atoms': _a335_records(base_atoms),
            'receptor_sha256': sha(base / 'receptor_rigid.pdbqt'),
            'gpf_sha256': sha(base / 'grids/receptor_rigid.gpf'),
        },
    })
    his_rows = []
    for st in ('HID', 'HIE'):
        audit = prepare_his335_state(out / 'receptors' / st, base, st)
        state['variants'].append({
            'variant_id': st,
            'preparation_dir': str((out / 'receptors' / st).relative_to(ROOT)),
            'native_status': 'pending',
            'audit': audit,
        })
        print(f'Prepared His335 {st}: formal_charge=0, heavy_diff={audit["A335_heavy_max_diff_A"]:.6f} A', flush=True)
    for v in state['variants']:
        for a in v['audit']['A335_atoms']:
            his_rows.append({'state': v['variant_id'], 'atom': a['name'], 'type': a['type'], 'charge': a['charge'],
                             'x': a['xyz'][0], 'y': a['xyz'][1], 'z': a['xyz'][2]})
    uniform_csv(out / 'his335_atoms.csv', his_rows)

    paths = [
        config_path,
        Path(__file__),
        ROOT / 'scripts/docking/his335_sensitivity.r',
        shortlist_path,
        shortlist_path.parent / 'review.json',
        ROOT / settings['paired_6_run'] / 'experiment.json',
        ROOT / settings['paired_6_run'] / 'analysis.json',
        ROOT / settings['paired_53_run'] / 'experiment.json',
        ROOT / settings['paired_53_run'] / 'analysis.json',
        ROOT / settings['search_config'],
        ROOT / settings['evaluation_config'],
        active_path,
        benchmark_path,
        ROOT / 'scripts/docking/analyze_protonation.py',
        ROOT / 'scripts/docking/glu329_sensitivity.py',
        ROOT / 'scripts/docking/dock_candidates.py',
        ROOT / 'scripts/docking/run_redocking.py',
        out / 'his335_atoms.csv',
    ]
    hashes = {str(p.relative_to(ROOT)): sha(p) for p in paths}
    for lead in leads:
        for file in ('adduct_start.sdf', 'adduct_flex.pdbqt'):
            p = ROOT / lead['input_dir'] / file
            hashes[str(p.relative_to(ROOT))] = sha(p)
        hashes[lead['source_sdf']] = sha(ROOT / lead['source_sdf'])
        hashes[lead['unrefined_source_sdf']] = sha(ROOT / lead['unrefined_source_sdf'])
    for v in state['variants']:
        prep = ROOT / v['preparation_dir']
        for file in ('receptor_rigid.pdbqt', 'repair_atoms.csv', 'native_adduct_bound.sdf', 'native_adduct_start.sdf', 'native_atom_mapping.csv', 'adduct_flex.pdbqt'):
            p = prep / file
            hashes[str(p.relative_to(ROOT))] = sha(p)
        for p in sorted((prep / 'grids').iterdir()):
            if p.is_file():
                hashes[str(p.relative_to(ROOT))] = sha(p)

    state.update(status='running', input_sha256=hashes)
    save_json(out / 'experiment.json', state)
    return out, state


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/his335_sensitivity.toml')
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
        if variant['variant_id'] == 'HIP' and variant['native_status'] != 'passed':
            state['status'] = 'paused_native_gate_failure'
            save_json(out / 'experiment.json', state)
            raise RuntimeError('Baseline HIP native recovery gate failed')
    for variant in state['variants']:
        if variant['native_status'] != 'passed':
            continue
        for lead in state['leads']:
            for seed in state['configuration']['seeds']:
                run_job(out, state, variant, lead['lead_id'], lead['input_dir'], seed, 50, 'protonation_lead')
    state.update(status='docking_complete_awaiting_analysis', executed_searches=sum(e['runs'] for e in state['executions']))
    save_json(out / 'experiment.json', state)
    print('His335 protonation sensitivity docking complete; ready for analysis.', flush=True)


if __name__ == '__main__':
    main()
