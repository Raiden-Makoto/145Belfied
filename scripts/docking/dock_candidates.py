"""Run the reviewed exploratory batch; candidate RMSDs measure consensus, not accuracy."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import time
import tomllib
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, save_json, write_csv, symmetry_rmsd, verify_benchmark_inputs, redact_paths
from prepare_candidate_adducts import plain_smiles, amide_dihedrals
from peptide_geometry import rotatable_amides
from analyze_ranking import read_atoms, element


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def verify_hashes(hashes):
    for path, expected in hashes.items():
        if sha(ROOT / path) != expected:
            raise ValueError('Input changed: ' + path)


def selected_products(review, preparation):
    allowed = {str(r['candidate_index']) for r in review['candidate_records']
               if r['recommendation'] == 'consider_for_pilot'}
    if allowed != {str(i) for i in review['pilot_candidate_ids']}:
        raise ValueError('Review pilot IDs and decisions disagree')
    groups = {}
    for entry in review['variant_records']:
        if str(entry['candidate_index']) not in allowed:
            continue
        variant = entry['variant_id']
        folder = preparation / variant
        data = json.loads((folder / 'variant.json').read_text())
        if data['status'] != 'prepared_pending_chemistry_review' or entry['geometry_checks']['technical_issues']:
            raise ValueError('Selected variant is not a technically checked reviewed input')
        key = data['product_smiles']
        item = groups.setdefault(key, {'product_id': variant, 'canonical_product_smiles': key,
                                      'input_dir': str((folder / 'docking_input').relative_to(ROOT)),
                                      'aliases': [], 'ligand_heavy_atoms': Chem.MolFromSmiles(data['parent_smiles']).GetNumAtoms(),
                                      'site_atom_indices': json.loads(data['site_atom_indices'])})
        item['aliases'].append({'candidate_index': int(entry['candidate_index']), 'variant_id': variant})
    if sum(len(p['aliases']) for p in groups.values()) != review['pilot_variant_count']:
        raise ValueError('Review variant count changed')
    return list(groups.values())


def context_for(product):
    folder = ROOT / product['input_dir']
    molecule = Chem.SDMolSupplier(str(folder / 'adduct_start.sdf'))[0]
    if molecule is None or plain_smiles(molecule) != product['canonical_product_smiles']:
        raise ValueError('Prepared adduct differs from reviewed graph')
    if rotatable_amides(folder / 'adduct_flex.pdbqt'):
        raise ValueError('Prepared input has rotatable amides')
    permutations = molecule.GetSubstructMatches(molecule, uniquify=False, useChirality=True, maxMatches=10001)
    if not permutations or len(permutations) >= 10001:
        raise ValueError('Symmetry enumeration truncated')
    n = product['ligand_heavy_atoms']
    if molecule.GetNumAtoms() != n + 3:
        raise ValueError('Unexpected anchor atom count')
    xyz = molecule.GetConformer().GetPositions()
    amides = amide_dihedrals(molecule)
    return {'molecule': molecule, 'initial': xyz, 'ligand_indices': np.arange(n),
            'permutations': np.asarray(permutations, dtype=int), 'n': n, 'sg': n+2,
            'beta': product['site_atom_indices'][0], 'amides': amides,
            'amide_angles': [GetDihedralDeg(molecule.GetConformer(), *ids) for ids in amides],
            'bond_length': float(np.linalg.norm(xyz[n+2]-xyz[product['site_atom_indices'][0]]))}


def receptor_data(preparation):
    atoms = [a for a in read_atoms(preparation / 'receptor_rigid.pdbqt')
             if element(a) != 'H' and a['residue'].replace(' ', '') != 'A277']
    # Cys277 is covalently connected and excluded from this coarse nonbonded
    # clash count. Its attachment is checked separately, not called a clash.
    pt = Chem.GetPeriodicTable()
    return {'xyz': np.asarray([a['xyz'] for a in atoms]),
            'radii': np.asarray([pt.GetRvdw(Chem.GetPeriodicTable().GetAtomicNumber(element(a))) for a in atoms]),
            'residues': [a['residue'] for a in atoms]}


def grid_box(preparation):
    with (preparation / 'grids/receptor_rigid.C.map').open() as handle:
        header = [next(handle).split() for _ in range(6)]
    spacing = float(header[3][1])
    counts = np.asarray([int(v) for v in header[4][1:]])
    center = np.asarray([float(v) for v in header[5][1:]])
    return center-counts*spacing/2, center+counts*spacing/2


def geometry_checks(context, coords, settings, receptor, box, conformer):
    n = context['n']
    issues = []
    if not np.isfinite(coords).all():
        return ['nonfinite_coordinates'], {}
    anchor_movement = float(np.max(np.linalg.norm(coords[[n, n+1]]-context['initial'][[n, n+1]], axis=1)))
    bond = float(np.linalg.norm(coords[context['sg']]-coords[context['beta']]))
    if anchor_movement > settings['max_anchor_movement_angstrom']:
        issues.append('anchor_moved')
    if abs(bond-context['bond_length']) > settings['max_covalent_bond_change_angstrom']:
        issues.append('covalent_bond_changed')
    angle_change = max([abs((GetDihedralDeg(conformer, *ids)-angle+180)%360-180)
                        for ids, angle in zip(context['amides'], context['amide_angles'])] or [0])
    if angle_change > settings['max_rigid_amide_change_degrees']:
        issues.append('rigid_amide_changed')
    if not (np.all(coords >= box[0]) and np.all(coords < box[1])):
        issues.append('outside_grid')
    pt = Chem.GetPeriodicTable()
    radii = np.asarray([pt.GetRvdw(context['molecule'].GetAtomWithIdx(i).GetAtomicNum()) for i in range(n)])
    distances = np.linalg.norm(coords[:n, None, :]-receptor['xyz'][None, :, :], axis=2)
    overlaps = radii[:, None]+receptor['radii'][None, :]-distances
    severe = overlaps > settings['severe_vdw_overlap_angstrom']
    severe_count = int(severe.sum())
    # A clash is a review flag, not an invisible score-based deletion. Report
    # both chemically valid poses and the subset without severe overlaps.
    topology_distances = Chem.GetDistanceMatrix(context['molecule'])[:n, :n]
    intradistances = np.linalg.norm(coords[:n, None, :]-coords[None, :n, :], axis=2)
    intraoverlap = radii[:, None]+radii[None, :]-intradistances
    intra = np.tril((topology_distances > 3) & (intraoverlap > settings['severe_vdw_overlap_angstrom']), -1)
    intraclashes = int(intra.sum())
    contacts = sorted({receptor['residues'][j] for j in np.where(np.any(distances <= 4.0, axis=0))[0]})
    return issues, {'max_anchor_movement_angstrom': anchor_movement,
                    'sulfur_beta_distance_angstrom': bond, 'max_rigid_amide_change_degrees': float(angle_change),
                    'severe_receptor_overlap_pairs': severe_count, 'max_receptor_vdw_overlap_angstrom': float(overlaps.max()),
                    'severe_intraligand_overlap_pairs': intraclashes, 'contact_residues_4A': ';'.join(contacts),
                    'no_severe_overlap': severe_count == 0 and intraclashes == 0}


def cluster_poses(records, context, cutoff):
    """Energy-ordered, fixed-frame, symmetry-aware clustering within ONE product."""
    representatives = []
    for i in sorted(range(len(records)), key=lambda i: (records[i]['score'], records[i]['seed'], records[i]['pose_index'])):
        cluster = next((j+1 for j, rep in enumerate(representatives)
                        if symmetry_rmsd(records[i]['xyz'], records[rep]['xyz'], context['permutations'], context['ligand_indices']) < cutoff), None)
        if cluster is None:
            representatives.append(i)
            cluster = len(representatives)
        records[i]['cluster'] = cluster
    return representatives


def analyze_product(product, output, config, executions, receptor, box):
    context = context_for(product)
    folder = output / product['product_id']
    pose_folder = folder / 'poses'
    pose_folder.mkdir(exist_ok=True)
    settings = config['evaluation']
    seed_results, pose_rows, all_valid, top_records = [], [], [], []
    reference_graph = plain_smiles(context['molecule'])
    for seed in config['seeds']:
        item = next(e for e in executions if e['product_id']==product['product_id'] and e['seed']==seed)
        if item['exit_code'] != 0:
            seed_results.append({'seed': seed, 'status': 'execution_error', 'error': item.get('error', 'Engine failed')})
            continue
        try:
            parsed = PDBQTMolecule.from_file(str(folder/'raw'/f'seed_{seed}.dlg'), is_dlg=True)
            reconstructed = RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)
            if len(reconstructed) != 1 or reconstructed[0] is None:
                raise ValueError('Expected one reconstructed adduct')
            molecule = Chem.RemoveHs(reconstructed[0])
            if plain_smiles(molecule) != reference_graph:
                raise ValueError('Docked chemical graph/stereo differs')
            match = molecule.GetSubstructMatch(context['molecule'], useChirality=True)
            if len(match) != context['molecule'].GetNumAtoms() or len(match) != molecule.GetNumAtoms():
                raise ValueError('Docked atom mapping incomplete')
            energies = list(parsed._pose_data['free_energies'])
            conformers = list(molecule.GetConformers())
            if len(energies) != len(conformers) or len(energies) != config['search']['runs_per_seed']:
                raise ValueError('Pose count differs from requested searches')
            seed_valid, seed_pose_rows = [], []
            for i, (conf, energy) in enumerate(zip(conformers, energies), 1):
                coords = conf.GetPositions()[list(match)]
                aligned = Chem.Mol(context['molecule'])
                aligned.RemoveAllConformers()
                candidate_conf = Chem.Conformer(aligned.GetNumAtoms())
                for index, point in enumerate(coords):
                    candidate_conf.SetAtomPosition(index, point)
                aligned.AddConformer(candidate_conf)
                Chem.AssignStereochemistryFrom3D(aligned, replaceExistingTags=True)
                issues, checks = geometry_checks(context, coords, settings, receptor, box, aligned.GetConformer())
                if plain_smiles(aligned) != reference_graph:
                    issues.append('3D_stereochemistry_changed')
                if not math.isfinite(float(energy)):
                    issues.append('nonfinite_energy')
                row = {'product_id': product['product_id'], 'seed': seed, 'pose_index': i,
                       'docking_score_kcal_mol': float(energy), 'chemistry_geometry_valid': not issues,
                       'issues': ';'.join(issues), 'within_seed_distinct_rank': '', **checks}
                seed_pose_rows.append(row)
                if not issues:
                    record = {'xyz': coords, 'score': float(energy), 'seed': seed, 'pose_index': i, 'row': row}
                    seed_valid.append(record)
            reps = cluster_poses(seed_valid, context, settings['distinct_pose_rmsd_angstrom'])
            for rank, index in enumerate(reps, 1):
                seed_valid[index]['row']['within_seed_distinct_rank'] = rank
            selected = [seed_valid[i] for i in reps[:settings['top_poses_per_seed']]]
            writer = Chem.SDWriter(str(pose_folder/f'seed_{seed}_top5.sdf'))
            for record in selected:
                pose = Chem.Mol(context['molecule'])
                pose.RemoveAllConformers()
                conf = Chem.Conformer(pose.GetNumAtoms())
                for index, point in enumerate(record['xyz']):
                    conf.SetAtomPosition(index, point)
                pose.AddConformer(conf)
                pose.SetProp('_Name', f"{product['product_id']} seed {seed} pose {record['pose_index']}")
                pose.SetProp('candidate_aliases', json.dumps(product['aliases']))
                for k, v in record['row'].items():
                    pose.SetProp(k, str(v))
                writer.write(pose)
            writer.close()
            seed_results.append({'seed': seed, 'status': 'complete', 'error': '', 'poses': len(energies),
                                 'chemistry_geometry_valid_poses': len(seed_valid),
                                 'no_severe_overlap_poses': sum(r['row']['no_severe_overlap'] for r in seed_valid),
                                 'distinct_poses': len(reps),
                                 'best_score_kcal_mol': min([r['score'] for r in seed_valid], default=None)})
            all_valid.extend(seed_valid)
            top_records.extend(selected)
            pose_rows.extend(seed_pose_rows)
        except Exception as error:
            seed_results.append({'seed': seed, 'status': 'analysis_error', 'error': redact_paths(str(error))})
    representatives = cluster_poses(top_records, context, settings['distinct_pose_rmsd_angstrom'])
    cluster_rows = []
    for cluster_id, rep in enumerate(representatives, 1):
        members = [r for r in top_records if r['cluster']==cluster_id]
        top1_members = [r for r in members if r['row']['within_seed_distinct_rank']==1]
        cluster_rows.append({'cluster': cluster_id, 'representative_seed': top_records[rep]['seed'],
                             'representative_pose_index': top_records[rep]['pose_index'],
                             'best_score_kcal_mol': top_records[rep]['score'],
                             'seed_support_top5': len({r['seed'] for r in members}),
                             'seed_support_top1': len({r['seed'] for r in top1_members}),
                             'top5_members': len(members),
                             'no_severe_overlap_members': sum(r['row']['no_severe_overlap'] for r in members)})
    clean = [r for r in all_valid if r['row']['no_severe_overlap']]
    best = min(all_valid, key=lambda r:r['score']) if all_valid else None
    result = {'product_id': product['product_id'], 'aliases': product['aliases'],
              'status': 'complete' if all(r['status']=='complete' for r in seed_results) else 'execution_or_analysis_error',
              'ligand_heavy_atoms': context['n'], 'seeds_completed': sum(r['status']=='complete' for r in seed_results),
              'poses': len(pose_rows), 'chemistry_geometry_valid_poses': len(all_valid), 'no_severe_overlap_poses': len(clean),
              'best_score_kcal_mol': best['score'] if best else None,
              'best_no_severe_overlap_score_kcal_mol': min([r['score'] for r in clean], default=None),
              'median_seed_best_score_kcal_mol': float(np.median([r['best_score_kcal_mol'] for r in seed_results if r.get('best_score_kcal_mol') is not None])) if all_valid else None,
              'best_score_cluster_seed_support_top5': cluster_rows[0]['seed_support_top5'] if cluster_rows else 0,
              'largest_cluster_seed_support_top5': max([c['seed_support_top5'] for c in cluster_rows], default=0),
              'best_pose_severe_receptor_overlap_pairs': best['row']['severe_receptor_overlap_pairs'] if best else None,
              'seed_results': seed_results, 'clusters': cluster_rows}
    uniform_csv(folder/'pose_metrics.csv', pose_rows)
    uniform_csv(folder/'seed_metrics.csv', seed_results)
    uniform_csv(folder/'cluster_metrics.csv', cluster_rows)
    save_json(folder/'analysis.json', result)
    return result


def uniform_csv(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    write_csv(path, [{k:r.get(k, '') for k in keys} for r in rows])


def launch_command(product, seed, output, config):
    search = config['search']
    prefix = output/product['product_id']/'raw'/f'seed_{seed}'
    return [str(ROOT/'tools/AutoDock-GPU/bin/autodock_gpu'), '--flexres', str(ROOT/product['input_dir']/'adduct_flex.pdbqt'),
            '--ffile', str(ROOT/config['reference_preparation']/'grids/receptor_rigid.maps.fld'),
            '--nrun', str(search['runs_per_seed']), '--nev', str(search['max_evaluations']),
            '--ngen', str(search['max_generations']), '--psize', str(search['population_size']),
            '--lsit', str(search['local_search_iterations']), '--heuristics', str(int(search['heuristics'])),
            '--autostop', str(int(search['autostop'])), '--seed', f'{seed},{seed+1000},{seed+2000}', '--resnam', str(prefix)]


def summarize(output, state):
    config = state['configuration']
    receptor = receptor_data(ROOT/config['reference_preparation'])
    box = grid_box(ROOT/config['reference_preparation'])
    summaries = []
    for product in state['products']:
        complete = all(any(e['product_id']==product['product_id'] and e['seed']==seed for e in state['executions']) for seed in config['seeds'])
        if complete:
            summaries.append(analyze_product(product, output, config, state['executions'], receptor, box))
    state['product_results'] = summaries
    rows = []
    for r in summaries:
        for alias in r['aliases']:
            rows.append({**alias, **{k:v for k,v in r.items() if k not in ('aliases','seed_results','clusters')}})
    uniform_csv(output/'variant_summary.csv', rows)
    counts = Counter(r['status'] for r in summaries)
    finished = len(summaries)==len(state['products'])
    state['status'] = ('complete' if not counts['execution_or_analysis_error'] else 'complete_with_errors') if finished else 'running'
    state['analysis_script_sha256'] = sha(__file__)
    state['output_sha256'] = {str(p.relative_to(output)):sha(p) for p in output.rglob('*')
                              if p.is_file() and 'raw' not in p.relative_to(output).parts and p.name!='docking.json'}
    save_json(output/'docking.json', state)
    return state


def initialize(config_path):
    settings = tomllib.loads(config_path.read_text())
    review_path = ROOT/settings['review']
    review = json.loads(review_path.read_text())
    if review['status']!='complete':
        raise ValueError('Review is incomplete or superseded')
    preparation = ROOT/review['preparation']
    if sha(preparation/'preparation.json')!=review['preparation_sha256']:
        raise ValueError('Candidate preparation changed after review')
    prepared = json.loads((preparation/'preparation.json').read_text())
    verify_hashes(prepared['input_sha256'])
    verify_hashes({str((preparation/p).relative_to(ROOT)):h for p,h in prepared['output_sha256'].items()})
    for name, expected in review['output_sha256'].items():
        if sha(review_path.parent/name)!=expected:
            raise ValueError('Review output changed')
    shared = tomllib.loads((ROOT/settings['search_config']).read_text())
    active_path = ROOT/'tools/docking/active_reference.json'
    active = json.loads(active_path.read_text())
    benchmark_path = ROOT/active['benchmark']
    benchmark = json.loads(benchmark_path.read_text())
    if active['entry']!='9BC2' or sha(benchmark_path)!=active['benchmark_sha256'] or not benchmark['passed']:
        raise ValueError('Expected passed 9BC2 reference benchmark')
    verify_benchmark_inputs(benchmark)
    if shared['preparation_dir']!=benchmark['configuration']['preparation_dir']:
        raise ValueError('Selected receptor and benchmark differ')
    config = {**settings, 'reference_preparation': shared['preparation_dir'], 'seeds': shared['seeds'],
              'search': dict(shared['search'], runs_per_seed=settings['runs_per_seed'])}
    products = selected_products(review, preparation)
    for product in products:
        context_for(product)
    inputs = {str(config_path.relative_to(ROOT)):sha(config_path),
              settings['search_config']:sha(ROOT/settings['search_config']), str(review_path.relative_to(ROOT)):sha(review_path),
              str((preparation/'preparation.json').relative_to(ROOT)):sha(preparation/'preparation.json'),
              'tools/docking/active_reference.json':sha(active_path), active['benchmark']:sha(benchmark_path),
              str(Path(__file__).relative_to(ROOT)):sha(__file__)}
    inputs.update({p:h for p,h in benchmark['input_sha256'].items() if not p.endswith('/preparation.json')})
    for product in products:
        for name in ('adduct_start.sdf','adduct_flex.pdbqt'):
            path = ROOT/product['input_dir']/name
            inputs[str(path.relative_to(ROOT))] = sha(path)
    output = ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    output.mkdir(parents=True)
    for p in products:
        (output/p['product_id']/'raw').mkdir(parents=True)
    state = {'status':'running', 'started_at_utc':datetime.now(timezone.utc).isoformat(),
             'authorization':'User authorized exploratory docking of the reviewed pilot set; deferred candidates excluded from execution',
             'configuration':config, 'input_sha256':inputs, 'execution_script_sha256':sha(__file__),
             'products':products, 'executions':[], 'candidate_count':len(review['pilot_candidate_ids']),
             'variant_records':review['pilot_variant_count'], 'unique_products':len(products),
             'planned_searches':len(products)*len(config['seeds'])*config['search']['runs_per_seed'],
             'interpretation':'Exploratory pose/score screen only. No candidate native RMSD, validated affinity ranking, or potency prediction.',
             'model_limits':review['limitations']+['Rigid repaired 9BC2 receptor, His335 HIP, no waters or pH-state enumeration',
                 'Clashes use heavy-atom vdW overlap >1 A, excluding covalently linked Cys277; counts are review flags',
                 'Consensus counts top-five distinct poses per seed within the same product, without superposition',
                 'Ten searches per seed; native redocking budget and accuracy gate are not applied to candidates'],
             'product_results':[]}
    save_json(output/'docking.json', state)
    return output, state


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/candidate_docking.toml')
    parser.add_argument('--resume', type=Path)
    parser.add_argument('--analyze-only', type=Path)
    args = parser.parse_args()
    if args.resume or args.analyze_only:
        output = (ROOT/(args.resume or args.analyze_only)).resolve()
        state = json.loads((output/'docking.json').read_text())
        verify_hashes(state['input_sha256'])
    else:
        output, state = initialize(ROOT/args.config)
    print(json.dumps({'output':str(output.relative_to(ROOT)), 'unique_products':state['unique_products'],
                      'planned_searches':state['planned_searches']}), flush=True)
    if not args.analyze_only:
        total = len(state['products'])*len(state['configuration']['seeds'])
        for product in state['products']:
            for seed in state['configuration']['seeds']:
                if any(e['product_id']==product['product_id'] and e['seed']==seed for e in state['executions']):
                    continue
                command = launch_command(product, seed, output, state['configuration'])
                print(f"Job {len(state['executions'])+1}/{total}: {product['product_id']} seed {seed}", flush=True)
                started = time.monotonic()
                item = {'product_id':product['product_id'], 'seed':seed,
                        'command':redact_paths(' '.join(command))}
                try:
                    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True,
                                            timeout=state['configuration']['per_seed_timeout_seconds'])
                    (output/product['product_id']/'raw'/f'seed_{seed}.log').write_text(redact_paths(result.stdout+result.stderr))
                    item['exit_code'] = result.returncode
                except subprocess.TimeoutExpired:
                    item.update(exit_code=-1, error='Per-seed timeout exceeded')
                item['elapsed_seconds'] = round(time.monotonic()-started, 3)
                for path in (output/product['product_id']/'raw').glob(f'seed_{seed}.*'):
                    if path.suffix in ('.xml','.dlg','.log'):
                        path.write_text(redact_paths(path.read_text()))
                state['executions'].append(item)
                save_json(output/'docking.json', state)
                print(f"Finished job; exit {item['exit_code']}; {item['elapsed_seconds']} seconds", flush=True)
                if item['exit_code'] != 0:
                    state['status']='paused_execution_error'
                    save_json(output/'docking.json', state)
                    return 1
            # Save usable results after each product; interrupted batches resume
            # without repeating successful engine jobs.
            summarize(output, state)
            latest = state['product_results'][-1]
            print(json.dumps({k:latest[k] for k in ('product_id','status','best_score_kcal_mol',
                                                     'chemistry_geometry_valid_poses','no_severe_overlap_poses')}), flush=True)
    summarize(output, state)
    print(json.dumps({'output':str(output.relative_to(ROOT)), 'status':state['status'],
                      'products_completed':len(state['product_results'])}), flush=True)
    return 0 if state['status']=='complete' else 1


if __name__=='__main__':
    sys.exit(main())
