"""Paired original/independent-preparation follow-up of the six inspected adducts."""
import argparse
import copy
import json
import subprocess
import sys
import time
import tomllib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg

from run_redocking import ROOT, save_json, redact_paths, verify_benchmark_inputs, symmetry_rmsd
from dock_candidates import (sha, verify_hashes, context_for, receptor_data, grid_box,
                             launch_command, analyze_product, uniform_csv)
from prepare_candidate_adducts import prepare_variant, plain_smiles


def secondary_cis_amides(mol):
    result=[]
    for carbon,oxygen,nitrogen in mol.GetSubstructMatches(Chem.MolFromSmarts('[C](=[O])-[N;H1]')):
        if mol.GetBondBetweenAtoms(carbon,nitrogen).IsInRing():continue
        left=[a.GetIdx() for a in mol.GetAtomWithIdx(carbon).GetNeighbors() if a.GetIdx() not in (oxygen,nitrogen)]
        right=[a.GetIdx() for a in mol.GetAtomWithIdx(nitrogen).GetNeighbors() if a.GetIdx()!=carbon]
        if left and right:
            angle=GetDihedralDeg(mol.GetConformer(),left[0],carbon,nitrogen,right[0])
            if abs(angle)<30:result.append({'carbon':carbon,'nitrogen':nitrogen,'angle_degrees':angle})
    return result


def selected_source_products(shortlist, pilot):
    ids=[r['product_id'] for r in shortlist['shortlist']]
    if len(ids)!=len(set(ids)) or len(ids)!=shortlist['unique_products']:
        raise ValueError('Shortlist unique-product scope is inconsistent')
    products=[]
    for selected in shortlist['shortlist']:
        product=copy.deepcopy(next(p for p in pilot['products'] if p['product_id']==selected['product_id']))
        if product['aliases']!=selected['aliases']:raise ValueError('Candidate aliases changed')
        product['followup_role']=selected['role']
        products.append(product)
    return products


def initialize(config_path):
    settings=tomllib.loads(config_path.read_text())
    shortlist_path=ROOT/settings['shortlist'];shortlist=json.loads(shortlist_path.read_text())
    inspection_path=ROOT/shortlist['source_inspection'];inspection=json.loads(inspection_path.read_text())
    if sha(inspection_path)!=shortlist['source_inspection_sha256']:raise ValueError('Inspection changed after shortlisting')
    verify_hashes(inspection['input_sha256'])
    verify_hashes({str((inspection_path.parent/p).relative_to(ROOT)):h for p,h in inspection['output_sha256'].items()})
    pilot_dir=ROOT/inspection['docking_run'];pilot_path=pilot_dir/'docking.json';pilot=json.loads(pilot_path.read_text())
    if pilot['status']!='complete':raise ValueError('Pilot is incomplete')
    verify_hashes(pilot['input_sha256'])
    verify_hashes({str((pilot_dir/p).relative_to(ROOT)):h for p,h in pilot['output_sha256'].items()})
    if set(settings['seeds']) & set(pilot['configuration']['seeds']):raise ValueError('Follow-up requires fresh random seeds')
    if len(settings['seeds'])!=len(set(settings['seeds'])):raise ValueError('Repeated follow-up seeds')
    shared=tomllib.loads((ROOT/settings['search_config']).read_text())
    evaluation=tomllib.loads((ROOT/settings['evaluation_config']).read_text())['evaluation']
    active_path=ROOT/'tools/docking/active_reference.json';active=json.loads(active_path.read_text())
    benchmark_path=ROOT/active['benchmark'];benchmark=json.loads(benchmark_path.read_text())
    if active['entry']!='9BC2' or sha(benchmark_path)!=active['benchmark_sha256'] or not benchmark['passed']:
        raise ValueError('Expected verified passing 9BC2 native reference')
    verify_benchmark_inputs(benchmark)
    if shared['preparation_dir']!=pilot['configuration']['reference_preparation']:
        raise ValueError('Follow-up must retain the pilot receptor')
    config={**settings,'reference_preparation':shared['preparation_dir'],'evaluation':evaluation,
            'search':dict(shared['search'],runs_per_seed=settings['runs_per_seed'])}
    output=ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    output.mkdir(parents=True)
    originals=selected_source_products(shortlist,pilot)
    state={'status':'preparing','started_at_utc':datetime.now(timezone.utc).isoformat(),'configuration':config,
           'source_shortlist':settings['shortlist'],'source_pilot':str(pilot_dir.relative_to(ROOT)),
           'source_products':originals,'products':[],'executions':[],'product_results':[],
           'unique_products':len(originals),'preparation_conditions':['original','independent'],
           'variant_records':shortlist['variant_records'],'planned_searches':len(originals)*2*len(settings['seeds'])*settings['runs_per_seed'],
           'scope':'Paired fresh-seed sampling and starting-preparation sensitivity; no receptor change or affinity claim',
           'preparation_audit':[],'execution_script_sha256':sha(__file__)}
    save_json(output/'followup.json',state)
    protein=ROOT/config['reference_preparation']/'protein_H.pdb'
    for original in originals:
        original_context=context_for(original);reference=original_context['molecule'];n=original_context['n']
        if secondary_cis_amides(reference):raise ValueError('Reviewed original has a frozen cis-like secondary amide')
        original_case=copy.deepcopy(original);original_case.update(product_id=original['product_id']+'__original',
                        canonical_product_id=original['product_id'],preparation_condition='original')
        state['products'].append(original_case)
        attempts=[];success=False
        for attempt in range(settings['independent_preparation']['maximum_preparation_attempts']):
            geometry=dict(settings['independent_preparation'])
            geometry['random_seed']+=attempt*100
            geometry['reference_anchor_indices']=[n,n+1,n+2]
            folder=output/'inputs'/original['product_id']/f'attempt_{attempt+1}'
            record={'attempt':attempt+1,'requested_embedding_seed':geometry['random_seed'],'status':'preparing'}
            try:
                checks=prepare_variant(reference,folder,reference,protein,[n,n+1,n+2],original['site_atom_indices'],geometry)
                newmol=Chem.SDMolSupplier(str(folder/'adduct_start.sdf'))[0]
                if secondary_cis_amides(newmol):raise ValueError('New preparation has a cis-like secondary amide')
                if plain_smiles(newmol)!=original['canonical_product_smiles']:raise ValueError('Independent preparation changed the product')
                rmsd=symmetry_rmsd(newmol.GetConformer().GetPositions(),original_context['initial'],
                                  original_context['permutations'],original_context['ligand_indices'])
                if rmsd<geometry['minimum_start_rmsd_angstrom']:raise ValueError('New start is too close to the original')
                new_case=copy.deepcopy(original)
                new_case.update(product_id=original['product_id']+'__independent',canonical_product_id=original['product_id'],
                                preparation_condition='independent',input_dir=str(folder.relative_to(ROOT)))
                context_for(new_case)
                record.update(status='accepted',start_to_original_rmsd_angstrom=rmsd,checks=checks,
                              input_dir=str(folder.relative_to(ROOT)))
                state['products'].append(new_case);success=True
            except Exception as error:
                record.update(status='rejected_preparation',reason=redact_paths(str(error)))
            attempts.append(record)
            if success:break
        state['preparation_audit'].append({'canonical_product_id':original['product_id'],'attempts':attempts})
        save_json(output/'followup.json',state)
        if not success:
            state['status']='preparation_error';save_json(output/'followup.json',state)
            raise ValueError('No checked independent start for '+original['product_id'])
        print(f"Prepared {original['product_id']}: independent start RMSD {rmsd:.2f} A",flush=True)
    paths=[config_path,shortlist_path,inspection_path,pilot_path,active_path,benchmark_path,
           ROOT/settings['search_config'],ROOT/settings['evaluation_config'],Path(__file__),
           ROOT/'scripts/docking/dock_candidates.py',ROOT/'scripts/docking/prepare_candidate_adducts.py',
           ROOT/'scripts/docking/run_redocking.py',protein]
    inputs={str(p.relative_to(ROOT)):sha(p) for p in paths}
    inputs.update({p:h for p,h in benchmark['input_sha256'].items() if not p.endswith('/preparation.json')})
    for product in state['products']:
        context_for(product)
        for name in ('adduct_start.sdf','adduct_flex.pdbqt'):
            path=ROOT/product['input_dir']/name;inputs[str(path.relative_to(ROOT))]=sha(path)
        (output/product['product_id']/'raw').mkdir(parents=True)
    state.update(input_sha256=inputs,status='running')
    save_json(output/'followup.json',state)
    return output,state


def analyze_case(output,state,product,force=False):
    target=output/product['product_id']/'analysis.json'
    if target.exists() and not force:
        result=json.loads(target.read_text())
    else:
        config=state['configuration'];prep=ROOT/config['reference_preparation']
        result=analyze_product(product,output,config,state['executions'],receptor_data(prep),grid_box(prep))
    result.update(canonical_product_id=product['canonical_product_id'],preparation_condition=product['preparation_condition'])
    state['product_results']=[r for r in state['product_results'] if r['product_id']!=product['product_id']]+[result]


def save_results(output,state):
    state['analysis_script_sha256']=sha(__file__)
    state['output_sha256']={str(p.relative_to(output)):sha(p) for p in output.rglob('*')
                           if p.is_file() and p.name!='followup.json' and 'raw' not in p.relative_to(output).parts}
    rows=[{k:v for k,v in r.items() if k not in ('aliases','seed_results','clusters')} for r in state['product_results']]
    uniform_csv(output/'condition_summary.csv',rows)
    if rows:state['output_sha256']['condition_summary.csv']=sha(output/'condition_summary.csv')
    save_json(output/'followup.json',state)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',default='runs/shortlist_followup.toml')
    parser.add_argument('--resume',type=Path)
    parser.add_argument('--analyze-only',type=Path)
    args=parser.parse_args()
    if args.resume or args.analyze_only:
        output=(ROOT/(args.resume or args.analyze_only)).resolve()
        state=json.loads((output/'followup.json').read_text());verify_hashes(state['input_sha256'])
    else:output,state=initialize(ROOT/args.config)
    print(json.dumps({'output':str(output.relative_to(ROOT)),'planned_searches':state['planned_searches']}),flush=True)
    total=len(state['products'])*len(state['configuration']['seeds'])
    for product in state['products']:
        if not args.analyze_only:
            for seed in state['configuration']['seeds']:
                previous=next((e for e in state['executions'] if e['product_id']==product['product_id'] and e['seed']==seed),None)
                if previous and previous['exit_code']==0:continue
                command=launch_command(product,seed,output,state['configuration'])
                print(f"Job {sum(e['exit_code']==0 for e in state['executions'])+1}/{total}: {product['product_id']} seed {seed}",flush=True)
                started=time.monotonic();record={'product_id':product['product_id'],'seed':seed,'command':redact_paths(' '.join(command))}
                try:
                    proc=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,
                                        timeout=state['configuration']['per_seed_timeout_seconds'])
                    record['exit_code']=proc.returncode
                    (output/product['product_id']/'raw'/f'seed_{seed}.log').write_text(redact_paths(proc.stdout+proc.stderr))
                except subprocess.TimeoutExpired:record.update(exit_code=-1,error='Per-seed timeout exceeded')
                record['elapsed_seconds']=round(time.monotonic()-started,3)
                for path in (output/product['product_id']/'raw').glob(f'seed_{seed}.*'):
                    if path.suffix in ('.xml','.dlg','.log'):path.write_text(redact_paths(path.read_text()))
                state['executions']=[e for e in state['executions'] if not (e['product_id']==product['product_id'] and e['seed']==seed)]+[record]
                save_json(output/'followup.json',state)
                print(f"Finished job; exit {record['exit_code']}; {record['elapsed_seconds']} seconds",flush=True)
                if record['exit_code']!=0:
                    state['status']='paused_execution_error';save_json(output/'followup.json',state);return 1
        analyze_case(output,state,product,force=bool(args.analyze_only));save_results(output,state)
        last=state['product_results'][-1]
        print(json.dumps({k:last[k] for k in ('product_id','status','chemistry_geometry_valid_poses','no_severe_overlap_poses','best_score_kcal_mol')}),flush=True)
    state['status']='complete' if all(r['status']=='complete' for r in state['product_results']) else 'complete_with_errors'
    save_results(output,state)
    print(json.dumps({'output':str(output.relative_to(ROOT)),'status':state['status'],'conditions':len(state['product_results'])}),flush=True)
    return 0 if state['status']=='complete' else 1


if __name__=='__main__':sys.exit(main())
