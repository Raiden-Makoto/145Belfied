"""Paired Glu329 distal-tip sensitivity with unchanged observed protein coordinates."""
import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
import time
import tomllib
from datetime import datetime,timezone
from pathlib import Path
import warnings
warnings.filterwarnings('ignore',message='to-Python converter for .* already registered.*')
import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from mmtbx.rotamer.sidechain_angles import SidechainAngles

from run_redocking import ROOT,save_json,redact_paths,verify_benchmark_inputs,analysis_context,analyze_seed
from dock_candidates import sha,verify_hashes,launch_command,uniform_csv
from validate_ranking import coordinates,rotate_group,execute

TIP=('CD','OE1','OE2')
PRODUCTS=('candidate_006_site_01_stereo_01','candidate_053_site_01_stereo_02','candidate_053_site_01_stereo_01')


def dihedral(xyz,index,names):
    conf=Chem.Conformer(len(xyz))
    for i,p in enumerate(xyz):conf.SetAtomPosition(i,p)
    return GetDihedralDeg(conf,*[index[n] for n in names])


def rotate_tip(local,targets):
    index={l[12:16].strip():i for i,l in enumerate(local)};xyz=np.asarray([coordinates(l) for l in local])
    original=xyz.copy()
    for names,moving,target in [(('CA','CB','CG','CD'),['CD','OE1','OE2','HG2','HG3'],targets[1]),
                                (('CB','CG','CD','OE1'),['OE1','OE2'],targets[2])]:
        current=dihedral(xyz,index,names)
        xyz=rotate_group(xyz,[index[n] for n in moving if n in index],index[names[1]],index[names[2]],math.radians(target-current))
        if abs((dihedral(xyz,index,names)-target+180)%360-180)>.001:raise ValueError('Tip torsion construction failed')
    allowed=set(TIP)|{'HG2','HG3'}
    if any(np.max(np.abs(xyz[i]-original[i]))>1e-9 for name,i in index.items() if name not in allowed):
        raise ValueError('Observed atom moved')
    return {name:xyz[i] for name,i in index.items()},xyz[[index[n] for n in TIP]]


def replace_coordinates(text,positions,allowed):
    output=[]
    for line in text.splitlines():
        name=line[12:16].strip()
        if line.startswith(('ATOM  ','HETATM')) and line[21]=='A' and int(line[22:26])==329 and name in allowed:
            line=line[:30]+''.join(f'{v:8.3f}' for v in positions[name])+line[54:]
        output.append(line)
    return '\n'.join(output)+'\n'


def prepare_alternate(folder,base,name,targets):
    folder.mkdir(parents=True);grid=folder/'grids';grid.mkdir();raw=folder/'raw';raw.mkdir()
    protein=(base/'protein_H.pdb').read_text();local=[l for l in protein.splitlines() if l.startswith('ATOM') and l[21]=='A' and int(l[22:26])==329]
    positions,tip=rotate_tip(local,targets)
    environment=[l for l in protein.splitlines() if l.startswith('ATOM') and int(l[22:26])!=329 and l[76:78].strip() not in ('H','D')]
    pt=Chem.GetPeriodicTable();radii=np.asarray([pt.GetRvdw(pt.GetAtomicNumber(l[76:78].strip())) for l in environment])
    distances=np.linalg.norm(tip[:,None,:]-np.asarray([coordinates(l) for l in environment])[None,:,:],axis=2)
    overlap=np.asarray([1.7,1.55,1.55])[:,None]+radii-distances
    if distances.min()<1.65 or overlap.max()>1:raise ValueError('Protein-only clash gate failed for '+name)
    (folder/'protein_H.pdb').write_text(replace_coordinates(protein,positions,set(TIP)|{'HG2','HG3'}))
    source=(base/'receptor_rigid.pdbqt').read_text();changed=replace_coordinates(source,positions,set(TIP));(folder/'receptor_rigid.pdbqt').write_text(changed)
    differing=[(a[12:16].strip(),a,b) for a,b in zip(source.splitlines(),changed.splitlines()) if a!=b]
    if {n for n,a,b in differing}!=set(TIP) or any(a[:30]+a[54:]!=b[:30]+b[54:] for n,a,b in differing):
        raise ValueError('Only the three intended PDBQT coordinates may change')
    for file in ('native_adduct_bound.sdf','native_adduct_start.sdf','native_atom_mapping.csv','adduct_flex.pdbqt'):
        shutil.copyfile(base/file,folder/file)
    with (base/'repair_atoms.csv').open() as f:rows=list(csv.DictReader(f))
    for row in rows:
        if row['residue']=='329':
            row.update(source='Glu329 constrained-tip rotamer '+name,**dict(zip(('x','y','z'),positions[row['atom']])))
    uniform_csv(folder/'repair_atoms.csv',rows)
    for file in ('receptor_rigid.gpf','boron-silicon-atom_par.dat'):shutil.copyfile(base/'grids'/file,grid/file)
    shutil.copyfile(folder/'receptor_rigid.pdbqt',grid/'receptor_rigid.pdbqt')
    execute(['autogrid4','-p','receptor_rigid.gpf','-l','autogrid.glg'],grid,raw/'grid.log')
    for p in grid.iterdir():
        if p.is_file():p.write_text(redact_paths(p.read_text()))
    return {'rotamer_library_name':name,'library_chi_angles':targets,
            'chi1_policy':'Observed N/CA/CB/CG retained; library chi1 used only to choose nearest family',
            'max_protein_vdw_overlap_A':float(overlap.max()),'minimum_other_residue_distance_A':float(distances.min()),
            'changed_receptor_atoms':list(TIP),'changed_protein_H_atoms':list(TIP)+['HG2','HG3']}


def initialize(config_path):
    settings=tomllib.loads(config_path.read_text());source=ROOT/settings['source_run'];prior=json.loads((source/'docking.json').read_text());analysis=json.loads((source/'analysis.json').read_text())
    if prior['status']!='complete':raise ValueError('Expected completed ensemble comparison')
    verify_hashes(prior['input_sha256']);verify_hashes({str((source/p).relative_to(ROOT)):h for p,h in prior['output_sha256'].items()})
    ensemble_path=ROOT/prior['source_ensemble'];ensemble=json.loads(ensemble_path.read_text())
    if tuple(settings['products'])!=PRODUCTS:raise ValueError('Unexpected sensitivity scope')
    if set(settings['seeds'])&{j['seed'] for j in prior['plan']} or len(set(settings['seeds']))!=5:raise ValueError('Need five distinct fresh paired seeds')
    shared=tomllib.loads((ROOT/settings['search_config']).read_text());base=ROOT/shared['preparation_dir']
    if shared['search']!=prior['configuration']['search'] or settings['native_runs_per_seed']!=shared['search']['runs_per_seed']:raise ValueError('Native/search protocol changed')
    evaluation=tomllib.loads((ROOT/settings['evaluation_config']).read_text())['evaluation']
    active_path=ROOT/'tools/docking/active_reference.json';active=json.loads(active_path.read_text());benchmark_path=ROOT/active['benchmark'];benchmark=json.loads(benchmark_path.read_text())
    if not benchmark['passed'] or sha(benchmark_path)!=active['benchmark_sha256']:raise ValueError('Original native benchmark changed')
    verify_benchmark_inputs(benchmark)
    members=[];products=[]
    for canonical in PRODUCTS:
        result=next(r for r in analysis['results'] if r['product_id']==canonical)
        lead=next(m for m in ensemble['members'] if m['member_id']==result['combined_leading_member'])
        pair=[m for m in ensemble['members'] if m['canonical_product_id']==canonical and m['assignment_id']==lead['assignment_id'] and m['role']=='new_ensemble_member']
        if len(pair)!=2 or lead not in pair:raise ValueError('Expected frozen winning input plus matching same-assignment core counterpart')
        members.extend(pair);products.append(next(p for p in ensemble['products'] if p['product_id']==canonical))
    out=ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out.mkdir(parents=True)
    state={'status':'preparing','configuration':{**settings,'search':shared['search'],'native_evaluation':shared['evaluation'],'evaluation':evaluation},
           'source_ensemble':str(ensemble_path.relative_to(ROOT)),'members':members,'products':products,'variants':[],
           'executions':[],'planned_searches':2550,'planned_jobs':105,'docking_performed':False,
           'scope':'Targeted same-amide-assignment core pairs; two Glu-contact products plus stable 53 stereo01 comparison; equal inputs and seeds across receptor variants'}
    save_json(out/'experiment.json',state)
    local=[l for l in (base/'protein_H.pdb').read_text().splitlines() if l.startswith('ATOM') and l[21]=='A' and int(l[22:26])==329]
    index={l[12:16].strip():i for i,l in enumerate(local)};chi1=dihedral(np.asarray([coordinates(l) for l in local]),index,('N','CA','CB','CG'))
    library=SidechainAngles(False).get_rotamers('GLU');closest=min(library,key=lambda n:abs((library[n][0]-chi1+180)%360-180))[0]
    if any(n[0]!=closest for n in settings['alternate_tip_rotamers']):raise ValueError('Alternate targets outside observed-chi1 nearest library family')
    state['variants'].append({'variant_id':'baseline','preparation_dir':str(base.relative_to(ROOT)),'native_status':'pending','audit':{'changed_receptor_atoms':[]}})
    for name in settings['alternate_tip_rotamers']:
        folder=out/'receptors'/name.replace('-','_');audit=prepare_alternate(folder,base,name,library[name])
        state['variants'].append({'variant_id':name.replace('-','_'),'preparation_dir':str(folder.relative_to(ROOT)),'native_status':'pending','audit':audit})
        print('Prepared Glu329 tip variant '+name,flush=True)
    paths=[config_path,source/'docking.json',source/'analysis.json',ensemble_path,Path(__file__),ROOT/'scripts/docking/dock_candidates.py',ROOT/'scripts/docking/run_redocking.py',
           ROOT/'scripts/docking/validate_ranking.py',ROOT/settings['search_config'],ROOT/settings['evaluation_config'],active_path,benchmark_path]
    hashes={str(p.relative_to(ROOT)):sha(p) for p in paths};hashes.update(prior['input_sha256'])
    for variant in state['variants']:
        prep=ROOT/variant['preparation_dir']
        for file in ('protein_H.pdb','receptor_rigid.pdbqt','repair_atoms.csv','native_adduct_bound.sdf','native_adduct_start.sdf','native_atom_mapping.csv','adduct_flex.pdbqt'):
            path=prep/file;hashes[str(path.relative_to(ROOT))]=sha(path)
        for path in (prep/'grids').iterdir():
            if path.is_file():hashes[str(path.relative_to(ROOT))]=sha(path)
    state['input_sha256']=hashes;state['status']='running';save_json(out/'experiment.json',state);return out,state


def run_job(out,state,variant,member_id,input_dir,seed,runs,role):
    job_id=f"{variant['variant_id']}__{member_id}__seed_{seed}"
    old=next((e for e in state['executions'] if e['job_id']==job_id and e['exit_code']==0),None)
    if old:
        verify_hashes({str((out/p).relative_to(ROOT)):h for p,h in old['raw_sha256'].items()});return
    config={**state['configuration'],'reference_preparation':variant['preparation_dir'],
            'search':{**state['configuration']['search'],'runs_per_seed':runs}}
    directory=out/'variants'/variant['variant_id'];raw=directory/member_id/'raw';raw.mkdir(parents=True,exist_ok=True)
    command=launch_command({'product_id':member_id,'input_dir':input_dir},seed,directory,config)
    print(f"Job {len(state['executions'])+1}/{state['planned_jobs']}: {variant['variant_id']} {member_id} seed {seed} ({runs} searches)",flush=True)
    started=time.monotonic();record={'job_id':job_id,'variant_id':variant['variant_id'],'member_id':member_id,'seed':seed,'runs':runs,'role':role,'command':redact_paths(' '.join(command))}
    try:
        proc=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,timeout=config['per_job_timeout_seconds'])
        record['exit_code']=proc.returncode;log=redact_paths(proc.stdout+proc.stderr);(raw/f'seed_{seed}.log').write_text(log)
        if proc.returncode==0 and 'Apple M3 Pro' not in log:record.update(exit_code=-2,error='Expected Apple M3 Pro GPU')
    except subprocess.TimeoutExpired:record.update(exit_code=-1,error='Per-job timeout exceeded')
    record['elapsed_seconds']=round(time.monotonic()-started,3);record['raw_sha256']={}
    for path in raw.glob(f'seed_{seed}.*'):
        if path.suffix in ('.xml','.dlg','.log'):
            path.write_text(redact_paths(path.read_text()));record['raw_sha256'][str(path.relative_to(out))]=sha(path)
    if record['exit_code']==0 and not (raw/f'seed_{seed}.dlg').exists():record.update(exit_code=-3,error='Missing DLG')
    state['executions']=[e for e in state['executions'] if e['job_id']!=job_id]+[record];state['docking_performed']=True
    if record['exit_code']:state['status']='paused_execution_error'
    save_json(out/'experiment.json',state)
    if record['exit_code']:raise RuntimeError('Execution stopped: '+job_id)


def native_gate(out,state,variant):
    prep=ROOT/variant['preparation_dir'];context=analysis_context(prep,state['configuration']['native_evaluation']);folder=out/'variants'/variant['variant_id']/'9BC2_native_control';(folder/'poses').mkdir(exist_ok=True)
    rows=[];summaries=[]
    for seed in state['configuration']['seeds']:
        poses,result=analyze_seed(seed,folder/'raw'/f'seed_{seed}.dlg',context,state['configuration']['native_evaluation'],folder/'poses')
        if len(poses)!=50:raise ValueError('Native pose count changed')
        rows.extend(poses);summaries.append(result)
    uniform_csv(folder/'pose_metrics.csv',rows);uniform_csv(folder/'seed_metrics.csv',summaries)
    variant['native_results']=summaries;variant['native_status']='passed' if sum(r['passed'] for r in summaries)>=4 else 'failed'
    save_json(out/'experiment.json',state);print(variant['variant_id']+' native recovery: '+str(sum(r['passed'] for r in summaries))+'/5',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',default='runs/glu329_sensitivity.toml');parser.add_argument('--resume');args=parser.parse_args()
    if args.resume:
        out=ROOT/args.resume;state=json.loads((out/'experiment.json').read_text());verify_hashes(state['input_sha256']);state['status']='running'
    else:out,state=initialize(ROOT/args.config)
    print(json.dumps({'output':str(out.relative_to(ROOT)),'planned_searches':state['planned_searches']}),flush=True)
    for variant in state['variants']:
        for seed in state['configuration']['seeds']:
            run_job(out,state,variant,'9BC2_native_control',variant['preparation_dir'],seed,50,'native_reference_control')
        native_gate(out,state,variant)
        if variant['variant_id']=='baseline' and variant['native_status']!='passed':raise RuntimeError('Fresh baseline native control failed')
    for variant in state['variants']:
        if variant['native_status']!='passed':continue
        for member in state['members']:
            for seed in state['configuration']['seeds']:
                run_job(out,state,variant,member['member_id'],member['input_dir'],seed,state['configuration']['candidate_runs_per_seed'],'candidate')
    state['status']='docking_complete_awaiting_analysis';state['executed_searches']=sum(e['runs'] for e in state['executions']);save_json(out/'experiment.json',state)
    print('Sensitivity docking complete; ready for analysis.',flush=True)


if __name__=='__main__':main()
