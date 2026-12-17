"""His335 HIP/HID/HIE score sensitivity of the fixed, consistently refined poses."""
import argparse
import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem

from run_redocking import ROOT, save_json, write_csv, verify_benchmark_inputs
from analyze_ranking import read_atoms, execute, input_score, engine_command, GridTerms


def fingerprint(atoms):
    return {(a['residue'],a['resname'],a['name']):(a['type'],a['charge'],tuple(a['xyz']))
            for a in atoms if a['residue'].replace(' ','')!='A335'}


def make_receptor(state, prep, directory):
    directory.mkdir()
    # Retain every heavy coordinate; remove only His335 H so the requested template sets its state.
    lines=[]
    for line in (prep/'protein_H.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')) and line[21]=='A' and int(line[22:26])==335 and line[76:78].strip()=='H':continue
        lines.append(line)
    input_path=directory/'protein_H.pdb';input_path.write_text('\n'.join(lines)+'\n')
    params=json.loads((prep/'preparation.json').read_text())['grid']
    size=[str(n*params['spacing_angstrom']) for n in params['npts']]
    command=['mk_prepare_receptor.py','-i',str(input_path),'-o',str(directory/'receptor'),'-p','-g','-j',
        '-f','A:277','--set_template',f'A:277=CYS,A:335={state}',
        '--box_center',*map(str,params['center_angstrom']),'--box_size',*size]
    execute(command,directory/'preparation.log')
    receptor=directory/'receptor_rigid.pdbqt'
    if fingerprint(read_atoms(receptor))!=fingerprint(read_atoms(prep/'receptor_rigid.pdbqt')):
        raise ValueError('Protonation control changed atoms outside His335')
    polymer=json.loads((directory/'receptor.json').read_text())
    monomer=polymer['monomers']['A:335']
    if monomer['residue_template_key']!=state:raise ValueError('Incorrect His335 template')
    mol=Chem.JSONToMols(monomer['rdkit_mol'])[0]
    if Chem.GetFormalCharge(mol)!=0:raise ValueError('Neutral His335 control is not neutral')
    gpf=directory/'receptor_rigid.gpf'
    data={l.split()[0]:l.split()[1:] for l in gpf.read_text().splitlines() if l.strip()}
    if list(map(int,data['npts']))!=params['npts'] or float(data['spacing'][0])!=params['spacing_angstrom']:
        raise ValueError('Sensitivity grid geometry differs from baseline')
    if not np.allclose(list(map(float,data['gridcenter'])),params['center_angstrom'],atol=1e-6):
        raise ValueError('Sensitivity grid center differs')
    execute(['autogrid4','-p',gpf.name,'-l','autogrid.glg'],directory/'autogrid.log',cwd=directory)
    return receptor,{'template':state,'formal_charge':Chem.GetFormalCharge(mol),
        'receptor_sha256':hashlib.sha256(receptor.read_bytes()).hexdigest(),
        'gpf_sha256':hashlib.sha256(gpf.read_bytes()).hexdigest(),
        'map_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in directory.glob('*.map')},
        'other_receptor_atoms_identical':True,'grid_geometry_identical':True}


def main():
    parser=argparse.ArgumentParser();parser.add_argument('ranking_dir',type=Path);args=parser.parse_args()
    ranking_dir=ROOT/args.ranking_dir
    ranking=json.loads((ranking_dir/'ranking.json').read_text())
    if ranking['status']!='complete':raise ValueError('Ranking comparison has not completed')
    benchmark=ROOT/ranking['configuration']['benchmark_dir'];state=json.loads((benchmark/'benchmark.json').read_text())
    verify_benchmark_inputs(state);prep=ROOT/state['configuration']['preparation_dir']
    out=prep.parent/'protonation'/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    (out/'raw').mkdir(parents=True)
    manifest={'status':'running','ranking_dir':str(args.ranking_dir),
        'ranking_manifest_sha256':hashlib.sha256((ranking_dir/'ranking.json').read_bytes()).hexdigest(),
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'states':['HIP','HID','HIE'],'method':'Fixed refined poses; same ligand charges and geometry; rebuild only His335 protonation and receptor maps; score-only comparisons',
        'limitations':'Sensitivity of 11 selected poses, not a pKa determination or a new docking benchmark',
        'settings':{'score_mode':'--rlige 1 input-pose energy; accompanying tiny search discarded'},'models':{}}
    save_json(out/'protonation.json',manifest)
    all_rows=[];his_atoms=[]
    baseline={r['pose']:r for r in csv.DictReader((ranking_dir/'pose_comparison.csv').open()) if r['phase']=='after'}
    for prot in ['HIP','HID','HIE']:
        print('Scoring His335 '+prot,flush=True)
        if prot=='HIP':
            receptor=prep/'receptor_rigid.pdbqt';grids=prep/'grids'
            metadata={'template':'HIP','formal_charge':1,'receptor_sha256':hashlib.sha256(receptor.read_bytes()).hexdigest()}
        else:
            receptor,metadata=make_receptor(prot,prep,out/'raw'/prot);grids=receptor.parent
        manifest['models'][prot]=metadata
        grid=GridTerms(grids)
        for a in read_atoms(receptor):
            if a['residue'].replace(' ','')=='A335':
                his_atoms.append({'state':prot,'atom':a['name'],'type':a['type'],'charge':a['charge'],
                    'x':a['xyz'][0],'y':a['xyz'][1],'z':a['xyz'][2]})
        for item in ranking['selections']:
            pose=ROOT/item['refined_path'];prefix=out/'raw'/f"{prot}_{item['label']}"
            command=[str(ROOT/'tools/AutoDock-GPU/bin/autodock_gpu'),'--flexres',str(pose),
                '--ffile',str(grids/'receptor_rigid.maps.fld'),'--nrun','1','--psize','2',
                '--nev','1','--ngen','1','--lsit','1','--heuristics','0','--autostop','0',
                '--seed','101,1101,2101','--rlige','1','--resnam',str(prefix)]
            score=input_score(execute(command,prefix.with_suffix('.log')))
            original=float(baseline[item['label']]['docking_score_kcal_mol'])
            if prot=='HIP' and abs(score-original)>.05:raise ValueError('Baseline fixed-pose score did not reproduce')
            terms=grid.terms(read_atoms(pose)[2:])
            all_rows.append({'state':prot,'pose':item['label'],'seed':item['seed'],
                'selection':item['selection'],'ligand_rmsd_angstrom':baseline[item['label']]['ligand_rmsd_angstrom'],
                'docking_score_kcal_mol':score,'change_from_HIP_kcal_mol':score-original,
                'receptor_map_total_kcal_mol':float(terms.sum()),'receptor_electrostatic_kcal_mol':float(terms[:,1].sum()),
                'internal_score_residual_kcal_mol':score-float(terms.sum())})
        write_csv(out/'score_sensitivity.csv',all_rows);write_csv(out/'his335_atoms.csv',his_atoms)
        save_json(out/'protonation.json',manifest)
    manifest['status']='complete';save_json(out/'protonation.json',manifest)
    print('Results: '+str(out.relative_to(ROOT)),flush=True)


if __name__=='__main__':main()
