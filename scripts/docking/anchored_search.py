"""DON head placement from protein contacts followed by GPU peptide-arm sampling."""
import copy
import csv
import hashlib
import json
import sys
import tomllib
from datetime import datetime,timezone
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from rdkit import Chem
from meeko import PDBQTMolecule,RDKitMolCreate

from mechanistic_search import MechanisticObjective
from probe_native_basin import cases,TorsionTree
from peptide_geometry import torsion_bonds,rotatable_amides
from analyze_ranking import read_atoms,write_pose,execute
from run_redocking import ROOT,save_json,write_csv,rank_distinct_poses,symmetry_rmsd


def head_library(objective,config):
    head=copy.copy(objective);head.map_indices=objective.map_indices[:4]
    head.types=objective.types[:4];head.charges=objective.charges[:4]
    def energy_gradient(angles):
        full=np.zeros(len(objective.joints));full[:4]=angles;xyz=objective.positions(full)
        receptor,gradient=head.map_energy_gradient(xyz);constraint,g=objective.constraint_gradient(xyz);gradient+=g
        derivatives=[]
        for a,b,group in objective.joints[:4]:
            axis=xyz[b]-xyz[a];axis/=np.linalg.norm(axis)
            derivatives.append(np.sum(gradient[group]*np.cross(axis,xyz[group]-xyz[a])))
        return receptor+constraint,np.array(derivatives)
    rng=np.random.default_rng(197);candidates=[]
    for _ in range(config['head_library_starts']):
        result=minimize(energy_gradient,rng.uniform(-np.pi,np.pi,4),jac=True,method='L-BFGS-B',options={'maxiter':250,'maxls':30,'ftol':1e-10})
        full=np.zeros(len(objective.joints));full[:4]=result.x
        if not objective.valid(full):continue
        xyz=objective.positions(full);energy=head.map_energy_gradient(xyz)[0]
        candidates.append((energy,full,xyz))
    candidates.sort(key=lambda row:row[0]);selected=[]
    core=objective.pdb_to_full[2:6]
    for candidate in candidates:
        if all(np.sqrt(np.mean(np.sum((candidate[2][core]-other[2][core])**2,axis=1)))>=config['head_distinct_rmsd_angstrom'] for other in selected):
            selected.append(candidate)
        if len(selected)>=config['head_library_size']:break
    if not selected:raise ValueError('Protein-derived head placement found no valid head orientations')
    return selected


def prepare_frame(objective,xyz,case,directory,head_index,config_path):
    directory.mkdir();mol=Chem.Mol(objective.mol);mol.RemoveAllConformers();conf=Chem.Conformer(mol.GetNumAtoms())
    for i,pos in enumerate(xyz):conf.SetAtomPosition(i,pos)
    mol.AddConformer(conf);sdf=directory/'independent_head.sdf';w=Chem.SDWriter(str(sdf));w.write(mol);w.close()
    prep=ROOT/case['prep'];protein=prep/'protein_H.pdb'
    if not protein.exists():protein=prep/'raw/protein_H.pdb'
    output=directory/'prepared.pdbqt'
    execute(['mk_prepare_ligand.py','-i',str(sdf),'--receptor',str(protein),'--rec_residue','A:CYS:277',
        '--tether_smarts','[#6]-[#6]-[#16]-[#6]-[#6](=[#8])','--tether_smarts_indices','1','2',
        '--config_file',str(config_path),'-o',str(output)],directory/'prepare.log')
    # Undo only the arbitrary two-anchor rigid transform, using this independent
    # frame as target. No deposited ligand coordinates enter this restoration.
    mapping=TorsionTree(output,Chem.RemoveHs(mol));moving=mapping.xyz[mapping.heavy]
    target=xyz[:mol.GetNumHeavyAtoms()];a=moving.mean(0);b=target.mean(0)
    u,_,v=np.linalg.svd((moving-a).T@(target-b))
    if np.linalg.det(u@v)<0:u[:,-1]*=-1
    rotation=u@v
    if np.sqrt(np.mean(np.sum(((moving-a)@rotation+b-target)**2,axis=1)))>.003:raise ValueError('Head frame mapping changed geometry')
    final=directory/'head_flex.pdbqt';write_pose(output,(mapping.xyz-a)@rotation+b,final)
    original=torsion_bonds(prep/'adduct_flex.pdbqt');actual=torsion_bonds(final)
    if len(original)-len(actual)!=4 or not actual<=original:
        raise ValueError('Prepared head does not freeze exactly the four intended torsions')
    if rotatable_amides(final):raise ValueError('Prepared head contains rotatable peptide amides')
    return final


def main():
    with (ROOT/'runs/anchored.toml').open('rb') as handle:config=tomllib.load(handle)
    out=ROOT/config['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');(out/'raw').mkdir(parents=True)
    pattern='[#6]-[#6]-[#16]-[#6]-[#6](=[#8])'
    ligand_config={'rigidify_bonds_smarts':['[#6](=[#8])-[#7]']+[pattern]*4,
        'rigidify_bonds_indices':[[1,3],[1,2],[2,3],[3,4],[4,5]]}
    config_path=out/'ligand_preparation.json';save_json(config_path,ligand_config)
    manifest={'status':'running','configuration':config,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'method':'Place DON head from protein sulfur and donor contacts, freeze head per library frame, GPU-sample remaining torsions, rank receptor maps plus steric repulsion',
        'scope':'Mechanism-conditioned method development, not a fresh untouched validation; no native ligand coordinate in head placement or searches',
        'cases':[]};save_json(out/'anchored.json',manifest)
    for case in cases():
        directory=out/case['entry'];(directory/'raw').mkdir(parents=True);(directory/'poses').mkdir()
        objective=MechanisticObjective(ROOT/case['prep'],ROOT/case['grid'],ROOT/'tools'/case['entry']/(case['entry']+'.pdb'))
        heads=head_library(objective,config);frames=[];head_rows=[]
        for i,(score,angles,xyz) in enumerate(heads):
            frame=prepare_frame(objective,xyz,case,directory/'raw'/f'head_{i+1}',i+1,config_path);frames.append(frame)
            oxygen=xyz[objective.oxygen]
            head_rows.append({'head':i+1,'head_map_score':score,'sulfur_displacement':float(np.linalg.norm(xyz[objective.sulfur]-objective.protein_sulfur)),
                'trp241_distance':float(np.linalg.norm(oxygen-objective.donors[0])),'cys277_distance':float(np.linalg.norm(oxygen-objective.donors[1]))})
        write_csv(directory/'head_library.csv',head_rows)
        reference=Chem.RemoveHs(Chem.SDMolSupplier(str(ROOT/case['prep']/'native_adduct_bound.sdf'),removeHs=False)[0])
        ref=reference.GetConformer().GetPositions();ctx={'ligand_indices':np.arange(case['count']),
            'permutations':np.array(reference.GetSubstructMatches(reference,uniquify=False,useChirality=True))}
        state={'entry':case['entry'],'head_count':len(frames),'protein_constraints':objective.constraint_record,'seed_results':[]};manifest['cases'].append(state)
        save_json(out/'anchored.json',manifest);all_rows=[]
        for seed in config['seeds']:
            poses=[];scores=[];rows=[]
            for frame_index,frame in enumerate(frames):
                prefix=directory/'raw'/f'seed_{seed}_head_{frame_index+1}'
                rng=seed+frame_index*100
                execute([str(ROOT/'tools/AutoDock-GPU/bin/autodock_gpu'),'--flexres',str(frame),
                    '--ffile',str(ROOT/case['grid']/'receptor_rigid.maps.fld'),'--nrun',str(config['runs_per_head']),
                    '--nev',str(config['max_evaluations']),'--ngen',str(config['max_generations']),'--psize',str(config['population_size']),
                    '--lsit',str(config['local_search_iterations']),'--heuristics','0','--autostop','0',
                    '--seed',f'{rng},{rng+1000},{rng+2000}','--resnam',str(prefix)],prefix.with_suffix('.log'))
                parsed=PDBQTMolecule.from_file(str(prefix.with_suffix('.dlg')),is_dlg=True)
                full=RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0];heavy=Chem.RemoveHs(full)
                match=heavy.GetSubstructMatch(reference,useChirality=True)
                if len(match)!=reference.GetNumAtoms():raise ValueError('Docked graph differs from native chemistry')
                # MMFF repulsion is evaluated on reconstructed explicit-H poses;
                # full mol atom order is canonical SMILES order, remapped to the
                # independent SDF graph used by the objective.
                full_match=full.GetSubstructMatch(objective.mol,useChirality=True)
                if len(full_match)!=objective.mol.GetNumAtoms():raise ValueError('Full-H mapping failed')
                for pose_index,conf in enumerate(heavy.GetConformers()):
                    xyz=conf.GetPositions()[list(match)];full_xyz=full.GetConformer(conf.GetId()).GetPositions()[list(full_match)]
                    atom_map=TorsionTree(frame,reference)
                    atom_positions=parsed._positions[pose_index]
                    atoms=read_atoms(frame)
                    # Use source atom typing for map terms; source reference is only a graph mapping.
                    from analyze_ranking import GridTerms
                    if frame_index==0 and pose_index==0:grid=GridTerms(ROOT/case['grid'])
                    for atom,pos in zip(atoms,atom_positions):atom['xyz']=pos
                    receptor=float(grid.terms(atoms[2:]).sum());repulsion=objective.repulsion_gradient(full_xyz)[0];score=receptor+repulsion
                    index=len(poses);poses.append(xyz);scores.append(score)
                    rows.append({'seed':seed,'head':frame_index+1,'pose_index':pose_index+1,'ranking_score':score,
                        'receptor_maps':receptor,'intramolecular_repulsion':repulsion,
                        'ligand_rmsd_angstrom':symmetry_rmsd(xyz,ref,ctx['permutations'],ctx['ligand_indices'])})
            ranked,reps=rank_distinct_poses(poses,scores,ctx,config['evaluation']['distinct_pose_rmsd_angstrom'])
            best=min(rows[i]['ligand_rmsd_angstrom'] for i in reps[:5]);top=rows[ranked[0]]['ligand_rmsd_angstrom']
            result={'seed':seed,'poses':len(rows),'top1_rmsd_angstrom':top,'best_top5_rmsd_angstrom':best,
                'best_sampled_rmsd_angstrom':min(r['ligand_rmsd_angstrom'] for r in rows),'top5_passed':best<=config['evaluation']['rmsd_threshold_angstrom']}
            writer=Chem.SDWriter(str(directory/'poses'/f'seed_{seed}_top5.sdf'))
            for rank,index in enumerate(reps[:5],1):
                mol=Chem.Mol(reference);mol.RemoveAllConformers();conf=Chem.Conformer(mol.GetNumAtoms())
                for atom,pos in enumerate(poses[index]):conf.SetAtomPosition(atom,pos)
                mol.AddConformer(conf);mol.SetProp('_Name',f"{case['entry']} seed {seed} rank {rank}")
                for key,value in rows[index].items():mol.SetProp(key,str(value))
                writer.write(mol)
            writer.close();all_rows.extend(rows);state['seed_results'].append(result)
            write_csv(directory/'pose_metrics.csv',all_rows);write_csv(directory/'seed_metrics.csv',state['seed_results'])
            save_json(out/'anchored.json',manifest);print(json.dumps(dict(entry=case['entry'],**result)),flush=True)
        state['successful_seeds']=sum(r['top5_passed'] for r in state['seed_results']);state['passed']=state['successful_seeds']>=config['evaluation']['minimum_successful_seeds']
        save_json(out/'anchored.json',manifest)
    manifest['status']='complete';save_json(out/'anchored.json',manifest);print('Results: '+str(out.relative_to(ROOT)),flush=True)


if __name__=='__main__':main()
