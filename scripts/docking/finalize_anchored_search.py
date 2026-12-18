"""Resume missing frame jobs and analyze staged trials, retaining invalid grid poses."""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule,RDKitMolCreate

from mechanistic_search import MechanisticObjective
from probe_native_basin import cases
from analyze_ranking import read_atoms,GridTerms,execute
from peptide_geometry import rotatable_amides,torsion_bonds
from run_redocking import ROOT,save_json,write_csv,rank_distinct_poses,symmetry_rmsd


def main():
    out=(ROOT/sys.argv[1]).resolve();manifest=json.loads((out/'anchored.json').read_text());config=manifest['configuration']
    if manifest['status']=='invalid_preparation':raise ValueError('Do not resume an invalid-preparation trial')
    for case in cases():
        directory=out/case['entry'];frames=sorted((directory/'raw').glob('head_*/head_flex.pdbqt'),key=lambda p:int(p.parent.name.split('_')[-1]))
        objective=MechanisticObjective(ROOT/case['prep'],ROOT/case['grid'],ROOT/'tools'/case['entry']/(case['entry']+'.pdb'))
        original=torsion_bonds(ROOT/case['prep']/'adduct_flex.pdbqt')
        for frame in frames:
            actual=torsion_bonds(frame)
            if len(original)-len(actual)!=4 or not actual<=original or rotatable_amides(frame):raise ValueError('Invalid frozen-head chemistry')
        state=next(c for c in manifest['cases'] if c['entry']==case['entry'])
        state['seed_results']=[];state['out_of_grid_poses']=0
        reference=Chem.RemoveHs(Chem.SDMolSupplier(str(ROOT/case['prep']/'native_adduct_bound.sdf'),removeHs=False)[0]);ref=reference.GetConformer().GetPositions()
        ctx={'ligand_indices':np.arange(case['count']),'permutations':np.array(reference.GetSubstructMatches(reference,uniquify=False,useChirality=True))}
        grid=GridTerms(ROOT/case['grid']);all_rows=[]
        for seed in config['seeds']:
            positions=[];scores=[];rows=[];valid=[]
            for head_index,frame in enumerate(frames,1):
                prefix=directory/'raw'/f'seed_{seed}_head_{head_index}'
                if not prefix.with_suffix('.dlg').exists():
                    rng=seed+(head_index-1)*100
                    execute([str(ROOT/'tools/AutoDock-GPU/bin/autodock_gpu'),'--flexres',str(frame),'--ffile',str(ROOT/case['grid']/'receptor_rigid.maps.fld'),
                        '--nrun',str(config['runs_per_head']),'--nev',str(config['max_evaluations']),'--ngen',str(config['max_generations']),
                        '--psize',str(config['population_size']),'--lsit',str(config['local_search_iterations']),'--heuristics','0','--autostop','0',
                        '--seed',f'{rng},{rng+1000},{rng+2000}','--resnam',str(prefix)],prefix.with_suffix('.log'))
                parsed=PDBQTMolecule.from_file(str(prefix.with_suffix('.dlg')),is_dlg=True)
                if parsed._pose_data['n_poses']!=config['runs_per_head']:raise ValueError('Incomplete GPU frame job')
                full=RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0];heavy=Chem.RemoveHs(full)
                match=heavy.GetSubstructMatch(reference,useChirality=True);full_match=full.GetSubstructMatch(objective.mol,useChirality=True)
                if len(match)!=reference.GetNumAtoms() or len(full_match)!=objective.mol.GetNumAtoms():raise ValueError('Chemical graph mapping failed')
                for i,conf in enumerate(heavy.GetConformers()):
                    xyz=conf.GetPositions()[list(match)];full_xyz=full.GetConformer(conf.GetId()).GetPositions()[list(full_match)]
                    if not np.isfinite(xyz).all():raise ValueError('Nonfinite output pose')
                    atoms=read_atoms(frame)
                    for atom,pos in zip(atoms,parsed._positions[i]):atom['xyz']=pos
                    try:
                        receptor=float(grid.terms(atoms[2:]).sum());repulsion=objective.repulsion_gradient(full_xyz)[0];score=receptor+repulsion;valid.append(len(rows));inside=True
                    except ValueError:
                        receptor=None;repulsion=None;score=float('inf');inside=False;state['out_of_grid_poses']+=1
                    positions.append(xyz);scores.append(score)
                    rows.append({'seed':seed,'head':head_index,'pose_index':i+1,'ranking_score':score if inside else '',
                        'receptor_maps':receptor,'intramolecular_repulsion':repulsion,'inside_grid':inside,
                        'ligand_rmsd_angstrom':symmetry_rmsd(xyz,ref,ctx['permutations'],ctx['ligand_indices'])})
            if valid:
                r,distinct=rank_distinct_poses([positions[i] for i in valid],[scores[i] for i in valid],ctx,config['evaluation']['distinct_pose_rmsd_angstrom'])
                ranked=[valid[i] for i in r];reps=[valid[i] for i in distinct]
                top=rows[ranked[0]]['ligand_rmsd_angstrom'];best=min(rows[i]['ligand_rmsd_angstrom'] for i in reps[:5])
            else:reps=[];top=None;best=None
            result={'seed':seed,'poses':len(rows),'inside_grid':len(valid),'top1_rmsd_angstrom':top,'best_top5_rmsd_angstrom':best,
                'best_sampled_rmsd_angstrom':min(r['ligand_rmsd_angstrom'] for r in rows),'top5_passed':best is not None and best<=config['evaluation']['rmsd_threshold_angstrom']}
            writer=Chem.SDWriter(str(directory/'poses'/f'seed_{seed}_top5.sdf'))
            for rank,index in enumerate(reps[:5],1):
                mol=Chem.Mol(reference);mol.RemoveAllConformers();conf=Chem.Conformer(mol.GetNumAtoms())
                for atom,pos in enumerate(positions[index]):conf.SetAtomPosition(atom,pos)
                mol.AddConformer(conf);mol.SetProp('_Name',f"{case['entry']} seed {seed} rank {rank}")
                for key,value in rows[index].items():mol.SetProp(key,str(value))
                writer.write(mol)
            writer.close();all_rows.extend(rows);state['seed_results'].append(result)
            print(json.dumps(dict(entry=case['entry'],**result)),flush=True)
        state['successful_seeds']=sum(r['top5_passed'] for r in state['seed_results']);state['passed']=state['successful_seeds']>=config['evaluation']['minimum_successful_seeds']
        state['input_sha256']={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
            [ROOT/case['prep']/'native_adduct_start.sdf',ROOT/case['prep']/'adduct_flex.pdbqt',ROOT/'tools'/case['entry']/(case['entry']+'.pdb'),*frames,*sorted((ROOT/case['grid']).glob('*.map'))]}
        write_csv(directory/'pose_metrics.csv',all_rows);write_csv(directory/'seed_metrics.csv',state['seed_results'])
        save_json(out/'anchored.json',manifest)
    manifest['status']='complete';manifest['analysis_script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    save_json(out/'anchored.json',manifest)


if __name__=='__main__':main()
