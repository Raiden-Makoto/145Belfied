"""DON-specific mechanism-guided sampling; no ligand reference coordinates used."""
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
from rdkit.Chem import AllChem

from hybrid_search import HybridObjective
from probe_native_basin import cases
from analyze_ranking import read_atoms
from run_redocking import ROOT,save_json,write_csv,symmetry_rmsd,rank_distinct_poses


class MechanisticObjective(HybridObjective):
    def __init__(self,prep,grid,protein_file):
        super().__init__(prep,grid)
        self.properties=AllChem.MMFFGetMoleculeProperties(self.mol,mmffVariant='MMFF94s')
        pairs=[];radius=[];epsilon=[];distance=Chem.GetDistanceMatrix(self.mol)
        for i in range(self.mol.GetNumAtoms()):
            for j in range(i+1,self.mol.GetNumAtoms()):
                if distance[i,j]<3:continue
                parameters=self.properties.GetMMFFVdWParams(i,j)
                pairs.append((i,j));radius.append(parameters[2]);epsilon.append(parameters[3])
        self.pairs=np.array(pairs);self.radius=np.array(radius);self.epsilon=np.array(epsilon)
        matches=self.mol.GetSubstructMatches(Chem.MolFromSmarts('[#16]-[#6]-[#6](=[#8])'))
        if len(matches)!=1:raise ValueError('This protocol requires one DON-derived thioether-ketone motif')
        self.sulfur=matches[0][0];self.oxygen=matches[0][3]
        atoms=read_atoms(grid/'receptor_rigid.pdbqt')
        self.donors=np.array([next(a['xyz'] for a in atoms if a['residue'].replace(' ','')==res and a['name']==name)
                             for res,name in [('A241','NE1'),('A277','N')]])
        protein_lines=protein_file.read_text().splitlines()
        source=next(l for l in protein_lines if l.startswith('ATOM  ') and l[21]=='A' and int(l[22:26])==277 and l[12:16].strip()=='SG' and l[16] in (' ','A'))
        self.protein_sulfur=np.array([float(source[i:i+8]) for i in (30,38,46)])
        self.constraint_record={'source':'https://journals.plos.org/plosbiology/article?id=10.1371/journal.pbio.0050327',
            'donor_atoms':['TRP A241 NE1','CYS A277 N'],'donor_positions':self.donors.tolist(),
            'protein_sulfur_position':self.protein_sulfur.tolist(),
            'oxygen_distance_sampling_flat_bottom_angstrom':[2.5,3.2],
            'oxygen_distance_valid_range_angstrom':[2.4,3.5],
            'sulfur_sampling_flat_bottom_angstrom':.15,'sulfur_valid_distance_angstrom':.30,
            'sampling_force_constant_kcal_mol_A2':20,
            'scope':'DON-derived thioether ketone only; source protein coordinates and prior mechanism, not native ligand coordinates'}

    def repulsion_gradient(self,xyz):
        a,b=self.pairs.T;delta=xyz[a]-xyz[b];r=np.maximum(np.linalg.norm(delta,axis=1),1e-8);R=self.radius
        A=(1.07*R/(r+.07*R))**7;den=r**7+.12*R**7;B=1.12*R**7/den-2
        values=self.epsilon*A*B;active=values>0
        energy=float(values[active].sum());gradient=np.zeros_like(xyz)
        derivative=self.epsilon*A*(-7*B/(r+.07*R)-7*1.12*R**7*r**6/den**2)
        forces=(derivative[active]/r[active])[:,None]*delta[active]
        np.add.at(gradient,a[active],forces);np.add.at(gradient,b[active],-forces)
        return energy,gradient

    def constraint_gradient(self,xyz):
        gradient=np.zeros_like(xyz);energy=0.
        for donor in self.donors:
            delta=xyz[self.oxygen]-donor;distance=np.linalg.norm(delta)
            error=distance-np.clip(distance,2.5,3.2)
            energy+=20*error**2;gradient[self.oxygen]+=40*error*delta/max(distance,1e-8)
        delta=xyz[self.sulfur]-self.protein_sulfur;distance=np.linalg.norm(delta);error=max(distance-.15,0)
        energy+=20*error**2;gradient[self.sulfur]+=40*error*delta/max(distance,1e-8)
        return float(energy),gradient

    def value_gradient(self,angles):
        xyz=self.positions(angles);repulsion,gradient=self.repulsion_gradient(xyz)
        receptor,map_gradient=self.map_energy_gradient(xyz);restraint,restraint_gradient=self.constraint_gradient(xyz)
        gradient+=map_gradient+restraint_gradient;torsional=[]
        for a,b,group in self.joints:
            axis=xyz[b]-xyz[a];axis/=np.linalg.norm(axis)
            torsional.append(np.sum(gradient[group]*np.cross(axis,xyz[group]-xyz[a])))
        return receptor+repulsion+restraint,np.array(torsional)

    def components(self,angles):
        xyz=self.positions(angles)
        return {'intramolecular_repulsion':self.repulsion_gradient(xyz)[0],
            'receptor_maps':self.map_energy_gradient(xyz)[0],'sampling_restraint':self.constraint_gradient(xyz)[0]}

    def valid(self,angles):
        xyz=self.positions(angles);distances=np.linalg.norm(self.donors-xyz[self.oxygen],axis=1)
        return bool(np.all((distances>=2.4)&(distances<=3.5)) and np.linalg.norm(xyz[self.sulfur]-self.protein_sulfur)<=.30)


def main():
    with (ROOT/'runs/mechanistic.toml').open('rb') as handle:config=tomllib.load(handle)
    out=ROOT/config['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out.mkdir(parents=True)
    manifest={'status':'running','configuration':config,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'objective':'AD4 receptor maps + positive MMFF buffered-14-7 vdW repulsion + protein-derived DON contact sampling restraints; final ranking excludes restraint energy; no RMSD term',
        'scope':'Method development on two previously examined complexes; no claim of fresh independent validation',
        'initialization':'Uniform random heavy torsions and methyl-H rotations of the independently embedded starting conformer; no reference-fitted poses',
        'cases':[]};save_json(out/'mechanistic.json',manifest)
    for case in cases():
        directory=out/case['entry'];directory.mkdir();objective=MechanisticObjective(ROOT/case['prep'],ROOT/case['grid'],ROOT/'tools'/case['entry']/(case['entry']+'.pdb'))
        # Reference is used only for reporting after each search, never in the objective.
        reference_mol=Chem.RemoveHs(Chem.SDMolSupplier(str(ROOT/case['prep']/'native_adduct_bound.sdf'),removeHs=False)[0])
        ref=reference_mol.GetConformer().GetPositions();ligand=np.arange(case['count'])
        ctx={'permutations':np.array(reference_mol.GetSubstructMatches(reference_mol,uniquify=False,useChirality=True)), 'ligand_indices':ligand}
        source_files=[ROOT/case['prep']/'native_adduct_start.sdf',ROOT/case['prep']/'adduct_flex.pdbqt',*sorted((ROOT/case['grid']).glob('*.map'))]
        case_state={'entry':case['entry'],'heavy_torsions':objective.heavy_torsions,'methyl_h_torsions':len(objective.joints)-objective.heavy_torsions,
            'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files},'seed_results':[]}
        case_state['protein_derived_constraints']=objective.constraint_record
        manifest['cases'].append(case_state);save_json(out/'mechanistic.json',manifest)
        all_rows=[]
        for seed in config['seeds']:
            rng=np.random.default_rng(seed);angles_list=[];energies=[];pose_rows=[];positions=[]
            for run in range(config['search']['random_starts']+config['search']['hops']):
                if run<config['search']['random_starts']:
                    angles=rng.uniform(-np.pi,np.pi,len(objective.joints))
                else:
                    candidates=np.array(sorted(range(len(pose_rows)),key=lambda i:(not pose_rows[i]['model_constraints_met'],pose_rows[i]['search_objective']))[:10])
                    angles=angles_list[int(rng.choice(candidates))].copy()
                    selected=rng.choice(objective.heavy_torsions,size=min(3,objective.heavy_torsions),replace=False)
                    angles[selected]+=rng.normal(0,1.2,len(selected))
                result=minimize(objective.value_gradient,angles,jac=True,method='L-BFGS-B',
                    options={'maxiter':config['search']['max_iterations'],'maxfun':config['search']['max_evaluations'],
                             'ftol':1e-9,'gtol':1e-3,'maxls':30})
                if not np.isfinite(result.fun):raise ValueError('Nonfinite hybrid objective')
                coords=objective.positions(result.x);heavy=coords[:reference_mol.GetNumAtoms()]
                angles_list.append(result.x);energies.append(float(sum(objective.components(result.x)[key] for key in ['intramolecular_repulsion','receptor_maps'])));positions.append(heavy)
                components=objective.components(result.x)
                pose_rows.append({'seed':seed,'run':run+1,'search_objective':float(result.fun),'ranking_score':energies[-1],**components,
                    'model_constraints_met':objective.valid(result.x),
                    'ligand_rmsd_angstrom':symmetry_rmsd(heavy,ref,ctx['permutations'],ligand),
                    'optimizer_converged':bool(result.success),'evaluations':result.nfev})
                if (run+1)%10==0:print(f"{case['entry']} seed {seed}: {run+1} minima completed",flush=True)
            valid=[i for i,r in enumerate(pose_rows) if r['model_constraints_met']]
            if not valid:
                ranked=[];reps=[]
            else:
                ranked_local,reps_local=rank_distinct_poses([positions[i] for i in valid],[energies[i] for i in valid],ctx,config['evaluation']['distinct_pose_rmsd_angstrom'])
                ranked=[valid[i] for i in ranked_local];reps=[valid[i] for i in reps_local]
            top=pose_rows[ranked[0]]['ligand_rmsd_angstrom'] if ranked else None
            best=min((pose_rows[i]['ligand_rmsd_angstrom'] for i in reps[:5]),default=None)
            row={'seed':seed,'top1_rmsd_angstrom':top,'best_top5_rmsd_angstrom':best,
                'top5_passed':best is not None and best<=config['evaluation']['rmsd_threshold_angstrom'],
                'valid_minima':len(valid),
                'best_sampled_rmsd_angstrom':min(r['ligand_rmsd_angstrom'] for r in pose_rows),
                'converged_minima':sum(r['optimizer_converged'] for r in pose_rows),'minima':len(pose_rows)}
            np.savez_compressed(directory/f'seed_{seed}_poses.npz',heavy_positions=np.array(positions),scores=np.array(energies),torsions=np.array(angles_list))
            writer=Chem.SDWriter(str(directory/f'seed_{seed}_top5.sdf'))
            for rank,index in enumerate(reps[:5],1):
                mol=Chem.Mol(reference_mol);mol.RemoveAllConformers();conf=Chem.Conformer(mol.GetNumAtoms())
                for atom,pos in enumerate(positions[index]):conf.SetAtomPosition(atom,pos)
                mol.AddConformer(conf);mol.SetProp('_Name',f"{case['entry']} seed {seed} distinct rank {rank}")
                for key,value in pose_rows[index].items():mol.SetProp(key,str(value))
                writer.write(mol)
            writer.close();all_rows.extend(pose_rows);case_state['seed_results'].append(row)
            write_csv(directory/'pose_metrics.csv',all_rows);write_csv(directory/'seed_metrics.csv',case_state['seed_results'])
            save_json(out/'mechanistic.json',manifest);print(json.dumps(dict(entry=case['entry'],**row)),flush=True)
        case_state['successful_seeds']=sum(r['top5_passed'] for r in case_state['seed_results'])
        case_state['passed']=case_state['successful_seeds']>=config['evaluation']['minimum_successful_seeds']
        save_json(out/'mechanistic.json',manifest)
    manifest['status']='complete';save_json(out/'mechanistic.json',manifest);print('Results: '+str(out.relative_to(ROOT)),flush=True)


if __name__=='__main__':main()
