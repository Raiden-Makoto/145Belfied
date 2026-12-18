"""Experimental torsion search: receptor maps plus MMFF94s internal energy.

No reference coordinates enter the objective or initialization. Native structures
are read only by the separate recovery evaluation after each completed search.
"""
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

from probe_native_basin import TorsionTree,cases
from analyze_ranking import GridTerms,read_atoms,write_pose
from run_redocking import ROOT,save_json,write_csv,symmetry_rmsd,rank_distinct_poses


class HybridObjective:
    def __init__(self,prep,grid_dir):
        self.mol=Chem.SDMolSupplier(str(prep/'native_adduct_start.sdf'),removeHs=False)[0]
        self.heavy_mol=Chem.RemoveHs(self.mol)
        self.tree=TorsionTree(prep/'adduct_flex.pdbqt',self.heavy_mol)
        first=self.mol.GetConformer().GetPositions();target=self.tree.xyz[self.tree.heavy]
        a=first[:len(target)].mean(0);b=target.mean(0);u,_,v=np.linalg.svd((first[:len(target)]-a).T@(target-b))
        if np.linalg.det(u@v)<0:u[:,-1]*=-1
        rotation=u@v;self.base=(first-a)@rotation+b
        if np.max(np.linalg.norm(self.base[:len(target)]-target,axis=1))>.003:raise ValueError('Input SDF/PDBQT frozen geometry differs')
        self.pdb_to_full=np.full(len(self.tree.xyz),-1,dtype=int)
        for heavy,pdb in enumerate(self.tree.heavy):self.pdb_to_full[pdb]=heavy
        used=set(self.pdb_to_full[self.pdb_to_full>=0])
        hydrogens=[atom.GetIdx() for atom in self.mol.GetAtoms() if atom.GetAtomicNum()==1]
        for pdb in np.where(self.pdb_to_full<0)[0]:
            match=min([h for h in hydrogens if h not in used],key=lambda h:np.linalg.norm(self.base[h]-self.tree.xyz[pdb]))
            if np.linalg.norm(self.base[match]-self.tree.xyz[pdb])>.003:raise ValueError('Explicit H mapping differs between SDF/PDBQT')
            self.pdb_to_full[pdb]=match;used.add(match)
        self.base[self.pdb_to_full]=self.tree.xyz
        self.joints=[]
        for a,b,pdb_group in self.tree.branches:
            heavy_group={self.pdb_to_full[p] for p in pdb_group if self.mol.GetAtomWithIdx(int(self.pdb_to_full[p])).GetAtomicNum()!=1}
            group=set(heavy_group)
            for h in hydrogens:
                if self.mol.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx() in heavy_group:group.add(h)
            self.joints.append((int(self.pdb_to_full[a]),int(self.pdb_to_full[b]),np.array(sorted(group),dtype=int)))
        self.heavy_torsions=len(self.joints)
        # MMFF needs methyl-H orientation, although those rotations do not move heavy atoms.
        for atom in self.mol.GetAtoms():
            heavy=[n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum()!=1]
            hs=[n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum()==1]
            if atom.GetAtomicNum()==6 and len(heavy)==1 and len(hs)==3:
                self.joints.append((heavy[0],atom.GetIdx(),np.array(hs,dtype=int)))
        properties=AllChem.MMFFGetMoleculeProperties(self.mol,mmffVariant='MMFF94s')
        if properties is None:raise ValueError('MMFF94s parameters unavailable')
        self.force=AllChem.MMFFGetMoleculeForceField(self.mol,properties,nonBondedThresh=100.0)
        self.force.Initialize()
        atoms=read_atoms(prep/'adduct_flex.pdbqt');grid=GridTerms(grid_dir)
        self.spacing=grid.spacing;self.origin=grid.origin
        types=sorted({a['type'] for a in atoms});self.grids=np.stack([grid.maps[t] for t in types]+[grid.maps['e'],grid.maps['d']])
        self.types=np.array([types.index(a['type']) for a in atoms[2:]],dtype=int)
        self.charges=np.array([a['charge'] for a in atoms[2:]])
        self.map_indices=self.pdb_to_full[2:];self.upper=np.array(self.grids.shape[1:][::-1])-1-1e-6
        self.corner=np.array([[x,y,z] for x in (0,1) for y in (0,1) for z in (0,1)])

    def positions(self,angles):
        xyz=self.base.copy()
        for (a,b,group),angle in zip(self.joints,angles):
            origin=xyz[a].copy();axis=xyz[b]-origin;axis/=np.linalg.norm(axis)
            values=xyz[group]-origin;c=np.cos(angle);s=np.sin(angle)
            xyz[group]=origin+values*c+np.cross(axis,values)*s+np.outer(values@axis,axis)*(1-c)
        return xyz

    def map_energy_gradient(self,xyz):
        location=(xyz[self.map_indices]-self.origin)/self.spacing
        clipped=np.clip(location,1e-6,self.upper);outside=(location-clipped)*self.spacing
        low=np.floor(clipped).astype(int);fraction=clipped-low
        weights=np.where(self.corner[None,:,:],fraction[:,None,:],1-fraction[:,None,:])
        ix=low[:,None,:]+self.corner[None,:,:];q=self.charges[:,None]
        values=self.grids[self.types[:,None],ix[:,:,2],ix[:,:,1],ix[:,:,0]]
        values=values+q*self.grids[-2,ix[:,:,2],ix[:,:,1],ix[:,:,0]]+abs(q)*self.grids[-1,ix[:,:,2],ix[:,:,1],ix[:,:,0]]
        energy=float(np.sum(values*np.prod(weights,axis=2))+100*np.sum(outside**2))
        gradient=np.empty_like(location)
        for axis in range(3):
            other=[j for j in range(3) if j!=axis]
            derivative=(2*self.corner[:,axis]-1)[None,:]*weights[:,:,other[0]]*weights[:,:,other[1]]
            gradient[:,axis]=np.sum(values*derivative,axis=1)/self.spacing
            gradient[location[:,axis]!=clipped[:,axis],axis]=0
        gradient+=200*outside
        full=np.zeros_like(xyz);full[self.map_indices]=gradient
        return energy,full

    def value_gradient(self,angles):
        xyz=self.positions(angles);flat=tuple(xyz.ravel())
        internal=self.force.CalcEnergy(flat);gradient=np.array(self.force.CalcGrad(flat)).reshape((-1,3))
        receptor,map_grad=self.map_energy_gradient(xyz);gradient+=map_grad
        torsional=[]
        for a,b,group in self.joints:
            axis=xyz[b]-xyz[a];axis/=np.linalg.norm(axis)
            torsional.append(np.sum(gradient[group]*np.cross(axis,xyz[group]-xyz[a])))
        return internal+receptor,np.array(torsional)

    def components(self,angles):
        xyz=self.positions(angles)
        return {'mmff94s_internal':float(self.force.CalcEnergy(tuple(xyz.ravel()))),
                'receptor_maps':self.map_energy_gradient(xyz)[0]}


def main():
    with (ROOT/'runs/hybrid.toml').open('rb') as handle:config=tomllib.load(handle)
    out=ROOT/config['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out.mkdir(parents=True)
    manifest={'status':'running','configuration':config,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'objective':'AD4 receptor-map terms plus MMFF94s complete intramolecular potential, both coefficient 1; default MMFF dielectric; no RMSD term',
        'scope':'Method development on two previously examined complexes; no claim of fresh independent validation',
        'initialization':'Uniform random heavy torsions and methyl-H rotations of the independently embedded starting conformer; no reference-fitted poses',
        'cases':[]};save_json(out/'hybrid.json',manifest)
    for case in cases():
        directory=out/case['entry'];directory.mkdir();objective=HybridObjective(ROOT/case['prep'],ROOT/case['grid'])
        # Reference is used only for reporting after each search, never in the objective.
        reference_mol=Chem.RemoveHs(Chem.SDMolSupplier(str(ROOT/case['prep']/'native_adduct_bound.sdf'),removeHs=False)[0])
        ref=reference_mol.GetConformer().GetPositions();ligand=np.arange(case['count'])
        ctx={'permutations':np.array(reference_mol.GetSubstructMatches(reference_mol,uniquify=False,useChirality=True)), 'ligand_indices':ligand}
        source_files=[ROOT/case['prep']/'native_adduct_start.sdf',ROOT/case['prep']/'adduct_flex.pdbqt',*sorted((ROOT/case['grid']).glob('*.map'))]
        case_state={'entry':case['entry'],'heavy_torsions':objective.heavy_torsions,'methyl_h_torsions':len(objective.joints)-objective.heavy_torsions,
            'input_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_files},'seed_results':[]}
        manifest['cases'].append(case_state);save_json(out/'hybrid.json',manifest)
        all_rows=[]
        for seed in config['seeds']:
            rng=np.random.default_rng(seed);angles_list=[];energies=[];pose_rows=[];positions=[]
            for run in range(config['search']['random_starts']+config['search']['hops']):
                if run<config['search']['random_starts']:
                    angles=rng.uniform(-np.pi,np.pi,len(objective.joints))
                else:
                    candidates=np.argsort(energies)[:min(10,len(energies))]
                    angles=angles_list[int(rng.choice(candidates))].copy()
                    selected=rng.choice(objective.heavy_torsions,size=min(3,objective.heavy_torsions),replace=False)
                    angles[selected]+=rng.normal(0,1.2,len(selected))
                result=minimize(objective.value_gradient,angles,jac=True,method='L-BFGS-B',
                    options={'maxiter':config['search']['max_iterations'],'maxfun':config['search']['max_evaluations'],
                             'ftol':1e-9,'gtol':1e-3,'maxls':30})
                if not np.isfinite(result.fun):raise ValueError('Nonfinite hybrid objective')
                coords=objective.positions(result.x);heavy=coords[:reference_mol.GetNumAtoms()]
                angles_list.append(result.x);energies.append(float(result.fun));positions.append(heavy)
                components=objective.components(result.x)
                pose_rows.append({'seed':seed,'run':run+1,'hybrid_score':float(result.fun),**components,
                    'ligand_rmsd_angstrom':symmetry_rmsd(heavy,ref,ctx['permutations'],ligand),
                    'optimizer_converged':bool(result.success),'evaluations':result.nfev})
                if (run+1)%10==0:print(f"{case['entry']} seed {seed}: {run+1} minima completed",flush=True)
            ranked,reps=rank_distinct_poses(positions,energies,ctx,config['evaluation']['distinct_pose_rmsd_angstrom'])
            top=pose_rows[ranked[0]]['ligand_rmsd_angstrom'];best=min(pose_rows[i]['ligand_rmsd_angstrom'] for i in reps[:5])
            row={'seed':seed,'top1_rmsd_angstrom':top,'best_top5_rmsd_angstrom':best,
                'top5_passed':best<=config['evaluation']['rmsd_threshold_angstrom'],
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
            save_json(out/'hybrid.json',manifest);print(json.dumps(dict(entry=case['entry'],**row)),flush=True)
        case_state['successful_seeds']=sum(r['top5_passed'] for r in case_state['seed_results'])
        case_state['passed']=case_state['successful_seeds']>=config['evaluation']['minimum_successful_seeds']
        save_json(out/'hybrid.json',manifest)
    manifest['status']='complete';save_json(out/'hybrid.json',manifest);print('Results: '+str(out.relative_to(ROOT)),flush=True)


if __name__=='__main__':main()
