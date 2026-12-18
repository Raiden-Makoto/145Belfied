"""Reference-only reachability and local stability controls; never blind validation starts."""
import csv
import hashlib
import json
import sys
from datetime import datetime,timezone
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from rdkit import Chem
from meeko import PDBQTMolecule

from run_redocking import ROOT,save_json,write_csv,symmetry_rmsd,verify_benchmark_inputs
from analyze_ranking import read_atoms,write_pose,refine,zero_restart,heavy_coordinates,validate_geometry


class TorsionTree:
    """Rotate nested Meeko branches while keeping all fixed geometry unchanged."""
    def __init__(self,path,native):
        self.path=path;atoms=read_atoms(path);self.xyz=np.array([a['xyz'] for a in atoms])
        serial={a['serial']:i for i,a in enumerate(atoms)};self.branches=[];stack=[]
        for line in path.read_text().splitlines():
            if line.startswith('BRANCH '):
                first,second=map(int,line.split()[1:]);item=[serial[first],serial[second],[]]
                self.branches.append(item);stack.append(item)
            elif line.startswith('ENDBRANCH '):stack.pop()
            elif line.startswith(('ATOM  ','HETATM')):
                for branch in stack:branch[2].append(serial[int(line[6:11])])
        if stack:raise ValueError('Unclosed PDBQT branch')
        self.branches=[(a,b,np.array(group,dtype=int)) for a,b,group in self.branches]
        parsed=PDBQTMolecule.from_file(str(path));smiles=Chem.MolFromSmiles(parsed._pose_data['smiles'][0])
        match=smiles.GetSubstructMatch(native,useChirality=True)
        if len(match)!=native.GetNumAtoms():raise ValueError('PDBQT mapping does not cover native graph')
        flat=parsed._pose_data['smiles_index_map'][0];serial_by_canonical=dict(zip(flat[::2],flat[1::2]))
        self.heavy=np.array([serial[serial_by_canonical[i+1]] for i in match])

    def rotate(self,base,angles):
        xyz=base.copy()
        for (first,second,group),angle in zip(self.branches,angles):
            origin=xyz[first].copy();axis=xyz[second]-origin;axis/=np.linalg.norm(axis)
            values=xyz[group]-origin;c=np.cos(angle);s=np.sin(angle)
            xyz[group]=origin+values*c+np.cross(axis,values)*s+np.outer(values@axis,axis)*(1-c)
        return xyz


def context(native,count):
    amides=[]
    for carbon,oxygen,nitrogen in native.GetSubstructMatches(Chem.MolFromSmarts('[#6](=[#8])-[#7]')):
        left=next(a.GetIdx() for a in native.GetAtomWithIdx(carbon).GetNeighbors() if a.GetIdx() not in (oxygen,nitrogen))
        right=next((a.GetIdx() for a in native.GetAtomWithIdx(nitrogen).GetNeighbors() if a.GetIdx()!=carbon),None)
        if right is None:continue  # Terminal NH2 has no heavy-atom omega dihedral.
        amides.append([left,carbon,nitrogen,right])
    return {'native':native,'reference':native.GetConformer().GetPositions(),'ligand_indices':np.arange(count),
        'permutations':np.array(native.GetSubstructMatches(native,uniquify=False,useChirality=True)),
        'anchors':[count,count+1],'chiral_centers':[i for i,code in Chem.FindMolChiralCenters(native) if code=='S'],
        'peptide_ids':amides}


def cases():
    return [dict(entry='2Q3Z',benchmark=Path('tools/2Q3Z/redocking/diagnostics/benchmarks/2026-12-17_20-31-29.332281Z'),
        prep=Path('tools/2Q3Z/redocking/diagnostics/amide_rigidified'),count=46,grid=Path('tools/2Q3Z/redocking/grids')),
        dict(entry='3S3J',benchmark=Path('tools/3S3J/validation/2026-12-17_22-08-29.276006Z'),
        prep=Path('tools/3S3J/validation/2026-12-17_22-08-29.276006Z'),count=42,
        grid=Path('tools/3S3J/validation/2026-12-17_22-08-29.276006Z/raw'))]


def main():
    out=ROOT/'tools/docking/basin_controls'/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    (out/'raw').mkdir(parents=True)
    settings={'population_size':150,'local_search_iterations':300,'max_passes':6,
        'score_tolerance_kcal_mol':.01,'movement_tolerance_angstrom':.02,'seed':[101,1101,2101]}
    manifest={'status':'running','script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'hypothesis':'Can frozen-geometry inputs approach the reference, and does the original objective retain that pose?',
        'settings':{'fit':'least_squares reference-coordinate residual; 300 evaluations per start; 5 existing best-sampled starts per target',
            'refinement':settings},'cases':[],
        'scope':'Reference-informed diagnostic controls only; fitted poses must never become blind benchmark inputs',
        'interpretation':'A fit below 2 A proves reachability; a failed local fit does not prove impossibility. Stability is local, not a global optimality claim.'}
    save_json(out/'basin.json',manifest)
    all_rows=[]
    for case in cases():
        directory=out/case['entry'];(directory/'raw').mkdir(parents=True);(directory/'poses').mkdir()
        benchmark=ROOT/case['benchmark'];prep=ROOT/case['prep'];native=Chem.RemoveHs(Chem.SDMolSupplier(str(prep/'native_adduct_bound.sdf'),removeHs=False)[0])
        if case['entry']=='2Q3Z':verify_benchmark_inputs(json.loads((benchmark/'benchmark.json').read_text()))
        else:
            original=json.loads((benchmark/'validation.json').read_text())
            for name,h in original['input_sha256'].items():
                if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=h:raise ValueError('Source input changed: '+name)
        ctx=context(native,case['count']);tree=TorsionTree(prep/'adduct_flex.pdbqt',native)
        inputs=directory/'engine_inputs';inputs.mkdir();(inputs/'grids').symlink_to(ROOT/case['grid'],target_is_directory=True)
        # Relative links keep machine-specific user paths out of artifacts.
        import os
        (inputs/'grids').unlink();(inputs/'grids').symlink_to(os.path.relpath(ROOT/case['grid'],inputs),target_is_directory=True)
        restart=directory/'raw/zero.xml';zero_restart(benchmark/'raw/seed_11.xml',restart,len(tree.branches))
        metrics=list(csv.DictReader((benchmark/'pose_metrics.csv').open()));fits=[]
        for seed in (11,23,37,53,71):
            source=min([r for r in metrics if int(r['seed'])==seed],key=lambda r:float(r['ligand_rmsd_angstrom']))
            parsed=PDBQTMolecule.from_file(str(benchmark/'raw'/f'seed_{seed}.dlg'),is_dlg=True)
            base=parsed._positions[int(source['pose_index'])-1].astype(float)
            perm=min(ctx['permutations'],key=lambda p:np.sum((base[tree.heavy[p[ctx['ligand_indices']]]]-ctx['reference'][ctx['ligand_indices']])**2))
            def residual(angles):return (tree.rotate(base,angles)[tree.heavy[perm[ctx['ligand_indices']]]]-ctx['reference'][ctx['ligand_indices']]).ravel()
            fit=least_squares(residual,np.zeros(len(tree.branches)),max_nfev=300,ftol=1e-9,xtol=1e-9,gtol=1e-7)
            fitted=tree.rotate(base,fit.x);path=directory/'poses'/f'seed_{seed}_reference_fit.pdbqt';write_pose(tree.path,fitted,path)
            source_path=directory/'poses'/f'seed_{seed}_source.pdbqt';write_pose(tree.path,base,source_path)
            xyz=validate_geometry(path,source_path,ctx)
            distance=symmetry_rmsd(xyz,ctx['reference'],ctx['permutations'],ctx['ligand_indices'])
            row={'entry':case['entry'],'seed':seed,'source_pose_index':int(source['pose_index']),
                'source_rmsd_angstrom':float(source['ligand_rmsd_angstrom']),'best_fit_rmsd_angstrom':distance,
                'fit_converged':bool(fit.success),'function_evaluations':fit.nfev,'path':str(path.relative_to(ROOT))}
            fits.append(row);all_rows.append(row);print(json.dumps(row),flush=True)
        best=min(fits,key=lambda row:row['best_fit_rmsd_angstrom']);starting=ROOT/best['path']
        raw=directory/'raw/refinement';raw.mkdir()
        final,history,converged=refine(starting,inputs,restart,raw,settings,ctx)
        destination=directory/'poses/reference_fit_refined.pdbqt';destination.write_text(final.read_text())
        xyz=validate_geometry(destination,starting,ctx)
        result={'entry':case['entry'],'fits':fits,'best_fit_rmsd_angstrom':best['best_fit_rmsd_angstrom'],
            'refined_rmsd_angstrom':symmetry_rmsd(xyz,ctx['reference'],ctx['permutations'],ctx['ligand_indices']),
            'refinement_converged':converged,'history':history,
            'best_existing_total_score_kcal_mol':min(float(r.get('docking_score_kcal_mol',r.get('total_score_kcal_mol'))) for r in metrics)}
        manifest['cases'].append(result);save_json(out/'basin.json',manifest);write_csv(out/'reachability.csv',all_rows)
        print(json.dumps(result),flush=True)
    manifest['status']='complete';save_json(out/'basin.json',manifest);print('Results: '+str(out.relative_to(ROOT)),flush=True)


if __name__=='__main__':main()
