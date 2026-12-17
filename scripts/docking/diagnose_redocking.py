"""Audit peptide geometry and run an isolated explicit-amide-rigidity control."""
import argparse
import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, analysis_context, save_json, write_csv, verify_benchmark_inputs, redact_paths
from peptide_geometry import rotatable_amides

PREP = ROOT / 'tools/2Q3Z/redocking'
OUT = PREP / 'diagnostics'


def peptide_dihedrals(mapping):
    ids = {(int(r['resno']), r['atom_name']):int(r['rdkit_index'])
           for r in mapping if r['chain'] == 'X'}
    return [[ids[(r, 'CH3' if r == 1 else 'CA')], ids[(r, 'C')],
             ids[(r+1, 'N')], ids[(r+1, 'CA')]] for r in range(1,6)]


def audit(directory):
    state = json.loads((directory/'benchmark.json').read_text())
    verify_benchmark_inputs(state)
    prep = ROOT/state['configuration']['preparation_dir']
    context = analysis_context(prep, state['configuration']['evaluation'])
    mapping = list(csv.DictReader((prep/'native_atom_mapping.csv').open()))
    dihedrals = peptide_dihedrals(mapping)
    all_rows = []; residues = []; summaries = []
    metrics = list(csv.DictReader((directory/'pose_metrics.csv').open()))
    for seed in state['configuration']['seeds']:
        parsed = PDBQTMolecule.from_file(str(directory/'raw'/f'seed_{seed}.dlg'), is_dlg=True)
        mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)[0])
        match = mol.GetSubstructMatch(context['native'], useChirality=True)
        seed_metrics = [r for r in metrics if int(r['seed']) == seed]
        top = min(seed_metrics, key=lambda r: (float(r['docking_score_kcal_mol']),int(r['pose_index'])))
        best = min(seed_metrics, key=lambda r: float(r['ligand_rmsd_angstrom']))
        near = [r for r in seed_metrics if float(r['ligand_rmsd_angstrom']) <= 2]
        nonplanar = 0
        for row in seed_metrics:
            conf = mol.GetConformer(int(row['pose_index'])-1)
            angles = [GetDihedralDeg(conf, *[match[i] for i in ids]) for ids in dihedrals]
            # Audit tolerance, not a revised pose-recovery acceptance threshold.
            deviations = [180-abs(x) for x in angles]
            twisted = any(d > 30 for d in deviations)
            nonplanar += twisted
            all_rows.append({'seed':seed, 'pose_index':row['pose_index'],
                'ligand_rmsd_angstrom':row['ligand_rmsd_angstrom'],
                'docking_score_kcal_mol':row['docking_score_kcal_mol'],
                **{f'omega_{i+1}_{i+2}_degrees':a for i,a in enumerate(angles)},
                'any_trans_deviation_over_30deg':twisted})
        for label, row in [('top_ranked',top),('best_sampled',best)]:
            coords = mol.GetConformer(int(row['pose_index'])-1).GetPositions()[list(match)]
            # Use one whole-ligand symmetry mapping consistently for every residue.
            permutation = min(context['permutations'], key=lambda perm:
                np.sum((coords[perm[context['ligand_indices']]]-context['reference'][context['ligand_indices']])**2))
            delta = coords[permutation]-context['reference']
            for resno in range(1,8):
                ids = [int(r['rdkit_index']) for r in mapping if r['chain']=='X' and int(r['resno'])==resno]
                residues.append({'seed':seed,'selection':label,'residue':resno,
                    'resname':next(r['resname'] for r in mapping if r['chain']=='X' and int(r['resno'])==resno),
                    'heavy_atoms':len(ids),'rmsd_angstrom':float(np.sqrt(np.mean(np.sum(delta[ids]**2,axis=1))))})
        summaries.append({'seed':seed,'near_native_poses':len(near),'poses':len(seed_metrics),
            'nonplanar_or_cis_peptide_poses':nonplanar,
            'top_score':float(top['docking_score_kcal_mol']),
            'best_sampled_score':float(best['docking_score_kcal_mol']),
            'best_sampled_rmsd':float(best['ligand_rmsd_angstrom']),
            'best_sampled_distinct_rank':best['distinct_rank']})
    return all_rows,residues,summaries


def execute(command, logfile):
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=1200)
    from run_redocking import redact_paths
    logfile.write_text(redact_paths(result.stdout+result.stderr))
    if result.returncode: raise RuntimeError('Control failed; inspect local '+str(logfile.relative_to(ROOT)))
    return result.stdout


def correct_native_frame(path, destination):
    """Undo Meeko's arbitrary rotation about the two-point anchor for scoring only."""
    native = Chem.RemoveHs(Chem.SDMolSupplier(str(PREP/'native_adduct_bound.sdf'),removeHs=False)[0])
    parsed = PDBQTMolecule.from_file(str(path))
    mol = Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0])
    match = mol.GetSubstructMatch(native,useChirality=True)
    first = mol.GetConformer().GetPositions()[list(match)]
    second = native.GetConformer().GetPositions()
    a=first.mean(0); b=second.mean(0)
    u,_,v=np.linalg.svd((first-a).T@(second-b))
    if np.linalg.det(u@v)<0: u[:,-1]*=-1
    rotation=u@v
    residual=float(np.sqrt(np.mean(np.sum(((first-a)@rotation+b-second)**2,axis=1))))
    if residual > .002: raise ValueError('Native control is not a rigid transform of the crystal coordinates')
    lines=[]
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            xyz=np.array([float(line[i:i+8]) for i in (30,38,46)])
            xyz=(xyz-a)@rotation+b
            line=line[:30]+''.join(f'{x:8.3f}' for x in xyz)+line[54:]
        lines.append(line)
    destination.write_text('\n'.join(lines)+'\n')
    return residual


def prepare_control():
    variant=OUT/'amide_rigidified'; variant.mkdir(exist_ok=True)
    if (variant/'preparation.json').exists():
        if rotatable_amides(variant/'adduct_flex.pdbqt'):
            raise ValueError('Existing amide control contains a rotatable amide')
        return variant
    for name in ['native_adduct_bound.sdf','native_adduct_start.sdf','native_atom_mapping.csv',
                 'receptor_rigid.pdbqt','protein_H.pdb','grids']:
        target=variant/name
        if not target.exists(): target.symlink_to('../../'+name, target_is_directory=name=='grids')
    execute(['mk_prepare_ligand.py','-i',str(PREP/'native_adduct_start.sdf'),
        '--receptor',str(PREP/'protein_H.pdb'),'--rec_residue','A:CYS:277',
        '--tether_smarts','[#6]-[#6]-[#16]-[#6]-[#6](=[#8])',
        '--tether_smarts_indices','1','2','--rigidify_bonds_smarts','[#6](=[#8])-[#7]',
        '--rigidify_bonds_indices','1','3','-o',str(variant/'adduct_flex.pdbqt')],OUT/'raw/amide_preparation.log')
    state=json.loads((PREP/'preparation.json').read_text())
    for key in ['latest_benchmark','native_pose_recovery_passed']: state.pop(key,None)
    state.update({'redocking_performed':False,'preparation_variant':'All C(=O)-N bonds explicitly rigidified; all other baseline inputs unchanged',
        'parent_preparation_sha256':hashlib.sha256((PREP/'preparation.json').read_bytes()).hexdigest()})
    if rotatable_amides(variant/'adduct_flex.pdbqt'):
        raise ValueError('The explicit-amide control still has a rotatable amide')
    state['validation']['flexible_torsions']=sum(l.startswith('BRANCH ') for l in (variant/'adduct_flex.pdbqt').read_text().splitlines())
    save_json(variant/'preparation.json',state)
    return variant


def native_score():
    import re
    raw=OUT/'raw'
    execute(['mk_prepare_ligand.py','-i',str(PREP/'native_adduct_bound.sdf'),
        '--receptor',str(PREP/'protein_H.pdb'),'--rec_residue','A:CYS:277',
        '--tether_smarts','[#6]-[#6]-[#16]-[#6]-[#6](=[#8])',
        '--tether_smarts_indices','1','2','-o',str(raw/'native_flex.pdbqt')],raw/'native_preparation.log')
    residual=correct_native_frame(raw/'native_flex.pdbqt',raw/'native_fixed_frame.pdbqt')
    command=[str(ROOT/'tools/AutoDock-GPU/bin/autodock_gpu'),'--flexres',str(raw/'native_fixed_frame.pdbqt'),
        '--ffile',str(PREP/'grids/receptor_rigid.maps.fld'),'--rlige','1','--nrun','1','--nev','1',
        '--ngen','1','--psize','150','--lsit','1','--heuristics','0','--autostop','0',
        '--seed','97,1097,2097','--resnam',str(raw/'native_fixed_score')]
    log=execute(command,raw/'native_fixed_score.log')
    for path in raw.iterdir():
        if path.suffix in ('.xml','.dlg','.log'):
            path.write_text(redact_paths(path.read_text()))
    value=float(re.search(r'Estimated Free Energy of Binding\s*=\s*([+\-\d.eE]+)',log).group(1))
    return {'score_kcal_mol':value,'frame_reconstruction_rmsd_angstrom':residual,
        'scope':'Engine input-pose score via --rlige; tiny accompanying search discarded; added H positions unoptimized',
        'warning':'Raw crystal pose score is not a relaxed-native energy or measured affinity'}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--benchmark',type=Path,default=Path('tools/2Q3Z/redocking/benchmarks/2026-12-17_20-16-06.662439Z'))
    parser.add_argument('--run-amide-control',action='store_true')
    args=parser.parse_args()
    OUT.mkdir(exist_ok=True); (OUT/'raw').mkdir(exist_ok=True)
    directory=ROOT/args.benchmark
    rows,residues,summaries=audit(directory)
    write_csv(OUT/'baseline_peptide_geometry.csv',rows)
    write_csv(OUT/'baseline_residue_rmsd.csv',residues)
    report={'diagnostic_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'diagnostic_dependency_sha256':{name:hashlib.sha256((ROOT/'scripts/docking'/name).read_bytes()).hexdigest()
            for name in ('run_redocking.py','peptide_geometry.py')},
        'baseline':str(args.benchmark),'baseline_sha256':hashlib.sha256((directory/'benchmark.json').read_bytes()).hexdigest(),
        'baseline_seeds':summaries,'native_pose_control':native_score(),
        'diagnosis':'Both proline tertiary peptide C-N bonds were rotatable; docking produces nonplanar amides. Baseline stereochemistry checks did not test peptide planarity.',
        'acceptance_unchanged':'At least 4/5 seeds with <=2 A ligand RMSD among top five distinct poses',
        'screening_validated':False}
    variant=prepare_control()
    report['amide_control_preparation']=str(variant.relative_to(ROOT))
    report['amide_control_torsions']=json.loads((variant/'preparation.json').read_text())['validation']['flexible_torsions']
    save_json(OUT/'diagnosis.json',report)
    print(json.dumps(report,indent=2),flush=True)
    if args.run_amide_control:
        subprocess.run([sys.executable,str(ROOT/'scripts/docking/run_redocking.py'),
            '--preparation-dir',str(variant.relative_to(ROOT)),
            '--output-base',str((OUT/'benchmarks').relative_to(ROOT))],cwd=ROOT,check=True)
    latest_name=json.loads((variant/'preparation.json').read_text()).get('latest_benchmark')
    if latest_name:
        latest=ROOT/latest_name
        rows,residues,summaries=audit(latest.parent)
        write_csv(OUT/'amide_control_peptide_geometry.csv',rows)
        write_csv(OUT/'amide_control_residue_rmsd.csv',residues)
        report['amide_control_benchmark']=str(latest.relative_to(ROOT))
        report['amide_control_seeds']=summaries
        report['amide_control_passed']=json.loads(latest.read_text())['passed']
        report['amide_control_benchmark_sha256']=hashlib.sha256(latest.read_bytes()).hexdigest()
        save_json(OUT/'diagnosis.json',report)


if __name__=='__main__': main()
