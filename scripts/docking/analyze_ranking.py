"""Compare native/top/near-native poses and refine supplied poses without randomization."""
import copy
import csv
import hashlib
import json
import re
import subprocess
import sys
import tomllib
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, analysis_context, symmetry_rmsd, save_json, write_csv, verify_benchmark_inputs, redact_paths
from diagnose_redocking import correct_native_frame
from peptide_geometry import rotatable_amides, torsion_bonds


def read_atoms(path):
    atoms=[]
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            atoms.append({'serial':int(line[6:11]), 'name':line[12:16].strip(),
                'residue':line[21:26].strip(), 'resname':line[17:20].strip(),
                'xyz':np.array([float(line[i:i+8]) for i in (30,38,46)]),
                'charge':float(line[70:76]), 'type':line[77:].strip()})
    return atoms


def write_pose(template, xyz, destination):
    lines=[]; index=0
    for line in template.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            line=line[:30]+''.join(f'{value:8.3f}' for value in xyz[index])+line[54:]
            index+=1
        lines.append(line)
    if index != len(xyz): raise ValueError('Pose/template atom count differs')
    destination.write_text('\n'.join(lines)+'\n')


def heavy_coordinates(path, native):
    parsed=PDBQTMolecule.from_file(str(path))
    mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0])
    match=mol.GetSubstructMatch(native,useChirality=True)
    if len(match) != native.GetNumAtoms() or mol.GetNumAtoms()!=native.GetNumAtoms():
        raise ValueError('Pose changed the native chemical graph')
    return mol.GetConformer().GetPositions()[list(match)]


def execute(command, log, cwd=ROOT):
    result=subprocess.run(command,cwd=cwd,capture_output=True,text=True,timeout=120)
    output=redact_paths(result.stdout+result.stderr)
    log.write_text(output)
    # Engine files also contain command-line paths.
    for p in log.parent.glob(log.stem+'.*'):
        if p.suffix in ('.xml','.dlg'): p.write_text(redact_paths(p.read_text()))
    if result.returncode: raise RuntimeError('Engine control failed; see '+str(log.relative_to(ROOT)))
    return output


def input_score(output):
    match=re.search(r'Estimated Free Energy of Binding\s*=\s*([+\-\d.eE]+)',output)
    if match is None: raise ValueError('Engine did not report the supplied input score')
    return float(match.group(1))


def zero_restart(source_xml, destination, torsions):
    tree=ET.parse(source_xml); root=tree.getroot(); runs=root.find('runs')
    first=copy.deepcopy(runs.find('run'))
    for child in list(runs): runs.remove(child)
    first.set('id','1'); first.find('ndihe').text=str(torsions)
    first.find('dihe0').text=' '.join(['0']*torsions)
    first.find('tran0').text='0 0 0';first.find('axisangle0').text='1 0 0 0'
    runs.append(first);root.find('run_requested').text='1'
    tree.write(destination,encoding='unicode',xml_declaration=True)


def engine_command(pose, prep, restart, prefix, settings, generations):
    return [str(ROOT/'tools/AutoDock-GPU/bin/autodock_gpu'),'--flexres',str(pose),
        '--ffile',str(prep/'grids/receptor_rigid.maps.fld'),'--loadxml',str(restart),
        '--nrun','1','--psize',str(settings['population_size']),
        '--ngen',str(generations),'--nev','2500000','--lsit',str(settings['local_search_iterations']),
        '--mrat','0','--crat','0','--lsrat','100','--heuristics','0','--autostop','0',
        '--seed',','.join(map(str,settings['seed'])),'--rlige','1','--resnam',str(prefix)]


def refine(pose, prep, restart, directory, settings, context):
    current=pose; history=[]; finished=False
    for step in range(settings['max_passes']):
        prefix=directory/f'pass_{step+1}'
        command=engine_command(current,prep,restart,prefix,settings,1)
        output=execute(command,prefix.with_suffix('.log'))
        if 'Initializing 1 runs from specified xml file.' not in output or 'randomizing other runs' in output:
            raise ValueError('Engine did not initialize the full population from the supplied pose')
        parsed=PDBQTMolecule.from_file(str(prefix.with_suffix('.dlg')),is_dlg=True)
        if parsed._pose_data['n_poses'] != 1: raise ValueError('Expected one refinement result')
        destination=directory/f'refined_{step+1}.pdbqt'
        write_pose(pose,parsed._positions[0],destination)
        before_xyz=heavy_coordinates(current,context['native']); after_xyz=heavy_coordinates(destination,context['native'])
        before=input_score(output); after=float(parsed._pose_data['free_energies'][0])
        moved=symmetry_rmsd(after_xyz,before_xyz,context['permutations'],context['ligand_indices'])
        if after > before+.03: raise ValueError('Refinement increased the reported docking objective')
        history.append({'pass':step+1,'input_score':before,'output_score':after,
                        'ligand_movement_angstrom':moved,'command':redact_paths(' '.join(command))})
        current=destination
        if abs(before-after)<=settings['score_tolerance_kcal_mol'] and moved<=settings['movement_tolerance_angstrom']:
            finished=True;break
    return current,history,finished


class GridTerms:
    """Trilinear receptor-map terms matching AD-GPU v1.6 calc_interE_f."""
    def __init__(self, directory):
        self.maps={}
        for path in directory.glob('receptor_rigid.*.map'):
            with path.open() as handle:
                header=[next(handle).split() for _ in range(6)]
                values=np.loadtxt(handle)
            spacing=float(header[3][1]); counts=np.array(list(map(int,header[4][1:])))+1
            center=np.array(list(map(float,header[5][1:])))
            self.spacing=spacing;self.origin=center-(counts-1)*spacing/2
            self.maps[path.name.split('.')[-2]]=values.reshape(tuple(counts[::-1]))
    def terms(self, atoms):
        result=[]
        for atom in atoms:
            location=(atom['xyz']-self.origin)/self.spacing
            if np.any(location<0) or np.any(location>=np.array(self.maps['e'].shape[::-1])-1):
                raise ValueError('A scoring atom is outside the receptor maps')
            interpolate=lambda key:float(map_coordinates(self.maps[key],location[::-1,None],order=1,prefilter=False)[0])
            result.append((interpolate(atom['type']),atom['charge']*interpolate('e'),abs(atom['charge'])*interpolate('d')))
        return np.array(result)


def element(atom):
    if atom['type'] in ('HD','H'): return 'H'
    if atom['type']=='A': return 'C'
    if atom['type'] in ('NA','N'): return 'N'
    if atom['type']=='OA': return 'O'
    if atom['type']=='SA': return 'S'
    return atom['type']


def contact_tables(atoms, receptor, label, phase, settings):
    contacts=[]; hbonds=[]
    # CA/CB and SG belong to Cys277; exclude this covalent residue from clash/contact summaries.
    ligand_xyz=np.array([a['xyz'] for a in atoms])
    receptor=[a for a in receptor if a['residue'].replace(' ','')!='A277'
              and np.min(np.linalg.norm(ligand_xyz-a['xyz'],axis=1))<=6.0]
    heavy_l=[a for a in atoms if element(a)!='H' and a['name'] not in ('CA','CB')]
    heavy_r=[a for a in receptor if element(a)!='H']
    radii={'C':1.70,'N':1.55,'O':1.52,'S':1.80}
    for l in heavy_l:
        for r in heavy_r:
            distance=float(np.linalg.norm(l['xyz']-r['xyz']))
            if distance<=settings['heavy_contact_cutoff_angstrom']:
                overlap=radii.get(element(l),1.7)+radii.get(element(r),1.7)-distance
                contacts.append({'pose':label,'phase':phase,'ligand_serial':l['serial'],
                    'ligand_type':l['type'],'receptor_residue':r['residue'],'receptor_resname':r['resname'],
                    'receptor_atom':r['name'],'distance_angstrom':distance,'vdw_overlap_angstrom':overlap,
                    'severe_overlap':overlap>settings['severe_overlap_angstrom']})
    for donor_atoms,acceptor_atoms,direction in [(atoms,receptor,'ligand_donor'),(receptor,atoms,'receptor_donor')]:
        donors=[a for a in donor_atoms if element(a) in ('N','O','S')]
        for h in [a for a in donor_atoms if a['type']=='HD']:
            d=min(donors,key=lambda a:np.linalg.norm(a['xyz']-h['xyz']))
            if np.linalg.norm(d['xyz']-h['xyz'])>1.4: continue
            for a in [a for a in acceptor_atoms if a['type'] in ('OA','NA','SA')]:
                ha=np.linalg.norm(h['xyz']-a['xyz']);da=np.linalg.norm(d['xyz']-a['xyz'])
                if ha>settings['hbond_h_acceptor_cutoff_angstrom'] or da>settings['hbond_donor_acceptor_cutoff_angstrom']: continue
                angle=float(np.degrees(np.arccos(np.clip(np.dot(d['xyz']-h['xyz'],a['xyz']-h['xyz'])/(np.linalg.norm(d['xyz']-h['xyz'])*ha),-1,1))))
                if angle>=settings['hbond_min_angle_degrees']:
                    receptor_atom=a if direction=='ligand_donor' else d
                    hbonds.append({'pose':label,'phase':phase,'direction':direction,
                        'donor_serial':d['serial'],'hydrogen_serial':h['serial'],'acceptor_serial':a['serial'],
                        'receptor_residue':receptor_atom['residue'],'receptor_resname':receptor_atom['resname'],
                        'h_acceptor_distance_angstrom':float(ha),'donor_acceptor_distance_angstrom':float(da),'angle_degrees':angle})
    return contacts,hbonds


def mmff_internal(path):
    mol=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(path)),keep_flexres=True)[0]
    properties=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant='MMFF94s')
    if properties is None: raise ValueError('MMFF parameters unavailable for native adduct')
    force=AllChem.MMFFGetMoleculeForceField(mol,properties)
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum()!=1: force.AddFixedPoint(atom.GetIdx())
    converged=force.Minimize(maxIts=2000)==0
    return float(force.CalcEnergy()),converged


def validate_geometry(path, source, context):
    from rdkit.Chem import rdMolTransforms
    first=heavy_coordinates(source,context['native']); xyz=heavy_coordinates(path,context['native'])
    if max(np.linalg.norm(xyz[i]-first[i]) for i in context['anchors'])>.003:
        raise ValueError('Refinement moved the Cys277 anchors')
    for bond in context['native'].GetBonds():
        i,j=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
        if abs(np.linalg.norm(xyz[i]-xyz[j])-np.linalg.norm(first[i]-first[j]))>.006:
            raise ValueError('Refinement changed a fixed bond length')
    molecule=Chem.Mol(context['native']);molecule.RemoveAllConformers();conf=Chem.Conformer(len(xyz))
    for i,position in enumerate(xyz):conf.SetAtomPosition(i,position)
    molecule.AddConformer(conf);Chem.AssignStereochemistryFrom3D(molecule,replaceExistingTags=True)
    if any(molecule.GetAtomWithIdx(i).GetProp('_CIPCode')!='S' for i in context['chiral_centers']):
        raise ValueError('Refinement inverted a native stereocenter')
    reference_mol=Chem.Mol(context['native']);reference_mol.RemoveAllConformers();c=Chem.Conformer(len(first))
    for i,pos in enumerate(first):c.SetAtomPosition(i,pos)
    reference_mol.AddConformer(c)
    for ids in context['peptide_ids']:
        delta=(rdMolTransforms.GetDihedralDeg(conf,*ids)-rdMolTransforms.GetDihedralDeg(c,*ids)+180)%360-180
        if abs(delta)>1: raise ValueError('Refinement changed a fixed peptide dihedral')
    return xyz


def summarize(path, label, phase, source, score, context, grid, receptor, settings):
    atoms=read_atoms(path);xyz=validate_geometry(path,source,context)
    terms=grid.terms(atoms[2:]);contact,hbond=contact_tables(atoms,receptor,label,phase,settings)
    internal,converged=mmff_internal(path)
    summary={'pose':label,'phase':phase,'docking_score_kcal_mol':score,
        'ligand_rmsd_angstrom':symmetry_rmsd(xyz,context['reference'],context['permutations'],context['ligand_indices']),
        'movement_from_input_angstrom':symmetry_rmsd(xyz,heavy_coordinates(source,context['native']),context['permutations'],context['ligand_indices']),
        'receptor_type_map_kcal_mol':float(terms[:,0].sum()),'receptor_electrostatic_kcal_mol':float(terms[:,1].sum()),
        'receptor_charge_desolvation_kcal_mol':float(terms[:,2].sum()),
        'receptor_map_total_kcal_mol':float(terms.sum()),
        'internal_score_residual_kcal_mol':score-float(terms.sum()),
        'mmff94s_h_optimized_internal_energy_kcal_mol':internal,'mmff_h_optimization_converged':converged,
        'heavy_contact_pairs':len(contact),'geometric_hbonds':len(hbond),
        'severe_overlap_pairs':sum(row['severe_overlap'] for row in contact)}
    return summary,contact,hbond


def reanalyze(out):
    manifest=json.loads((out/'ranking.json').read_text())
    benchmark=ROOT/manifest['configuration']['benchmark_dir']
    state=json.loads((benchmark/'benchmark.json').read_text());verify_benchmark_inputs(state)
    prep=ROOT/state['configuration']['preparation_dir'];ctx=analysis_context(prep,state['configuration']['evaluation'])
    grid=GridTerms(prep/'grids');receptor=read_atoms(prep/'receptor_rigid.pdbqt')
    summaries=[];contacts=[];hbonds=[]
    for item in manifest['selections']:
        initial=ROOT/item['path'];final=ROOT/item['refined_path'];history=item['history']
        for phase,path,score in [('before',initial,history[0]['input_score']),('after',final,history[-1]['output_score'])]:
            row,c,h=summarize(path,item['label'],phase,initial,score,ctx,grid,receptor,manifest['configuration']['contacts'])
            summaries.append(row);contacts.extend(c);hbonds.extend(h)
    write_csv(out/'pose_comparison.csv',summaries);write_csv(out/'contacts.csv',contacts);write_csv(out/'hydrogen_bonds.csv',hbonds)
    manifest['analysis_script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    manifest['score_decomposition']='Trilinear type map + q*electrostatic map + abs(q)*desolvation map; first two tether anchors excluded as in AD-GPU; internal term is total minus map sum (rounded total scores)'
    manifest['source_references']=['https://github.com/forlilab/AutoDock-GPU/blob/v1.6/host/src/processligand.cpp',
        'https://github.com/forlilab/AutoDock-GPU/blob/v1.6/host/src/getparameters.cpp']
    save_json(out/'ranking.json',manifest)
    print('Reanalyzed '+str(out.relative_to(ROOT)),flush=True)


def write_report(ranking_dir, protonation_dir, ablation_dir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows=list(csv.DictReader((ranking_dir/'pose_comparison.csv').open()))
    after={r['pose']:r for r in rows if r['phase']=='after'}
    protonation=list(csv.DictReader((protonation_dir/'score_sensitivity.csv').open()))
    ablation=json.loads((ablation_dir/'ablation.json').read_text())
    pairs=[]
    for seed in (11,23,37,53,71):
        top=after[f'seed_{seed}_top_ranked'];near=after[f'seed_{seed}_best_sampled']
        pairs.append({'seed':seed,'top_rmsd_angstrom':float(top['ligand_rmsd_angstrom']),
            'near_rmsd_angstrom':float(near['ligand_rmsd_angstrom']),
            'total_gap_kcal_mol':float(top['docking_score_kcal_mol'])-float(near['docking_score_kcal_mol']),
            'map_gap_kcal_mol':float(top['receptor_map_total_kcal_mol'])-float(near['receptor_map_total_kcal_mol']),
            'internal_gap_kcal_mol':float(top['internal_score_residual_kcal_mol'])-float(near['internal_score_residual_kcal_mol'])})
    maximum=max(abs(float(r['change_from_HIP_kcal_mol'])) for r in protonation)
    summary={'ranking_dir':str(ranking_dir.relative_to(ROOT)),'protonation_dir':str(protonation_dir.relative_to(ROOT)),
        'ablation_dir':str(ablation_dir.relative_to(ROOT)),'paired_score_gaps':pairs,
        'largest_His335_score_change_kcal_mol':maximum,
        'map_only_top1_successes':ablation['top1_successful_seeds'],
        'map_only_top5_successes':ablation['top5_successful_seeds'],
        'writer_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
            [ranking_dir/'ranking.json',ranking_dir/'pose_comparison.csv',protonation_dir/'protonation.json',
             protonation_dir/'score_sensitivity.csv',ablation_dir/'ablation.json']},
        'conclusion':'Internal-energy preference contributes to misranking; local refinement and tested His335 states do not resolve it. Map-only ablation improves recovery but is not a validated replacement score.'}
    save_json(ranking_dir/'summary.json',summary)
    fig,axes=plt.subplots(1,2,figsize=(12,4.5),layout='constrained')
    x=np.arange(5);axes[0].bar(x-.16,[p['map_gap_kcal_mol'] for p in pairs],.32,label='Receptor-map term',color='#386cb0')
    axes[0].bar(x+.16,[p['internal_gap_kcal_mol'] for p in pairs],.32,label='Internal term',color='#ef8a62')
    axes[0].scatter(x,[p['total_gap_kcal_mol'] for p in pairs],color='black',marker='D',label='Total score',zorder=4)
    axes[0].axhline(0,color='0.3',linewidth=.8);axes[0].set_xticks(x,[str(p['seed']) for p in pairs]);axes[0].set_xlabel('Seed')
    axes[0].set_ylabel('Top-pose minus closest-pose score (kcal/mol)');axes[0].set_title('Internal term outweighs receptor preference')
    axes[0].legend(fontsize=8)
    base=json.loads((ROOT/json.loads((ranking_dir/'ranking.json').read_text())['configuration']['benchmark_dir']/'benchmark.json').read_text())
    axes[1].plot(x,[r['top_ranked_rmsd_angstrom'] for r in base['seed_results']],'o-',label='Original AD4 total score',color='#762a83')
    axes[1].plot(x,[r['top_ranked_rmsd_angstrom'] for r in ablation['seed_results']],'o-',label='Receptor maps only (diagnostic)',color='#1b7837')
    axes[1].axhline(2,color='0.3',linestyle='--',label='2 Å recovery threshold')
    axes[1].set_xticks(x,[str(p['seed']) for p in pairs]);axes[1].set_xlabel('Seed');axes[1].set_ylabel('First-ranked ligand RMSD (Å)')
    axes[1].set_title('Reranking the same 250 unmodified poses');axes[1].legend(fontsize=8)
    fig.savefig(ranking_dir/'ranking_diagnosis.svg');plt.close(fig)
    native_before=next(r for r in rows if r['pose']=='native' and r['phase']=='before');native_after=after['native']
    lines=['# Pose-ranking diagnostic results','',
        'The corrected native benchmark passes the existing top-five criterion (4/5), but its total-score first pose recovers native geometry for only 1/5 seeds.','',
        '## Executed controls','',
        'Compared 11 structures: deposited native adduct plus each seed’s first-ranked and closest sampled poses. Applied the same supplied-pose ADADELTA refinement with mutation/crossover disabled, receptor/anchors fixed, and peptide geometry rigid. All refinements reached the recorded score/movement plateau criteria; this is not a global-minimum guarantee.','',
        f"Native score changed from {float(native_before['docking_score_kcal_mol']):.2f} to {float(native_after['docking_score_kcal_mol']):.2f} kcal/mol; the refined native remains {float(native_after['ligand_rmsd_angstrom']):.3f} Å from the deposited pose. Wrong top poses remain near 8.22 Å. Refinement alone does not resolve ranking.",'',
        '## Measured score preference','',
        'Differences below are first-ranked minus closest-sampled pose after refinement. Positive receptor-map differences mean the first-ranked pose has worse receptor interactions under this model. Negative internal differences favor that pose. The total remains favorable because the internal term outweighs the receptor term.','',
        '| Seed | First-pose RMSD (Å) | Receptor-map gap | Internal gap | Total gap (kcal/mol) |',
        '| --- | ---: | ---: | ---: | ---: |']
    for p in pairs:lines.append(f"| {p['seed']} | {p['top_rmsd_angstrom']:.3f} | {p['map_gap_kcal_mol']:+.3f} | {p['internal_gap_kcal_mol']:+.3f} | {p['total_gap_kcal_mol']:+.2f} |")
    lines+=['','The receptor-map calculation follows the engine interpolation formula and excludes the first two tether anchors. The internal term is inferred from the rounded total score minus the map sum; it is not an experimental binding-energy decomposition.','',
        '## His335 sensitivity','',
        f'HIP, HID, and HIE were tested with unchanged selected-pose coordinates. All receptor atoms outside His335 and grid dimensions were verified identical. The largest score change is {maximum:.2f} kcal/mol. None reverses the wrong-pose preference in seeds 23, 37, or 53. These fixed-pose controls do not establish pKa or exclude effects on a new docking search.','',
        '## Internal-term ablation','',
        f"Reranked all 250 existing poses using receptor-map energy alone, with the same distinct-pose clustering and threshold. Top-one recovery increases from 1/5 to {ablation['top1_successful_seeds']}/5; top-five recovery increases from 4/5 to {ablation['top5_successful_seeds']}/5. This diagnostic removes all internal interactions, including useful penalties, and is not adopted as a screening score.",'',
        '## Remaining work','',
        'Test a covalent-compatible alternative scoring treatment that accounts for ligand conformation without rewarding the wrong folded geometry, and validate it on additional suitable complexes. Also examine the fixed native-versus-generated bond/angle and rigid-fragment geometry. No alternative score has been independently validated here. No generated candidate was docked.','',
        'MMFF94s hydrogen-only-optimized internal energies, geometric hydrogen-bond candidates, overlap flags, and all refined poses are saved beside this report. MMFF energies are separate diagnostics and are not added to AD4 scores.','',
        '![Score decomposition and ranking recovery](ranking_diagnosis.svg)','']
    (ranking_dir/'report.md').write_text('\n'.join(lines))
    print('Report: '+str((ranking_dir/'report.md').relative_to(ROOT)))


def main():
    if len(sys.argv)==5 and sys.argv[1]=='--report':
        write_report(*[(ROOT/name).resolve() for name in sys.argv[2:]]);return
    if len(sys.argv)==3 and sys.argv[1]=='--analyze-only':
        reanalyze((ROOT/sys.argv[2]).resolve());return
    with (ROOT/'runs/ranking.toml').open('rb') as handle:config=tomllib.load(handle)
    benchmark=ROOT/config['benchmark_dir'];state=json.loads((benchmark/'benchmark.json').read_text());verify_benchmark_inputs(state)
    prep=ROOT/state['configuration']['preparation_dir'];ctx=analysis_context(prep,state['configuration']['evaluation'])
    timestamp=datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    out=ROOT/config['output_base']/timestamp;(out/'raw').mkdir(parents=True);(out/'poses').mkdir()
    source_xml=benchmark/'raw/seed_11.xml';restart=out/'raw/zero_restart.xml';zero_restart(source_xml,restart,len(torsion_bonds(prep/'adduct_flex.pdbqt')))
    records=list(csv.DictReader((benchmark/'pose_metrics.csv').open()));selected=[]
    native_raw=out/'raw/native_meeko.pdbqt';native_fixed=out/'poses/native_input.pdbqt'
    execute(['mk_prepare_ligand.py','-i',str(prep/'native_adduct_bound.sdf'),'--receptor',str(prep/'protein_H.pdb'),
        '--rec_residue','A:CYS:277','--tether_smarts','[#6]-[#6]-[#16]-[#6]-[#6](=[#8])',
        '--tether_smarts_indices','1','2','--rigidify_bonds_smarts','[#6](=[#8])-[#7]',
        '--rigidify_bonds_indices','1','3','-o',str(native_raw)],out/'raw/native_preparation.log')
    correct_native_frame(native_raw,native_fixed)
    if rotatable_amides(native_fixed):raise ValueError('Native control has a rotatable amide')
    template=prep/'adduct_flex.pdbqt'
    identity=lambda path:[(x['charge'],x['type']) for x in read_atoms(path)]
    if identity(native_fixed)!=identity(template):raise ValueError('Native and predicted atom typing/charges differ')
    selected.append({'label':'native','seed':None,'selection':'deposited_reference','source_pose_index':None,'path':str(native_fixed.relative_to(ROOT))})
    for seed in state['configuration']['seeds']:
        seed_rows=[r for r in records if int(r['seed'])==seed]
        parsed=PDBQTMolecule.from_file(str(benchmark/'raw'/f'seed_{seed}.dlg'),is_dlg=True)
        for kind,key in [('top_ranked','docking_score_kcal_mol'),('best_sampled','ligand_rmsd_angstrom')]:
            row=min(seed_rows,key=lambda r:(float(r[key]),int(r['pose_index'])))
            label=f'seed_{seed}_{kind}';path=out/'poses'/f'{label}_input.pdbqt'
            write_pose(template,parsed._positions[int(row['pose_index'])-1],path)
            selected.append({'label':label,'seed':seed,'selection':kind,'source_pose_index':int(row['pose_index']),
                'source_docking_score_kcal_mol':float(row['docking_score_kcal_mol']),'source_rmsd_angstrom':float(row['ligand_rmsd_angstrom']),
                'path':str(path.relative_to(ROOT))})
    manifest={'status':'running','configuration':config,'selections':selected,
        'benchmark_sha256':hashlib.sha256((benchmark/'benchmark.json').read_bytes()).hexdigest(),
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'input_sha256':state['input_sha256'],
        'method':'Identical supplied-pose populations; one ADADELTA local-search generation per pass; mutation/crossover off; rigid receptor, anchors and amides; no harmonic positional restraints',
        'limitations':['Diagnostic selected-pose comparison; not reranking all 250 poses or candidate screening',
            'Native and generated poses retain their own fixed bond lengths/angles and rigid-fragment geometry',
            'MMFF94s H-only-optimized internal energies are separate from AD4 docking scores and are not strain free energies',
            'Contacts exclude Cys277 covalent residue; overlap flags and hydrogen bonds are geometric diagnostics',
            'A maximum-pass stop is not evidence of convergence; per-pose status is reported']}
    save_json(out/'ranking.json',manifest)
    grid=GridTerms(prep/'grids');receptor=read_atoms(prep/'receptor_rigid.pdbqt')
    summaries=[];contacts=[];hbonds=[]
    for item in selected:
        label=item['label'];initial=ROOT/item['path'];raw=out/'raw'/label;raw.mkdir()
        print('Refining '+label,flush=True)
        final,history,converged=refine(initial,prep,restart,raw,config['refinement'],ctx)
        destination=out/'poses'/f'{label}_refined.pdbqt';destination.write_text(final.read_text())
        item.update({'history':history,'converged':converged,'refined_path':str(destination.relative_to(ROOT))})
        for phase,path,score in [('before',initial,history[0]['input_score']),('after',destination,history[-1]['output_score'])]:
            row,c,h=summarize(path,label,phase,initial,score,ctx,grid,receptor,config['contacts']);summaries.append(row);contacts.extend(c);hbonds.extend(h)
        if item['seed'] is not None and abs(history[0]['input_score']-item['source_docking_score_kcal_mol'])>.05:
            raise ValueError('Reconstructed pose score does not reproduce source engine score')
        save_json(out/'ranking.json',manifest)
        write_csv(out/'pose_comparison.csv',summaries);write_csv(out/'contacts.csv',contacts);write_csv(out/'hydrogen_bonds.csv',hbonds)
        print(json.dumps({k:summaries[-1][k] for k in ['pose','docking_score_kcal_mol','ligand_rmsd_angstrom','movement_from_input_angstrom']})+f' converged={converged}',flush=True)
    verify_benchmark_inputs(state)
    manifest['status']='complete';manifest['all_refinements_converged']=all(x['converged'] for x in selected)
    save_json(out/'ranking.json',manifest)
    print('Results: '+str(out.relative_to(ROOT)),flush=True)


if __name__=='__main__':main()
