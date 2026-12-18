"""Frozen external-ligand validation on 3S3J with explicit receptor-repair provenance."""
import csv
import hashlib
import json
import itertools
import re
import subprocess
import sys
import tomllib
from datetime import datetime,timezone
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
from rdkit.Chem.rdMolTransforms import GetDihedralDeg,SetDihedralDeg
from meeko import PDBQTMolecule,RDKitMolCreate

from run_redocking import ROOT,save_json,write_csv,symmetry_rmsd,rank_distinct_poses,redact_paths
from analyze_ranking import GridTerms,read_atoms
from peptide_geometry import rotatable_amides


def coordinates(line):return np.array([float(line[i:i+8]) for i in (30,38,46)])


def selected_atoms(lines,chain,protein=False):
    records=[l for l in lines if l.startswith(('ATOM  ','HETATM')) and l[21]==chain
        and l[76:78].strip() not in ('H','D') and l[17:20].strip() not in ('HOH','SO4')
        and (not protein or l.startswith('ATOM  ') and 1<=int(l[22:26])<=687)]
    # One highest-occupancy conformer per residue, then blank/A/B preference; no mixing A/B.
    residues={}
    for line in records:residues.setdefault(int(line[22:26]),[]).append(line)
    result=[]
    for resno,atoms in residues.items():
        labels=sorted(set(l[16] for l in atoms)-{' '})
        chosen=min(labels,key=lambda label:(-sum(float(l[54:60]) for l in atoms if l[16]==label),label)) if labels else ' '
        used=set()
        for line in atoms:
            if line[16] not in (' ',chosen) or line[12:16] in used:continue
            used.add(line[12:16]);result.append(line[:16]+' '+line[17:])
    return result


def fit(moving,reference):
    a=moving.mean(0);b=reference.mean(0);u,_,v=np.linalg.svd((moving-a).T@(reference-b))
    if np.linalg.det(u@v)<0:u[:,-1]*=-1
    r=u@v
    return r,b-a@r,float(np.sqrt(np.mean(np.sum((moving@r+b-a@r-reference)**2,axis=1))))


def rotate_group(xyz, moving, first, second, angle):
    result=xyz.copy();origin=xyz[first];axis=xyz[second]-origin;axis/=np.linalg.norm(axis)
    values=xyz[moving]-origin;c=np.cos(angle);sn=np.sin(angle)
    result[moving]=origin+values*c+np.cross(axis,values)*sn+np.outer(values@axis,axis)*(1-c)
    return result


def repair_protein(protein,donor_lines,block):
    donor={(int(l[22:26]),l[12:16].strip()):l for l in donor_lines if l.startswith('ATOM  ') and l[21]=='A' and l[16] in (' ','A') and l[76:78].strip() not in ('H','D')}
    observed={(int(l[22:26]),l[12:16].strip()):l for l in protein}
    missing={}
    for row in block.find('_pdbx_unobs_or_zero_occ_atoms.',['auth_asym_id','auth_seq_id','auth_atom_id']):
        if row[0]=='A' and any(key[0]==int(row[1]) for key in observed):missing.setdefault(int(row[1]),[]).append(row[2])
    repaired=list(protein);audit=[];serial=80000
    radii={'C':1.70,'N':1.55,'O':1.52,'S':1.80}
    all_bonds=list(block.find('_chem_comp_bond.',['comp_id','atom_id_1','atom_id_2','value_order']))
    for resno,names in missing.items():
        added_names=sorted(set(names));comp=observed[(resno,'CA')][17:20].strip()
        local_names=list(dict.fromkeys([key[1] for key in observed if key[0]==resno]+added_names))
        adjacency={name:set() for name in local_names}
        for row in all_bonds:
            if row[0]==comp and row[1] in adjacency and row[2] in adjacency:
                adjacency[row[1]].add(row[2]);adjacency[row[2]].add(row[1])
        available={name for name in local_names if (resno,name) in observed}
        boundary={name for name in available if adjacency[name]&set(added_names)}
        if len(boundary)!=1:raise ValueError(f'Repair requires one connected attachment for residue {resno}')
        pin_name=next(iter(boundary));neighbors=sorted(adjacency[pin_name]&available)
        if len(neighbors)>=2:
            attachment=(neighbors[0],pin_name,neighbors[1])
        else:
            parent=neighbors[0];grandparents=sorted((adjacency[parent]&available)-{pin_name})
            if not grandparents:raise ValueError(f'Incomplete attachment frame for residue {resno}')
            # Prefer the chain leading back to CA over terminal O atoms.
            grandparent=min(grandparents,key=lambda name:(name not in ('N','CA','CB','CG'),name))
            attachment=(grandparent,parent,pin_name)
        common=[(resno,name) for name in attachment if (resno,name) in observed and (resno,name) in donor]
        if len(common)!=3:raise ValueError(f'Incomplete sidechain attachment frame for residue {resno}')
        if any(observed[key][17:20]!=donor[key][17:20] for key in common):raise ValueError('Repair reference residue identity differs')
        moving=np.array([coordinates(donor[key]) for key in common]);reference=np.array([coordinates(observed[key]) for key in common])
        rotation,translation,residual=fit(moving,reference)
        if residual>.6:raise ValueError(f'Repair fit too poor for residue {resno}: {residual:.3f} A')
        pin=(resno,pin_name)
        translation+=coordinates(observed[pin])-(coordinates(donor[pin])@rotation+translation)
        index={name:i for i,name in enumerate(local_names)}
        xyz=[]
        for name in local_names:
            key=(resno,name)
            if key in observed:xyz.append(coordinates(observed[key]))
            elif key in donor:xyz.append(coordinates(donor[key])@rotation+translation)
            else:raise ValueError(f'Missing donor atom {key}')
        xyz=np.array(xyz);graph={i:set() for i in range(len(local_names))}
        edges=[]
        for row in all_bonds:
            if row[0]!=comp or row[1] not in index or row[2] not in index:continue
            i,j=index[row[1]],index[row[2]];graph[i].add(j);graph[j].add(i);edges.append((i,j,row[3]))
        rotations=[]
        for first,second,order in edges:
            if order!='sing' or comp=='ARG' and {local_names[first],local_names[second]}=={'NE','CZ'}:continue
            for a,b in [(first,second),(second,first)]:
                pending=[b];component=set()
                while pending:
                    node=pending.pop()
                    if node in component:continue
                    component.add(node)
                    pending.extend(n for n in graph[node] if {node,n}!={a,b} and n not in component)
                if a in component or index['CB'] in component:continue
                names_in={local_names[i] for i in component-{b}}
                if names_in<=set(added_names) and len(component)>1:
                    rotations.append((a,b,sorted(component)))
            if {first,second}=={index['CA'],index['CB']} and not ((adjacency['CB']&available)-{'CA'}):
                rotations.append((index['CA'],index['CB'],[index[n] for n in added_names]))
        # Stable upstream-to-downstream order; sample three torsional offsets.
        rotations.sort(key=lambda item:-len(item[2]));rotations=rotations[:4]
        environment=[line for line in repaired if int(line[22:26])!=resno]
        tree=cKDTree(np.array([coordinates(line) for line in environment]))
        env_radii=np.array([radii.get(line[76:78].strip(),1.7) for line in environment])
        added_indices=[index[name] for name in added_names]
        added_radii=np.array([radii.get(donor[(resno,name)][76:78].strip(),1.7) for name in added_names])
        best=None
        for offsets in itertools.product((0,120,240),repeat=len(rotations)):
            candidate=xyz.copy()
            for (a,b,group),angle in zip(rotations,offsets):candidate=rotate_group(candidate,group,a,b,np.radians(angle))
            distances,neighbors=tree.query(candidate[added_indices],k=8)
            overlap=added_radii[:,None]+env_radii[neighbors]-distances
            score=float(np.sum(np.maximum(overlap-.5,0)**2)+100*np.sum(np.maximum(1.9-distances,0)**2))
            key=(score,offsets)
            if best is None or key<best[0]:best=(key,candidate,distances)
        _,xyz,distances=best
        if distances.min()<1.65:raise ValueError(f'No clash-free repair rotamer for residue {resno}')
        for name in added_names:
            original=donor[(resno,name)];position=xyz[index[name]];serial+=1
            line=f'ATOM  {serial:5d}'+original[11:30]+''.join(f'{v:8.3f}' for v in position)+original[54:]
            repaired.append(line);audit.append({'residue':resno,'atom':name,'source':'2Q3Z','fit_rmsd_angstrom':residual,
                'attachment_atoms':'/'.join(attachment),'rotamer_offsets_degrees':str(best[0][1]),'minimum_other_residue_distance_angstrom':float(distances.min()),
                'x':position[0],'y':position[1],'z':position[2]})
    repaired.sort(key=lambda line:(int(line[22:26]),int(line[6:11])))
    return repaired,audit


def build_adduct(ligand,protein,block):
    anchors=[next(l for l in protein if int(l[22:26])==277 and l[12:16].strip()==name) for name in ('CA','CB','SG')]
    selected=ligand+anchors;indices={(l[21],int(l[22:26]),l[12:16].strip()):i for i,l in enumerate(selected)}
    molecule=Chem.RWMol()
    for line in selected:
        atom=Chem.Atom(line[76:78].strip())
        if line[21]=='B' and line[12:16].strip()=='OXT':atom.SetFormalCharge(-1)
        molecule.AddAtom(atom)
    orders={'sing':Chem.BondType.SINGLE,'doub':Chem.BondType.DOUBLE,'trip':Chem.BondType.TRIPLE,'arom':Chem.BondType.AROMATIC}
    bonds=list(block.find('_chem_comp_bond.',['comp_id','atom_id_1','atom_id_2','value_order']))
    for resno in sorted(set(int(l[22:26]) for l in ligand)):
        comp=next(l[17:20].strip() for l in ligand if int(l[22:26])==resno)
        for row in bonds:
            if row[0]!=comp:continue
            i=indices.get(('B',resno,row[1]));j=indices.get(('B',resno,row[2]))
            if i is not None and j is not None:molecule.AddBond(i,j,orders[row[3].lower()])
    for one,two in [('CA','CB'),('CB','SG')]:molecule.AddBond(indices[('A',277,one)],indices[('A',277,two)],Chem.BondType.SINGLE)
    # Deposited cap--DON and DON--Val links, plus the polymer peptide links.
    links=[(('B',277,'C1'),('B',278,'N')),(('B',278,'C'),('B',279,'N')),
           (('B',279,'C'),('B',280,'N')),(('B',280,'C'),('B',281,'N')),
           (('A',277,'SG'),('B',278,'C6'))]
    for one,two in links:molecule.AddBond(indices[one],indices[two],Chem.BondType.SINGLE)
    native=molecule.GetMol();conf=Chem.Conformer(len(selected))
    for i,line in enumerate(selected):conf.SetAtomPosition(i,coordinates(line))
    native.AddConformer(conf);Chem.SanitizeMol(native);Chem.AssignStereochemistryFrom3D(native)
    expected={(row[0],row[1]):row[3] for row in block.find('_chem_comp_atom.',['comp_id','atom_id','type_symbol','pdbx_stereo_config'])}
    chiral=[]
    for i,line in enumerate(ligand):
        reference=expected[(line[17:20].strip(),line[12:16].strip())]
        if reference in ('R','S'):
            actual=native.GetAtomWithIdx(i).GetProp('_CIPCode')
            if actual!=reference:raise ValueError('Bound inhibitor stereochemistry differs from CCD')
            chiral.append((i,actual))
    if len(Chem.GetMolFrags(native))!=1 or Chem.GetFormalCharge(native)!=-1:raise ValueError('Incorrect adduct connectivity or charge')
    # Missing heavy component atoms are only leaving groups / polymer OXT groups.
    leaving=[]
    for row in block.find('_chem_comp_atom.',['comp_id','atom_id','type_symbol']):
        if row[2] in ('H','D'):continue
        residues=[r for r in set(int(l[22:26]) for l in ligand) if next(l[17:20].strip() for l in ligand if int(l[22:26])==r)==row[0]]
        for resno in residues:
            if ('B',resno,row[1]) not in indices:
                allowed=(row[0]=='PHQ' and row[1]=='CL1') or (row[0]=='02Y' and row[1] in ('N2','N3','OXT')) or (row[1]=='OXT' and resno!=281)
                if not allowed:raise ValueError('Unexplained missing inhibitor heavy atom')
                leaving.append({'residue':resno,'component':row[0],'atom':row[1],'reason':'Leaving atom in assembled cap/peptide/covalent product'})
    amides=[]
    for carbon,oxygen,nitrogen in native.GetSubstructMatches(Chem.MolFromSmarts('[#6](=[#8])-[#7]')):
        a=next(i.GetIdx() for i in native.GetAtomWithIdx(carbon).GetNeighbors() if i.GetIdx() not in (oxygen,nitrogen))
        d=next(i.GetIdx() for i in native.GetAtomWithIdx(nitrogen).GetNeighbors() if i.GetIdx()!=carbon)
        amides.append([a,carbon,nitrogen,d])
    return Chem.AddHs(native,addCoords=True),indices,chiral,amides,leaving,selected


def sdf(path,mol):
    writer=Chem.SDWriter(str(path));writer.write(mol);writer.close()


def execute(command,cwd,log,timeout=600):
    result=subprocess.run(command,cwd=cwd,capture_output=True,text=True,timeout=timeout)
    log.write_text(redact_paths(result.stdout+result.stderr))
    if command[0]=='mmtbx.reduce2':
        for auxiliary in cwd.glob('protein_H.txt'):
            auxiliary.write_text(redact_paths(auxiliary.read_text()))
    if result.returncode:raise RuntimeError('Control failed: '+str(log.relative_to(ROOT)))
    return result.stdout


def prepare(config,out,manifest):
    source=ROOT/'tools'/config['entry'];lines=(source/(config['entry']+'.pdb')).read_text().splitlines()
    block=gemmi.cif.read_file(str(source/(config['entry']+'.cif'))).sole_block()
    ligand=selected_atoms(lines,'B');protein=selected_atoms(lines,'A',protein=True)
    if len(ligand)!=config['expected_ligand_heavy_atoms']:raise ValueError('Unexpected ligand atom count')
    repaired,audit=repair_protein(protein,(ROOT/config['repair_reference']).read_text().splitlines(),block)
    write_csv(out/'repair_atoms.csv',audit)
    native,indices,chiral,amides,leaving,selected=build_adduct(ligand,protein,block)
    sdf(out/'native_adduct_bound.sdf',native)
    write_csv(out/'atom_mapping.csv',[{'index':i,'chain':l[21],'resno':int(l[22:26]),'atom':l[12:16].strip(),'element':l[76:78].strip(),'role':'ligand' if i<len(ligand) else 'anchor'} for i,l in enumerate(selected)])
    start=Chem.Mol(native);start.RemoveAllConformers();params=AllChem.ETKDGv3();params.randomSeed=config['embedding_seed'];params.useRandomCoords=True
    if AllChem.EmbedMolecule(start,params)!=0:raise ValueError('Independent embedding failed')
    # Enforce the declared trans-amide model before anchoring; ETKDG/MMFF can
    # otherwise settle into a cis carbamate/proline conformer that docking cannot change.
    for ids in amides:SetDihedralDeg(start.GetConformer(),*ids,180.0)
    anchors=[indices[('A',277,n)] for n in ('CA','CB')];rdMolAlign.AlignMol(start,native,atomMap=[(i,i) for i in anchors])
    for i in anchors:start.GetConformer().SetAtomPosition(i,native.GetConformer().GetAtomPosition(i))
    properties=AllChem.MMFFGetMoleculeProperties(start);force=AllChem.MMFFGetMoleculeForceField(start,properties)
    for i in anchors:force.AddFixedPoint(i)
    for ids in amides:force.MMFFAddTorsionConstraint(*ids,False,170.0,190.0,100.0)
    if force.Minimize(maxIts=3000)!=0:raise ValueError('Independent conformer minimization did not converge')
    for ids in amides:
        if abs(GetDihedralDeg(start.GetConformer(),*ids))<90:raise ValueError('Independent conformer produced cis peptide; predeclared trans model not met')
    sdf(out/'native_adduct_start.sdf',start)
    raw=out/'raw';(raw/'protein_input.pdb').write_text('\n'.join([l for l in lines if l.startswith(('CRYST1','SSBOND'))]+repaired+['TER','END'])+'\n')
    (raw/'inhibitor.pdb').write_text('\n'.join(ligand)+'\nEND\n')
    execute(['mmtbx.reduce2','protein_input.pdb','approach=add','add_flip_movers=True','output.filename=protein_H.pdb','overwrite=True'],raw,raw/'reduce.log')
    execute(['mk_prepare_receptor.py','-i','protein_H.pdb','-o','receptor','-p','-g','-j','-f','A:277',
        '--set_template','A:277=CYS,A:335=HIP','--box_enveloping','inhibitor.pdb','--padding','8.0'],raw,raw/'receptor.log')
    execute(['mk_prepare_ligand.py','-i',str(out/'native_adduct_start.sdf'),'--receptor','protein_H.pdb','--rec_residue','A:CYS:277',
        '--tether_smarts','[#6]-[#6]-[#16]-[#6]-[#6](=[#8])','--tether_smarts_indices','1','2',
        '--rigidify_bonds_smarts','[#6](=[#8])-[#7]','--rigidify_bonds_indices','1','3','-o',str(out/'adduct_flex.pdbqt')],raw,raw/'ligand.log')
    if rotatable_amides(out/'adduct_flex.pdbqt'):raise ValueError('Rotatable amide in prepared validation input')
    execute(['autogrid4','-p','receptor_rigid.gpf','-l','autogrid.glg'],raw,raw/'grid.log')
    # A reconstruction check ensures the engine input preserves the declared chemistry.
    recovered=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(out/'adduct_flex.pdbqt')),keep_flexres=True)[0])
    native_heavy=Chem.RemoveHs(native)
    if Chem.MolToSmiles(recovered)!=Chem.MolToSmiles(native_heavy):raise ValueError('PDBQT preparation changed the adduct graph')
    original={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in protein}
    hydrogenated={(int(l[22:26]),l[12:16].strip()):coordinates(l) for l in (raw/'protein_H.pdb').read_text().splitlines() if l.startswith('ATOM  ') and l[76:78].strip()!='H'}
    if not original.keys()<=hydrogenated.keys():raise ValueError('Preparation lost observed protein heavy atoms')
    if any(np.linalg.norm(hydrogenated[key]-pos)>.002 for key,pos in original.items() if key[1] in ('N','CA','C','O')):raise ValueError('Preparation changed observed backbone coordinates')
    lig_indices=np.arange(len(ligand));permutations=np.array(native_heavy.GetSubstructMatches(native_heavy,uniquify=False,useChirality=True))
    reference=native_heavy.GetConformer().GetPositions()
    initial=symmetry_rmsd(Chem.RemoveHs(start).GetConformer().GetPositions(),reference,permutations,lig_indices)
    manifest['preparation']={'ligand_heavy_atoms':len(ligand),'repaired_heavy_atoms':len(audit),
        'repaired_residues':len(set(r['residue'] for r in audit)),'repair_source':config['repair_reference'],'repair_attachment_frame':'N/CA/CB fit, CB pinned; only unobserved distal sidechain atoms added; deterministic 3-state rotamer sampling against observed protein only',
        'observed_protein_heavy_atoms':len(original),'observed_backbone_preserved':True,
        'unresolved_residues_not_built':True,'initial_rmsd_angstrom':initial,'formal_charge':Chem.GetFormalCharge(native),
        'bound_product_leaving_atoms':leaving,'His335':'HIP','waters_sulfates':'excluded',
        'chemical_graph_and_stereochemistry_preserved':True,
        'embedding_amides':'Trans initialized and MMFF restrained to 170-190 degrees before PDBQT rigidification'}
    manifest['input_sha256']={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in
        [source/(config['entry']+'.pdb'),source/(config['entry']+'.cif'),ROOT/config['repair_reference'],out/'adduct_flex.pdbqt',out/'native_adduct_start.sdf',out/'native_adduct_bound.sdf',raw/'receptor_rigid.pdbqt',*raw.glob('*.map')]}
    save_json(out/'validation.json',manifest)
    return {'native':native_heavy,'reference':reference,'permutations':permutations,'ligand_indices':lig_indices,
        'anchors':anchors,'chiral':chiral,'amide_ids':amides,'start':Chem.RemoveHs(start),'sg':indices[('A',277,'SG')],'ce':indices[('B',278,'C6')]}


def analyze(config,out,manifest,context):
    raw=out/'raw';grid=GridTerms(raw);template=read_atoms(out/'adduct_flex.pdbqt');pose_rows=[];seed_rows=[]
    for seed in config['seeds']:
        parsed=PDBQTMolecule.from_file(str(raw/f'seed_{seed}.dlg'),is_dlg=True)
        mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0]);match=mol.GetSubstructMatch(context['native'],useChirality=True)
        if len(match)!=context['native'].GetNumAtoms():raise ValueError('Docked product graph differs from native')
        coordinates_all=[];map_scores=[];total_scores=list(map(float,parsed._pose_data['free_energies']))
        if len(total_scores)!=config['search']['runs_per_seed']:raise ValueError('Incomplete pose population')
        for i,conf in enumerate(mol.GetConformers()):
            xyz=conf.GetPositions()[list(match)]
            if not np.isfinite(xyz).all():raise ValueError('Nonfinite coordinates')
            if any(np.linalg.norm(xyz[a]-context['reference'][a])>.01 for a in context['anchors']):raise ValueError('Moved tether anchor')
            geometry=Chem.Mol(mol);Chem.AssignStereochemistryFrom3D(geometry,confId=conf.GetId(),replaceExistingTags=True)
            if any(geometry.GetAtomWithIdx(match[a]).GetProp('_CIPCode')!=expected for a,expected in context['chiral']):raise ValueError('Docked chirality inversion')
            for ids in context['amide_ids']:
                delta=(GetDihedralDeg(conf,*[match[j] for j in ids])-GetDihedralDeg(context['start'].GetConformer(),*ids)+180)%360-180
                if abs(delta)>1:raise ValueError('Docked amide geometry changed')
            a,b=context['sg'],context['ce'];startxyz=context['start'].GetConformer().GetPositions()
            if abs(np.linalg.norm(xyz[a]-xyz[b])-np.linalg.norm(startxyz[a]-startxyz[b]))>.03:raise ValueError('Covalent bond length changed')
            coordinates_all.append(xyz)
            atoms=[dict(a,xyz=pos) for a,pos in zip(template,parsed._positions[i])]
            energy=float(grid.terms(atoms[2:]).sum());map_scores.append(energy)
            pose_rows.append({'seed':seed,'pose_index':i+1,'total_score_kcal_mol':total_scores[i],
                'map_only_score_kcal_mol':energy,'ligand_rmsd_angstrom':symmetry_rmsd(xyz,context['reference'],context['permutations'],context['ligand_indices'])})
        for method,scores in [('original_total',total_scores),('receptor_map_only',map_scores)]:
            ranked,reps=rank_distinct_poses(coordinates_all,scores,context,config['evaluation']['distinct_pose_rmsd_angstrom'])
            metric=lambda i:symmetry_rmsd(coordinates_all[i],context['reference'],context['permutations'],context['ligand_indices'])
            top=metric(ranked[0]);best=min(metric(i) for i in reps[:config['evaluation']['top_poses']]);cutoff=config['evaluation']['rmsd_threshold_angstrom']
            pose_dir=out/'poses'/method;pose_dir.mkdir(parents=True,exist_ok=True)
            writer=Chem.SDWriter(str(pose_dir/f'seed_{seed}_top5.sdf'))
            for rank,index in enumerate(reps[:config['evaluation']['top_poses']],1):
                pose=Chem.Mol(context['native']);pose.RemoveAllConformers();conf=Chem.Conformer(pose.GetNumAtoms())
                for atom,position in enumerate(coordinates_all[index]):conf.SetAtomPosition(atom,position)
                pose.AddConformer(conf);pose.SetProp('_Name',f'{config["entry"]} {method} seed {seed} rank {rank}')
                pose.SetIntProp('source_pose_index',index+1);pose.SetDoubleProp('ligand_rmsd_angstrom',metric(index))
                pose.SetDoubleProp('ranking_score_kcal_mol',scores[index]);writer.write(pose)
            writer.close()
            seed_rows.append({'seed':seed,'method':method,'top1_rmsd_angstrom':top,'best_top5_rmsd_angstrom':best,'top1_passed':top<=cutoff,'top5_passed':best<=cutoff})
    write_csv(out/'pose_metrics.csv',pose_rows);write_csv(out/'seed_metrics.csv',seed_rows)
    outcomes={method:{'top1_successful_seeds':sum(r['top1_passed'] for r in seed_rows if r['method']==method),
        'top5_successful_seeds':sum(r['top5_passed'] for r in seed_rows if r['method']==method)} for method in ['original_total','receptor_map_only']}
    for result in outcomes.values():result['passed']=result['top5_successful_seeds']>=config['evaluation']['minimum_successful_seeds']
    manifest.update({'status':'complete','outcomes':outcomes,'seed_results':seed_rows})
    save_json(out/'validation.json',manifest);write_report(out,manifest);print(json.dumps({'results':str(out.relative_to(ROOT)),'outcomes':outcomes,'seeds':seed_rows},indent=2),flush=True)


def write_report(out,manifest):
    results=manifest['outcomes'];config=manifest['configuration'];prep=manifest['preparation']
    rows=list(csv.DictReader((out/'pose_metrics.csv').open()))
    sampled=[]
    for seed in config['seeds']:
        values=[float(r['ligand_rmsd_angstrom']) for r in rows if int(r['seed'])==seed]
        sampled.append({'seed':seed,'best_sampled_rmsd_angstrom':min(values),
            'poses_within_threshold':sum(v<=config['evaluation']['rmsd_threshold_angstrom'] for v in values)})
    manifest['sampling_summary']=sampled
    passed=results['receptor_map_only']['passed']
    manifest['replacement_status']='passed_this_external_pose_recovery_test' if passed else 'failed_external_pose_recovery_validation'
    manifest['validation_scope']='External inhibitor with template-repaired receptor; 2Q3Z repairs mean receptor information is shared with development'
    save_json(out/'validation.json',manifest)
    lines=['# External pose-ranking validation: 3S3J','',
        'The receptor-map-only score was tested on a different covalent inhibitor without changing score weights, seeds, search budget, RMSD threshold, or clustering. 3S3J was selected for its DON-derived thioether chemistry before examining docking outcomes.','',
        '**Primary requirement:** at least 4/5 seeds recover the native pose within 2 Å among the five highest-ranked distinct poses. Top-one recovery is an additional outcome.','',
        '| Method | Top-one recovery | Top-five recovery | Primary result |','| --- | ---: | ---: | --- |']
    for method,label in [('original_total','Original total score'),('receptor_map_only','Receptor maps only')]:
        r=results[method];lines.append(f"| {label} | {r['top1_successful_seeds']}/5 | {r['top5_successful_seeds']}/5 | {'Pass' if r['passed'] else 'Fail'} |")
    lines+=['','| Seed | Original best top-five RMSD (Å) | Map-only best top-five RMSD (Å) | Map-only result |',
        '| --- | ---: | ---: | --- |']
    for seed in config['seeds']:
        a=next(r for r in manifest['seed_results'] if r['seed']==seed and r['method']=='original_total')
        b=next(r for r in manifest['seed_results'] if r['seed']==seed and r['method']=='receptor_map_only')
        lines.append(f"| {seed} | {a['best_top5_rmsd_angstrom']:.5f} | {b['best_top5_rmsd_angstrom']:.5f} | {'Pass' if b['top5_passed'] else 'Fail'} |")
    lines+=['','## Input and execution checks','',
        f"All 250 searches completed. Native RMSD uses all {prep['ligand_heavy_atoms']} observed inhibitor heavy atoms in the fixed receptor frame with chemical-graph symmetry correction and no superposition. The starting conformer was independently embedded, approximately {prep['initial_rmsd_angstrom']:.2f} Å from native. Output chemistry, stereochemistry, anchors, covalent bond length, and fixed amide geometry were checked for every pose.",'',
        'The assembled product omits precursor leaving atoms (PHQ chloride, DON diazo nitrogens, and internal peptide OXT groups); the terminal leucine carboxylate is modeled at net −1 charge. All peptide/carbamate C–N bonds are rigidified. Atom identities and product chemistry are recorded in the manifest and mapping table.','',
        f"The receptor needed {prep['repaired_heavy_atoms']} missing sidechain atoms across {prep['repaired_residues']} residues. They were transferred from 2Q3Z using retained N/CA/CB attachment frames, then sampled in three-state rotamers against protein atoms only. No holdout ligand coordinates were used to select repair rotamers. All observed backbone coordinates were preserved; unresolved whole residues were not built.",'',
        'This is an external-ligand test with a template-repaired receptor, not fully independent receptor validation. The missing Arg317 sidechain is near the pocket, and its modeled rotamer is a material uncertainty. Waters/sulfates remain omitted and His335 remains HIP. It is one additional complex and does not establish general affinity ranking.','',
        '## Sampling check','',
        '| Seed | Best sampled RMSD (Å) | Sampled poses within 2 Å |','| --- | ---: | ---: |']
    for r in sampled:lines.append(f"| {r['seed']} | {r['best_sampled_rmsd_angstrom']:.5f} | {r['poses_within_threshold']} |")
    lines+=['','## Decision','']
    if passed:
        lines.append('Receptor-map-only reranking passes this external top-five test. It still omits intramolecular penalties and has not been validated as a general candidate-affinity score. Keep the defined scope and model assumptions when assessing transfer.')
    else:
        lines.append('Receptor-map-only reranking fails the predeclared external criterion and is not adopted for screening. The apparent gain on the development complex does not establish transferable pose recovery. The full sampling table distinguishes missed sampling from missed ranking; receptor-repair and fixed-geometry uncertainties remain explicit.')
    lines+=['','Both successful and unsuccessful preparation attempts remain recorded. No docking-score weights or acceptance thresholds were tuned to this result. No generated candidate was docked.','']
    (out/'report.md').write_text('\n'.join(lines))


def reanalyze(out):
    manifest=json.loads((out/'validation.json').read_text());config=manifest['configuration']
    for name,expected in manifest['input_sha256'].items():
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=expected:raise ValueError('Validation input changed: '+name)
    source=ROOT/'tools'/config['entry'];lines=(source/(config['entry']+'.pdb')).read_text().splitlines()
    block=gemmi.cif.read_file(str(source/(config['entry']+'.cif'))).sole_block()
    _,indices,chiral,amides,_,_=build_adduct(selected_atoms(lines,'B'),selected_atoms(lines,'A',True),block)
    native=Chem.RemoveHs(Chem.SDMolSupplier(str(out/'native_adduct_bound.sdf'),removeHs=False)[0])
    start=Chem.RemoveHs(Chem.SDMolSupplier(str(out/'native_adduct_start.sdf'),removeHs=False)[0])
    context={'native':native,'reference':native.GetConformer().GetPositions(),
        'permutations':np.array(native.GetSubstructMatches(native,uniquify=False,useChirality=True)),
        'ligand_indices':np.arange(config['expected_ligand_heavy_atoms']),
        'anchors':[indices[('A',277,n)] for n in ('CA','CB')],'chiral':chiral,
        'amide_ids':amides,'start':start,'sg':indices[('A',277,'SG')],'ce':indices[('B',278,'C6')]}
    manifest['analysis_script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    analyze(config,out,manifest,context)


def carboxylate_symmetry_check(out):
    manifest=json.loads((out/'validation.json').read_text());config=manifest['configuration']
    native=Chem.RemoveHs(Chem.SDMolSupplier(str(out/'native_adduct_bound.sdf'),removeHs=False)[0])
    mapping=list(csv.DictReader((out/'atom_mapping.csv').open()))
    indices={r['atom']:int(r['index']) for r in mapping if r['chain']=='B' and r['resno']=='281'}
    permutations=np.array(native.GetSubstructMatches(native,uniquify=False,useChirality=True))
    swapped=permutations.copy();swapped[:,[indices['O'],indices['OXT']]]=swapped[:,[indices['OXT'],indices['O']]]
    context={'permutations':np.vstack([permutations,swapped]),'ligand_indices':np.arange(config['expected_ligand_heavy_atoms'])}
    reference=native.GetConformer().GetPositions();metrics=list(csv.DictReader((out/'pose_metrics.csv').open()));results=[]
    for seed in config['seeds']:
        parsed=PDBQTMolecule.from_file(str(out/'raw'/f'seed_{seed}.dlg'),is_dlg=True)
        mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0]);match=mol.GetSubstructMatch(native,useChirality=True)
        poses=[c.GetPositions()[list(match)] for c in mol.GetConformers()]
        rmsd=lambda i:symmetry_rmsd(poses[i],reference,context['permutations'],context['ligand_indices'])
        rows=[r for r in metrics if int(r['seed'])==seed]
        for method,column in [('original_total','total_score_kcal_mol'),('receptor_map_only','map_only_score_kcal_mol')]:
            scores=[float(r[column]) for r in rows];ranked,reps=rank_distinct_poses(poses,scores,context,config['evaluation']['distinct_pose_rmsd_angstrom'])
            best=min(rmsd(i) for i in reps[:config['evaluation']['top_poses']])
            results.append({'seed':seed,'method':method,'top1_rmsd_angstrom':rmsd(ranked[0]),'best_top5_rmsd_angstrom':best,
                'top5_passed':best<=config['evaluation']['rmsd_threshold_angstrom'],'best_sampled_rmsd_angstrom':min(map(rmsd,range(len(poses))))})
    save_json(out/'carboxylate_symmetry_check.json',{'method':'Supplementary resonance-equivalent terminal carboxylate oxygen exchange, in both RMSD and distinct-pose clustering; primary frozen results retained',
        'source_manifest_sha256':hashlib.sha256((out/'validation.json').read_bytes()).hexdigest(),
        'results':results,'top5_successful_seeds':{method:sum(r['top5_passed'] for r in results if r['method']==method) for method in ['original_total','receptor_map_only']}})
    print('Carboxylate symmetry robustness:',{method:sum(r['top5_passed'] for r in results if r['method']==method) for method in ['original_total','receptor_map_only']})


def main():
    if len(sys.argv)==3 and sys.argv[1]=='--carboxylate-symmetry-check':
        carboxylate_symmetry_check((ROOT/sys.argv[2]).resolve());return
    if len(sys.argv)==3 and sys.argv[1]=='--analyze-only':
        reanalyze((ROOT/sys.argv[2]).resolve());return
    with (ROOT/'runs/validation.toml').open('rb') as handle:config=tomllib.load(handle)
    out=ROOT/config['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');(out/'raw').mkdir(parents=True)
    manifest={'status':'preparing','configuration':config,'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'hypothesis':'Receptor-map-only rescoring transfers to an external covalent TG2 inhibitor',
        'selection_reason':'3S3J has a different inhibitor with the same DON-derived thioether chemistry; 3S3S/3S3P have a different covalent product',
        'limitations':['External inhibitor test with missing sidechains repaired from development receptor 2Q3Z; not fully independent receptor validation',
            'Unresolved loops remain unmodeled; dry receptor with initial HIP His335 assumption',
            'Tests reranking of poses generated by the original search objective; no map-only search',
            'Single external complex does not establish generality or candidate affinity ranking'],
        'executions':[]}
    save_json(out/'validation.json',manifest)
    try:
        context=prepare(config,out,manifest);manifest['status']='docking';save_json(out/'validation.json',manifest)
        search=config['search']
        for seed in config['seeds']:
            print(f"{config['entry']} seed {seed}: {search['runs_per_seed']} searches",flush=True)
            prefix=out/'raw'/f'seed_{seed}'
            command=[str(ROOT/'tools/AutoDock-GPU/bin/autodock_gpu'),'--flexres',str(out/'adduct_flex.pdbqt'),
                '--ffile',str(out/'raw/receptor_rigid.maps.fld'),'--nrun',str(search['runs_per_seed']),
                '--nev',str(search['max_evaluations']),'--ngen',str(search['max_generations']),'--psize',str(search['population_size']),
                '--lsit',str(search['local_search_iterations']),'--heuristics','0','--autostop','0',
                '--seed',f'{seed},{seed+1000},{seed+2000}','--resnam',str(prefix)]
            execute(command,ROOT,prefix.with_suffix('.log'),timeout=1200)
            for p in prefix.parent.glob(prefix.name+'.*'):
                if p.suffix in ('.log','.dlg','.xml'):p.write_text(redact_paths(p.read_text()))
            manifest['executions'].append({'seed':seed,'exit_code':0,'command':redact_paths(' '.join(command))});save_json(out/'validation.json',manifest)
        analyze(config,out,manifest,context)
    except Exception as error:
        manifest.update({'status':'error','error':redact_paths(type(error).__name__+': '+str(error))});save_json(out/'validation.json',manifest)
        print(manifest['error'],flush=True);raise


if __name__=='__main__':main()
