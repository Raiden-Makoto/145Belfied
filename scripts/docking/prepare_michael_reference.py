"""Prepare the published 9BC2 TG2 Michael adduct from its authoritative mmCIF."""
import hashlib
import json
import sys
from pathlib import Path

import gemmi
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem,rdMolAlign
from rdkit.Chem.rdMolTransforms import SetDihedralDeg,GetDihedralDeg

from run_redocking import ROOT,save_json,write_csv,redact_paths
from validate_ranking import selected_atoms,repair_protein,execute
from peptide_geometry import rotatable_amides
from meeko import PDBQTMolecule,RDKitMolCreate


def pdb_atom(serial,name,resname,chain,resno,xyz,element):
    return f'ATOM  {serial:5d} {name:>4} {resname:>3} {chain}{resno:4d}    '+''.join(f'{v:8.3f}' for v in xyz)+'  1.00 20.00          '+f'{element:>2}  '


def main():
    folder=ROOT/'tools/9BC2';out=folder/'redocking';raw=out/'raw';raw.mkdir(parents=True,exist_ok=True);grids=out/'grids';grids.mkdir(exist_ok=True)
    save_json(out/'preparation.json',{'ready':False,'target':'9BC2','status':'preparing'})
    cif=folder/'9BC2.cif';block=gemmi.cif.read_file(str(cif)).sole_block();structure=gemmi.make_structure_from_block(block)
    # Use Gemmi's conversion only for standard protein residue records. The
    # five-character A1ALE component is handled directly from mmCIF below.
    converted=structure.make_pdb_string().splitlines()
    protein=selected_atoms(converted,'A',True)
    # Use a residue-identity-matched observed donor. 2Q3Z has a documented
    # Gly224 sequence conflict, so Val224 is taken from 3S3J instead.
    donors={entry:(ROOT/f'tools/{entry}/{entry}.pdb').read_text().splitlines() for entry in ['2Q3Z','3S3J']}
    missing={}
    for row in block.find('_pdbx_unobs_or_zero_occ_atoms.',['auth_asym_id','auth_seq_id','auth_atom_id']):
        if row[0]=='A':missing.setdefault(int(row[1]),set()).add(row[2])
    combined=[];sources={}
    for resno,names in missing.items():
        observed=[line for line in protein if int(line[22:26])==resno]
        if not observed:continue
        resname=observed[0][17:20]
        for entry,lines in donors.items():
            candidate=[line for line in lines if line.startswith('ATOM  ') and line[21]=='A' and int(line[22:26])==resno and line[17:20]==resname and line[16] in (' ','A')]
            if names<={line[12:16].strip() for line in candidate}:
                combined.extend(candidate);sources[resno]=entry;break
        else:raise ValueError(f'No identity-matched complete repair donor for residue {resno}')
    (raw/'repair_donor.pdb').write_text('\n'.join(combined)+'\nEND\n')
    repaired,audit=repair_protein(protein,combined,block)
    for row in audit:row['source']=sources[row['residue']]
    write_csv(out/'repair_atoms.csv',audit)
    rows=[]
    for chain in structure[0]:
        if chain.name!='E':continue
        for residue in chain:
            for atom in residue:
                if atom.element.name in ('H','D'):continue
                rows.append({'chain':'E','resno':residue.seqid.num,'resname':residue.name,'atom_name':atom.name,
                    'element':atom.element.name,'xyz':np.array([atom.pos.x,atom.pos.y,atom.pos.z])})
    if len(rows)!=50:raise ValueError('Unexpected 9BC2 inhibitor atom count')
    anchors=[]
    for name in ['CA','CB','SG']:
        line=next(l for l in protein if int(l[22:26])==277 and l[12:16].strip()==name)
        anchors.append({'chain':'A','resno':277,'resname':'CYS','atom_name':name,'element':line[76:78].strip(),
            'xyz':np.array([float(line[i:i+8]) for i in (30,38,46)])})
    atoms=rows+anchors;index={(r['chain'],r['resno'],r['atom_name']):i for i,r in enumerate(atoms)}
    mol=Chem.RWMol()
    for row in atoms:mol.AddAtom(Chem.Atom(row['element']))
    bond_types={'sing':Chem.BondType.SINGLE,'doub':Chem.BondType.DOUBLE,'trip':Chem.BondType.TRIPLE,'arom':Chem.BondType.AROMATIC}
    dictionary=list(block.find('_chem_comp_bond.',['comp_id','atom_id_1','atom_id_2','value_order']))
    for resno in range(1,8):
        component=next(r['resname'] for r in rows if r['resno']==resno)
        for row in dictionary:
            if row[0]!=component:continue
            a=index.get(('E',resno,row[1]));b=index.get(('E',resno,row[2]))
            if a is not None and b is not None:mol.AddBond(a,b,bond_types[row[3].lower()])
    for resno in range(1,7):mol.AddBond(index[('E',resno,'C')],index[('E',resno+1,'N')],Chem.BondType.SINGLE)
    for a,b in [('CA','CB'),('CB','SG')]:mol.AddBond(index[('A',277,a)],index[('A',277,b)],Chem.BondType.SINGLE)
    mol.AddBond(index[('A',277,'SG')],index[('E',3,'CD')],Chem.BondType.SINGLE)
    native=mol.GetMol();conf=Chem.Conformer(len(atoms))
    for i,row in enumerate(atoms):conf.SetAtomPosition(i,row['xyz'])
    native.AddConformer(conf);Chem.SanitizeMol(native);Chem.AssignStereochemistryFrom3D(native)
    if Chem.GetFormalCharge(native)!=0 or len(Chem.GetMolFrags(native))!=1:raise ValueError('Incorrect Michael adduct charge/connectivity')
    chiral=Chem.FindMolChiralCenters(native,includeUnassigned=True)
    if any(code=='?' for _,code in chiral):raise ValueError('Unassigned deposited product stereochemistry')
    if index[('E',3,'CD')] not in [i for i,code in chiral]:raise ValueError('Michael-adduct stereocenter not assigned')
    native=Chem.AddHs(native,addCoords=True)
    writer=Chem.SDWriter(str(out/'native_adduct_bound.sdf'));writer.write(native);writer.close()
    write_csv(out/'native_atom_mapping.csv',[{'rdkit_index':i,'sdf_atom_number':i+1,'chain':r['chain'],'resno':r['resno'],
        'resname':r['resname'],'atom_name':r['atom_name'],'role':'ligand' if i<50 else 'cysteine_anchor'} for i,r in enumerate(atoms)])
    amides=[]
    for resno in range(1,6):amides.append([index[('E',resno,'CH3' if resno==1 else 'CA')],index[('E',resno,'C')],index[('E',resno+1,'N')],index[('E',resno+1,'CA')]])
    start=Chem.Mol(native);start.RemoveAllConformers();parameters=AllChem.ETKDGv3();parameters.randomSeed=11;parameters.useRandomCoords=True
    if AllChem.EmbedMolecule(start,parameters)!=0:raise ValueError('Independent embedding failed')
    for ids in amides:SetDihedralDeg(start.GetConformer(),*ids,180)
    anchor_ids=[index[('A',277,n)] for n in ['CA','CB']]
    rdMolAlign.AlignMol(start,native,atomMap=[(i,i) for i in anchor_ids])
    for i in anchor_ids:start.GetConformer().SetAtomPosition(i,native.GetConformer().GetAtomPosition(i))
    props=AllChem.MMFFGetMoleculeProperties(start);force=AllChem.MMFFGetMoleculeForceField(start,props)
    for i in anchor_ids:force.AddFixedPoint(i)
    for ids in amides:force.MMFFAddTorsionConstraint(*ids,False,170,190,100)
    if force.Minimize(maxIts=3000)!=0:raise ValueError('Independent conformer minimization failed')
    start.SetProp('_Name','9BC2 independent ETKDG/MMFF Michael-product conformer; observed protein anchors only')
    writer=Chem.SDWriter(str(out/'native_adduct_start.sdf'));writer.write(start);writer.close()
    initial=float(np.sqrt(np.mean(np.sum((start.GetConformer().GetPositions()[:50]-native.GetConformer().GetPositions()[:50])**2,axis=1))))
    initial_records=[l for l in converted if l.startswith(('CRYST1','SSBOND'))]
    (raw/'protein_input.pdb').write_text('\n'.join(initial_records+repaired+['TER','END'])+'\n')
    # This PDB is a box-envelope helper; chemical identities stay in SDF/mmCIF.
    (raw/'inhibitor_envelope.pdb').write_text('\n'.join(pdb_atom(i+1,r['atom_name'],'LIG','E',r['resno'],r['xyz'],r['element']) for i,r in enumerate(rows))+'\nEND\n')
    execute(['mmtbx.reduce2','protein_input.pdb','approach=add','add_flip_movers=True','output.filename=protein_H.pdb','overwrite=True'],raw,raw/'reduce.log')
    execute(['mk_prepare_receptor.py','-i','protein_H.pdb','-o','receptor','-p','-g','-j','-f','A:277','--set_template','A:277=CYS,A:335=HIP',
        '--box_enveloping','inhibitor_envelope.pdb','--padding','8.0'],raw,raw/'receptor.log')
    execute(['mk_prepare_ligand.py','-i',str(out/'native_adduct_start.sdf'),'--receptor','protein_H.pdb','--rec_residue','A:CYS:277',
        '--tether_smarts','[#6]-[#6]-[#16]-[#6]-[#6]-[#6](=[#8])','--tether_smarts_indices','1','2',
        '--rigidify_bonds_smarts','[#6](=[#8])-[#7]','--rigidify_bonds_indices','1','3','-o',str(out/'adduct_flex.pdbqt')],raw,raw/'ligand.log')
    if rotatable_amides(out/'adduct_flex.pdbqt'):raise ValueError('Rotatable amides in Michael-adduct input')
    recovered=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(out/'adduct_flex.pdbqt')),keep_flexres=True)[0])
    if Chem.MolToSmiles(recovered)!=Chem.MolToSmiles(Chem.RemoveHs(native)):raise ValueError('Preparation changed Michael-product chemistry')
    import shutil
    for name in ['protein_H.pdb','receptor_rigid.pdbqt']:shutil.copyfile(raw/name,out/name)
    for name in ['receptor_rigid.pdbqt','receptor_rigid.gpf','boron-silicon-atom_par.dat']:
        if (raw/name).exists():shutil.copyfile(raw/name,grids/name)
    execute(['autogrid4','-p','receptor_rigid.gpf','-l','autogrid.glg'],grids,raw/'grid.log')
    preparation={'ready':True,'target':'9BC2','readiness_scope':'Michael-class native benchmark inputs only',
        'redocking_performed':False,'adduct':{'ligand_heavy_atoms':50,'heavy_atoms':53,'formal_charge':0,
            'link':'CYS A277 SG--A1ALE E3 CD','product':'Deposited saturated Michael thioether; full five-character CCD identity preserved',
            'chiral_centers':[{'index':i,'CIP':code,'source':'deposited product coordinates'} for i,code in chiral]},
        'initial_ligand_rmsd_angstrom':initial,'repaired_heavy_atoms':len(audit),'repaired_residues':len(set(r['residue'] for r in audit)),'repair_sources':sources,
        'source_sha256':hashlib.sha256(cif.read_bytes()).hexdigest(),
        'protonation_model':{'His335':'HIP','waters_and_sulfates':'excluded','unresolved_loops':'not built',
            'missing_sidechains':'Identity-matched 2Q3Z/3S3J local attachment frames; protein-only rotamers; observed heavy coordinates retained during repair'},
        'geometry_checks':{'chemical_graph_roundtrip':True,'all_amides_rigid':True,'observed_protein_backbone_preserved_during_repair':True,
            'independent_start_trans_amides':[GetDihedralDeg(start.GetConformer(),*ids) for ids in amides]},
        'reference':'https://doi.org/10.1073/pnas.2407066121'}
    save_json(out/'preparation.json',preparation)
    print(json.dumps(preparation,indent=2),flush=True)
    # Remove the non-authoritative full conversion; it cannot represent A1ALE correctly.
    legacy=folder/'9BC2.derived.pdb'
    if legacy.exists():legacy.unlink()


if __name__=='__main__':main()
