"""Inspect saved candidate poses, atom-level repair contacts, and seed persistence."""
import argparse
import csv
import hashlib
import json
import os
import tempfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault('MPLCONFIGDIR', str(Path(tempfile.gettempdir())/'tg2scout-mpl'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import gemmi
from rdkit import Chem, RDConfig
from rdkit.Chem import ChemicalFeatures
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, save_json, symmetry_rmsd
from dock_candidates import context_for, uniform_csv
from analyze_ranking import read_atoms, element
from validate_ranking import selected_atoms, coordinates

FACTORY = ChemicalFeatures.BuildFeatureFactory(str(Path(RDConfig.RDDataDir)/'BaseFeatures.fdef'))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def angle_degrees(donor, hydrogen, acceptor):
    a, b = donor-hydrogen, acceptor-hydrogen
    denom = np.linalg.norm(a)*np.linalg.norm(b)
    return float(np.degrees(np.arccos(np.clip(np.dot(a,b)/denom,-1,1)))) if denom else 0.0


def hbond_geometry(donor, hydrogen, acceptor):
    da=float(np.linalg.norm(donor-acceptor));ha=float(np.linalg.norm(hydrogen-acceptor))
    angle=angle_degrees(donor,hydrogen,acceptor)
    return da <= 3.5 and ha <= 2.6 and angle >= 120, da, ha, angle


def atom_origin(atom, repaired, observed):
    key=(atom['residue'].replace(' ',''),atom['name'])
    if key in repaired:return 'template_repaired'
    if key not in observed:return 'untraced'
    return 'observed_position' if np.linalg.norm(atom['xyz']-observed[key]) <= .02 else 'modified_observed_position'


def receptor_context(preparation):
    atoms=read_atoms(preparation/'receptor_rigid.pdbqt')
    with (preparation/'repair_atoms.csv').open() as h:
        repaired={('A'+r['residue'],r['atom']) for r in csv.DictReader(h)}
    structure=gemmi.read_structure(str(ROOT/'tools/9BC2/9BC2.cif'))
    original=selected_atoms(structure.make_pdb_string().splitlines(),'A',True)
    observed={(l[21]+str(int(l[22:26])),l[12:16].strip()):coordinates(l) for l in original}
    heavy=[dict(a,origin=atom_origin(a,repaired,observed),element=element(a)) for a in atoms if element(a)!='H']
    donors=[]
    for h in [a for a in atoms if a['type']=='HD']:
        candidates=[a for a in heavy if a['element'] in ('N','O') and a['residue']==h['residue']]
        if not candidates:continue
        d=min(candidates,key=lambda a:np.linalg.norm(a['xyz']-h['xyz']))
        if np.linalg.norm(d['xyz']-h['xyz'])<=1.25:donors.append((d,h))
    acceptors=[a for a in heavy if a['type'] in ('OA','NA')]
    return {'heavy':heavy,'donors':donors,'acceptors':acceptors,
            'xyz':np.asarray([a['xyz'] for a in heavy]),
            'origin_counts':dict(Counter(a['origin'] for a in heavy))}


def feature_atoms(mol):
    result={'Donor':set(),'Acceptor':set()}
    for feature in FACTORY.GetFeaturesForMol(mol):
        if feature.GetFamily() in result:
            result[feature.GetFamily()].update(i for i in feature.GetAtomIds()
                                              if mol.GetAtomWithIdx(i).GetAtomicNum() in (7,8))
    return result


def inspect_one(product, context, seed, pose_index, parsed, reconstructed, match, receptor, template):
    n=context['n'];conf=list(reconstructed.GetConformers())[pose_index-1]
    xyz=conf.GetPositions()[list(match)]
    positions=parsed._positions[pose_index-1]
    if len(template)!=len(positions):raise ValueError('PDBQT atoms and docked coordinates disagree')
    serial_coords={a['serial']:pos for a,pos in zip(template,positions)}
    key=next(iter(parsed._pose_data['smiles_index_map']))
    flat=parsed._pose_data['smiles_index_map'][key]
    serial_by_smiles=dict(zip(flat[::2],flat[1::2]))
    serial_by_original={i:serial_by_smiles[match[i]+1] for i in range(len(match))}
    for i,serial in serial_by_original.items():
        if np.linalg.norm(serial_coords[serial]-xyz[i])>.01:
            raise ValueError('Raw polar-H coordinate mapping does not match heavy-atom reconstruction')
    features=feature_atoms(context['molecule'])
    contact_rows=[];hbonds=[]
    distances=np.linalg.norm(xyz[:n,None,:]-receptor['xyz'][None,:,:],axis=2)
    pt=Chem.GetPeriodicTable()
    for i,j in np.argwhere(distances<=4.0):
        atom=receptor['heavy'][j];element_l=context['molecule'].GetAtomWithIdx(int(i)).GetSymbol()
        overlap=pt.GetRvdw(pt.GetAtomicNumber(element_l))+pt.GetRvdw(pt.GetAtomicNumber(atom['element']))-distances[i,j]
        contact_rows.append({'ligand_atom_index':int(i),'ligand_element':element_l,
            'receptor_residue':atom['residue'].replace(' ',''),'receptor_resname':atom['resname'],
            'receptor_atom':atom['name'],'receptor_origin':atom['origin'],
            'distance_angstrom':float(distances[i,j]),'vdw_overlap_angstrom':float(overlap)})
    ligand_h=[(a,serial_coords[a['serial']]) for a in template if a['type']=='HD']
    for atom,pos in ligand_h:
        parent=min(range(n),key=lambda i:np.linalg.norm(xyz[i]-pos))
        if parent not in features['Donor'] or np.linalg.norm(xyz[parent]-pos)>1.25:continue
        for acceptor in receptor['acceptors']:
            ok,da,ha,angle=hbond_geometry(xyz[parent],pos,acceptor['xyz'])
            if ok:hbonds.append({'ligand_atom_index':parent,'direction':'ligand_donor',
                'receptor_residue':acceptor['residue'].replace(' ',''),'receptor_resname':acceptor['resname'],
                'receptor_atom':acceptor['name'],'receptor_origin':acceptor['origin'],
                'donor_acceptor_distance_angstrom':da,'hydrogen_acceptor_distance_angstrom':ha,'angle_degrees':angle})
    for donor,hydrogen in receptor['donors']:
        for i in features['Acceptor']:
            if i>=n:continue
            ok,da,ha,angle=hbond_geometry(donor['xyz'],hydrogen['xyz'],xyz[i])
            if ok:hbonds.append({'ligand_atom_index':i,'direction':'receptor_donor',
                'receptor_residue':donor['residue'].replace(' ',''),'receptor_resname':donor['resname'],
                'receptor_atom':donor['name'],'receptor_origin':donor['origin'],
                'donor_acceptor_distance_angstrom':da,'hydrogen_acceptor_distance_angstrom':ha,'angle_degrees':angle})
    repaired_contacts=[r for r in contact_rows if r['receptor_origin']=='template_repaired']
    modified_contacts=[r for r in contact_rows if r['receptor_origin']=='modified_observed_position']
    summary={'seed':seed,'pose_index':pose_index,'score_kcal_mol':float(parsed._pose_data['free_energies'][pose_index-1]),
             'contacted_ligand_atom_fraction_4A':float(np.mean(distances.min(axis=1)<=4.0)),
             'contact_residues_4A':sorted({r['receptor_residue'] for r in contact_rows}),
             'template_repaired_contact_atoms':sorted({r['receptor_residue']+':'+r['receptor_atom'] for r in repaired_contacts}),
             'modified_observed_contact_atoms':sorted({r['receptor_residue']+':'+r['receptor_atom'] for r in modified_contacts}),
             'template_repaired_contact_pairs':len(repaired_contacts),
             'observed_position_hbonds':sum(r['receptor_origin']=='observed_position' for r in hbonds),
             'template_repaired_hbonds':sum(r['receptor_origin']=='template_repaired' for r in hbonds),
             'modified_observed_hbonds':sum(r['receptor_origin']=='modified_observed_position' for r in hbonds),
             'max_vdw_overlap_angstrom_including_Cys277':max([r['vdw_overlap_angstrom'] for r in contact_rows],default=0),
             'severe_overlap_pairs_including_Cys277':sum(r['vdw_overlap_angstrom']>1.0 for r in contact_rows)}
    return summary,contact_rows,hbonds,xyz


def plot_pose(context,xyz,receptor,title,hbonds,contacts,destination,pdf):
    # Orthographic views retain the receptor coordinate frame. All coordinates
    # are translated together solely to place the protein anchor at the origin.
    center=context['initial'][context['n']]
    local=[a for a in receptor['heavy'] if np.min(np.linalg.norm(xyz[:context['n']]-a['xyz'],axis=1))<=5.0]
    fig,axes=plt.subplots(1,3,figsize=(16,6))
    colors={'C':'#168b86','N':'#2f5dd0','O':'#d52f34','S':'#c69b11','F':'#35a252','Br':'#884c29'}
    for ax,(x,y) in zip(axes,[(0,1),(0,2),(1,2)]):
        for i,a in enumerate(local):
            for b in local[:i]:
                if a['residue']!=b['residue']:continue
                d=np.linalg.norm(a['xyz']-b['xyz'])
                if d<=1.85:
                    color='#d67b23' if 'template_repaired' in (a['origin'],b['origin']) else '#b8bec3'
                    ax.plot([a['xyz'][x]-center[x],b['xyz'][x]-center[x]],
                            [a['xyz'][y]-center[y],b['xyz'][y]-center[y]],color=color,lw=.7,zorder=1)
        for atom in local:
            if atom['origin']=='template_repaired':
                ax.scatter(atom['xyz'][x]-center[x],atom['xyz'][y]-center[y],s=10,c='#d67b23',zorder=2)
        for bond in context['molecule'].GetBonds():
            i,j=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
            ax.plot(xyz[[i,j],x]-center[x],xyz[[i,j],y]-center[y],color='#167a75',lw=2,zorder=3)
        for i,atom in enumerate(context['molecule'].GetAtoms()):
            color=colors.get(atom.GetSymbol(),'#168b86') if i<context['n'] else '#ae922a'
            ax.scatter(xyz[i,x]-center[x],xyz[i,y]-center[y],s=20,c=color,zorder=4)
            if atom.GetSymbol() in ('O','N') and i<context['n']:
                ax.annotate(f'{atom.GetSymbol()}{i}',(xyz[i,x]-center[x],xyz[i,y]-center[y]),fontsize=6,xytext=(2,2),textcoords='offset points')
        residues=defaultdict(list)
        for a in local:residues[a['resname']+' '+a['residue'].replace(' ','')].append(a)
        for label,atoms in residues.items():
            if min(np.min(np.linalg.norm(xyz[:context['n']]-a['xyz'],axis=1)) for a in atoms)>4:continue
            pos=np.mean([a['xyz'] for a in atoms],axis=0)
            ax.annotate(label,(pos[x]-center[x],pos[y]-center[y]),fontsize=6,color='#656971',alpha=.9)
        for h in hbonds:
            a=next(a for a in receptor['heavy'] if a['residue'].replace(' ','')==h['receptor_residue'] and a['name']==h['receptor_atom'])
            i=h['ligand_atom_index']
            ax.plot([xyz[i,x]-center[x],a['xyz'][x]-center[x]],[xyz[i,y]-center[y],a['xyz'][y]-center[y]],'--',color='#345ecb',lw=1,zorder=2)
        ax.set_aspect('equal',adjustable='datalim');ax.set_xlabel('XYZ'[x]+' offset from Cys277 CA (Å)');ax.set_ylabel('XYZ'[y]+' (Å)')
        ax.grid(alpha=.12)
    fig.suptitle(title,fontsize=11)
    fig.text(.5,.01,'Teal: adduct; gold: cysteine cap; grey: receptor; orange: rebuilt atoms; dashed blue: geometric H-bond candidates.\n'
             'Orthographic projections can overlap atoms at different depths; distances and angles are measured in 3D.',ha='center',fontsize=8)
    fig.tight_layout(rect=(0,.07,1,.93));pdf.savefig(fig)
    fig.savefig(destination,dpi=130);plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',default='runs/2026-12-12_03-20-53.983620Z/docking/2026-12-18_02-29-24.736389Z')
    args=parser.parse_args();run=ROOT/args.run
    state=json.loads((run/'docking.json').read_text())
    if state['status']!='complete':raise ValueError('Docking run is incomplete')
    for p,h in state['input_sha256'].items():
        if sha(ROOT/p)!=h:raise ValueError('Docking input changed: '+p)
    for p,h in state['output_sha256'].items():
        if sha(run/p)!=h:raise ValueError('Docking output changed: '+p)
    prep=ROOT/state['configuration']['reference_preparation'];receptor=receptor_context(prep)
    stamp=datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out=run/'inspection'/stamp
    (out/'views').mkdir(parents=True);(out/'representatives').mkdir()
    with (run.parent.parent/'screening_candidates.csv').open() as h:parents={int(r['candidate_index']):r for r in csv.DictReader(h)}
    all_poses=[];all_contacts=[];all_hbonds=[];product_rows=[];cluster_rows=[]
    with PdfPages(out/'pose_inspection.pdf') as pdf:
      for product in state['products']:
        result=next(r for r in state['product_results'] if r['product_id']==product['product_id'])
        context=context_for(product);template=read_atoms(ROOT/product['input_dir']/'adduct_flex.pdbqt')
        competing=any(a['candidate_index'] in (30,48,55) for a in product['aliases'])
        clusters=result['clusters'] if competing else result['clusters'][:1]
        representative_keys={(c['representative_seed'],c['representative_pose_index']):c for c in clusters}
        with (run/product['product_id']/'pose_metrics.csv').open() as h:metrics=list(csv.DictReader(h))
        top1={(int(r['seed']),int(r['pose_index'])) for r in metrics if r['within_seed_distinct_rank']=='1'}
        wanted=top1|set(representative_keys);profiles={}
        for seed in state['configuration']['seeds']:
          parsed=PDBQTMolecule.from_file(str(run/product['product_id']/'raw'/f'seed_{seed}.dlg'),is_dlg=True)
          mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0]);match=mol.GetSubstructMatch(context['molecule'],useChirality=True)
          for pose_index in sorted(i for s,i in wanted if s==seed):
            data,contacts,hbonds,xyz=inspect_one(product,context,seed,pose_index,parsed,mol,match,receptor,template)
            pose_id=f"{product['product_id']}__seed_{seed}_pose_{pose_index}"
            data.update(product_id=product['product_id'],pose_id=pose_id,is_seed_top1=(seed,pose_index) in top1,
                        cluster_representative=representative_keys.get((seed,pose_index),{}).get('cluster',''))
            profiles[(seed,pose_index)]=(data,contacts,hbonds,xyz);all_poses.append(data)
            all_contacts.extend(dict(pose_id=pose_id,**c) for c in contacts);all_hbonds.extend(dict(pose_id=pose_id,**h) for h in hbonds)
            if (seed,pose_index) in representative_keys:
                c=representative_keys[(seed,pose_index)];label=f"{product['product_id']} cluster {c['cluster']} | score {data['score_kcal_mol']:.2f} | top1/top5 seeds {c['seed_support_top1']}/5, {c['seed_support_top5']}/5"
                plot_pose(context,xyz,receptor,label,hbonds,contacts,out/'views'/f'{pose_id}.png',pdf)
                pose=Chem.Mol(context['molecule']);pose.RemoveAllConformers();conf=Chem.Conformer(pose.GetNumAtoms())
                for i,p in enumerate(xyz):conf.SetAtomPosition(i,p)
                pose.AddConformer(conf);pose.SetProp('_Name',pose_id);pose.SetProp('candidate_aliases',json.dumps(product['aliases']))
                writer=Chem.SDWriter(str(out/'representatives'/f'{pose_id}.sdf'));writer.write(pose);writer.close()
                cluster_rows.append(dict(product_id=product['product_id'],pose_id=pose_id,**c,
                    template_repaired_contact_atoms=data['template_repaired_contact_atoms'],
                    modified_observed_contact_atoms=data['modified_observed_contact_atoms'],
                    observed_hbonds=data['observed_position_hbonds'],repaired_hbonds=data['template_repaired_hbonds']))
        persisted=defaultdict(set);repair_seeds=set();modified_seeds=set()
        for key,(data,contacts,hbonds,xyz) in profiles.items():
            if key not in top1:continue
            if data['template_repaired_contact_atoms']:repair_seeds.add(key[0])
            if data['modified_observed_contact_atoms']:modified_seeds.add(key[0])
            for h in hbonds:
                signature=(h['ligand_atom_index'],h['direction'],h['receptor_residue'],h['receptor_atom'],h['receptor_origin'])
                persisted[signature].add(key[0])
        persistent=[{'ligand_atom_index':k[0],'direction':k[1],'receptor_residue':k[2],'receptor_atom':k[3],
                     'receptor_origin':k[4],'seed_support':len(v)} for k,v in persisted.items() if len(v)>=4]
        best_key=(result['clusters'][0]['representative_seed'],result['clusters'][0]['representative_pose_index'])
        best=profiles[best_key][0];parent=parents[product['aliases'][0]['candidate_index']]
        product_rows.append({'product_id':product['product_id'],'aliases':product['aliases'],
             'parent_MW':float(parent['molecular_weight']),'parent_clogp':float(parent['clogp']),
             'parent_rotatable_bonds':int(parent['rotatable_bonds']),
             'best_score_kcal_mol':result['best_score_kcal_mol'],
             'best_cluster_top1_seeds':result['clusters'][0]['seed_support_top1'],
             'best_cluster_top5_seeds':result['clusters'][0]['seed_support_top5'],
             'top1_seeds_contacting_rebuilt_atoms':len(repair_seeds),'top1_seeds_contacting_modified_observed_atoms':len(modified_seeds),
             'persistent_top1_hbonds':persistent,'persistent_observed_position_hbonds':sum(h['receptor_origin']=='observed_position' for h in persistent),
             'persistent_repaired_hbonds':sum(h['receptor_origin']=='template_repaired' for h in persistent),
             'best_pose':best,'competing_clusters_inspected':len(clusters)})
        print(f"Inspected {product['product_id']}: {len(wanted)} poses, {len(clusters)} cluster representatives",flush=True)
    for name,rows in [('pose_inspection.csv',all_poses),('contacts.csv',all_contacts),('hydrogen_bond_candidates.csv',all_hbonds),
                      ('product_inspection.csv',product_rows),('cluster_inspection.csv',cluster_rows)]:
        uniform_csv(out/name,[{k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in r.items()} for r in rows])
    raw_paths=[run/p['product_id']/'raw'/f'seed_{s}.dlg' for p in state['products'] for s in state['configuration']['seeds']]
    inputs={str(p.relative_to(ROOT)):sha(p) for p in [run/'docking.json',prep/'receptor_rigid.pdbqt',prep/'repair_atoms.csv',
              ROOT/'tools/9BC2/9BC2.cif',run.parent.parent/'screening_candidates.csv',Path(__file__),*raw_paths]}
    summary={'status':'complete','docking_run':str(run.relative_to(ROOT)), 'input_sha256':inputs,
             'pose_count':len(all_poses),'cluster_representatives':len(cluster_rows),'receptor_atom_origin_counts':receptor['origin_counts'],
             'methods':{'heavy_contact_cutoff_A':4.0,'hbond_DA_max_A':3.5,'hbond_HA_max_A':2.6,'hbond_min_angle_deg':120,
                 'coordinate_match_tolerance_A':.02,'persistent_min_top1_seeds':4,
                 'covalent_cap':'Excluded from noncovalent contacts; receptor Cys277 backbone included',
                 'hydrogens':'Actual docked polar hydrogen coordinates and prepared receptor HD atoms',
                 'acceptors':'RDKit BaseFeatures N/O for ligand; Meeko OA/NA for receptor',
                 'meaning':'Geometric contact candidates, not measured bonding energies or pKa validation'},
             'sources':{'features':'https://github.com/rdkit/rdkit/blob/master/Data/BaseFeatures.fdef',
                        'geometry_background':'https://github.com/pharmai/plip/blob/master/DOCUMENTATION.md'},
             'new_docking_performed':False,'products':product_rows,'clusters':cluster_rows,'poses':all_poses,
             'output_sha256':{str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file()}}
    save_json(out/'inspection.json',summary)
    print(json.dumps({'output':str(out.relative_to(ROOT)),'poses':len(all_poses),'representatives':len(cluster_rows),
                      'receptor_atom_origins':receptor['origin_counts']}),flush=True)


if __name__=='__main__':main()
