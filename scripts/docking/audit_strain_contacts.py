"""Audit capped-adduct relaxation energies and original-pose receptor contacts."""
import argparse
import json
import math
import tomllib
from collections import defaultdict
from datetime import datetime,timezone
from pathlib import Path

import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from run_redocking import ROOT,save_json,symmetry_rmsd
from dock_candidates import sha,verify_hashes,context_for,receptor_data,grid_box,uniform_csv
from prepare_candidate_adducts import plain_smiles
from prepare_ligand_ensemble import amide_model,canonical_bits,force_candidate,core_rmsd
from report_shortlist_followup import comparison_context
from report_ensemble_docking import load_product,key,profile_record,serialize
from inspect_candidate_poses import receptor_context

TERMS=('Bond','Angle','StretchBend','Oop','Torsion','VdW','Ele')


def properties(mol):
    props=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant='MMFF94')
    if props is None:raise ValueError('Missing MMFF parameters')
    props.SetMMFFDielectricConstant(1.0);props.SetMMFFDielectricModel(1)
    return props


def energies(mol):
    props=properties(mol);total=float(AllChem.MMFFGetMoleculeForceField(mol,props).CalcEnergy());result={}
    for term in TERMS:
        for other in TERMS:getattr(props,'SetMMFF'+other+'Term')(other==term)
        result[term]=float(AllChem.MMFFGetMoleculeForceField(mol,props).CalcEnergy())
    if not math.isfinite(total) or abs(sum(result.values())-total)>1e-5:raise ValueError('MMFF energy decomposition does not close')
    return {'total':total,**result}


def bits_for(mol,model):
    conf=mol.GetConformer()
    return canonical_bits([int(abs(GetDihedralDeg(conf,*model['specs'][i]['indices']))>=90) for i in model['variable_spec_indices']],model)


def check_geometry(mol,context,model,expected,fixed,initial):
    heavy=Chem.RemoveHs(mol);Chem.AssignStereochemistryFrom3D(heavy,replaceExistingTags=True)
    if plain_smiles(heavy)!=plain_smiles(context['molecule']):raise ValueError('MMFF changed graph or true stereochemistry')
    if bits_for(heavy,model)!=tuple(expected):raise ValueError('MMFF changed the amide assignment orbit')
    angles=[GetDihedralDeg(heavy.GetConformer(),*s['indices']) for s in model['specs']]
    if any(min(abs(a),180-abs(a))>10 for a in angles):raise ValueError('Amide geometry outside the stated window')
    if any(abs(a)<170 for a,s in zip(angles,model['specs']) if not s['tertiary']):raise ValueError('Secondary amide became cis')
    xyz=heavy.GetConformer().GetPositions()
    error=float(np.max(np.linalg.norm(xyz[fixed]-initial[fixed],axis=1)))
    if error>1e-7:raise ValueError('Fixed atoms moved during relaxation')
    return {'fixed_atom_error_A':error,'amide_angles_degrees':angles,'assignment_orbit':list(bits_for(heavy,model))}


def relax(molecule,context,model,expected,settings,stage):
    heavy_count=context['n']+3
    mol=Chem.AddHs(Chem.RemoveHs(Chem.Mol(molecule)),addCoords=True) if stage=='hydrogens_only' else Chem.Mol(molecule)
    initial=mol.GetConformer().GetPositions()[:heavy_count].copy();props=properties(mol);force=AllChem.MMFFGetMoleculeForceField(mol,props)
    fixed=list(range(heavy_count)) if stage=='hydrogens_only' else [context['n'],context['n']+1]+([context['n']+2] if stage=='three_cap_atoms_fixed' else [])
    for i in fixed:force.AddFixedPoint(i)
    if stage!='hydrogens_only':
        for spec in model['specs']:
            angle=GetDihedralDeg(mol.GetConformer(),*spec['indices']);target=180. if abs(angle)>=90 else 0.
            force.MMFFAddTorsionConstraint(*spec['indices'],False,target-settings['amide_window_degrees'],target+settings['amide_window_degrees'],settings['amide_force_constant'])
    status=1
    for block in range(settings['minimization_blocks']):
        status=force.Minimize(maxIts=settings['max_iterations'],forceTol=1e-4,energyTol=1e-6)
        if status==0:break
    if status:raise ValueError('MMFF minimization did not converge: '+stage)
    checks=check_geometry(mol,context,model,expected,fixed,initial)
    return mol,{'stage':stage,'converged':True,'iteration_blocks':block+1,'fixed_atom_indices':fixed,
                'energy_kcal_mol':energies(mol),**checks}


def canonical_pose(context,xyz):
    mol=Chem.Mol(context['molecule']);mol.RemoveAllConformers();conf=Chem.Conformer(mol.GetNumAtoms())
    for i,p in enumerate(xyz):conf.SetAtomPosition(i,p)
    mol.AddConformer(conf);return mol


def export(writer,mol,metadata):
    copy=Chem.Mol(mol)
    for k,v in metadata.items():copy.SetProp(k,json.dumps(v) if isinstance(v,(dict,list)) else str(v))
    copy.SetProp('_Name',str(metadata['geometry_id']));writer.write(copy)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',default='runs/strain_contacts.toml');args=parser.parse_args()
    config_path=ROOT/args.config;settings=tomllib.loads(config_path.read_text());source=ROOT/settings['source_run'];state=json.loads((source/'experiment.json').read_text());analysis=json.loads((source/'analysis.json').read_text())
    if state['status']!='complete':raise ValueError('Expected completed, checked receptor sensitivity run')
    verify_hashes(state['input_sha256']);verify_hashes(analysis['input_sha256']);verify_hashes({str((source/p).relative_to(ROOT)):h for p,h in state['output_sha256'].items()})
    for e in state['executions']:verify_hashes({str((source/p).relative_to(ROOT)):h for p,h in e['raw_sha256'].items()})
    ensemble_path=ROOT/state['source_ensemble'];ensemble=json.loads(ensemble_path.read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text());sources={p['product_id']:p for p in followup['source_products']}
    out=ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out.mkdir(parents=True)
    inputs={str(p.relative_to(ROOT)):sha(p) for p in [config_path,source/'experiment.json',source/'analysis.json',ensemble_path,Path(__file__),ROOT/'scripts/docking/report_ensemble_docking.py',ROOT/'scripts/docking/prepare_ligand_ensemble.py',ROOT/'scripts/docking/inspect_candidate_poses.py']}
    inputs.update(state['input_sha256'])
    for e in state['executions']:inputs.update({str((source/p).relative_to(ROOT)):h for p,h in e['raw_sha256'].items()})
    audit={'status':'running','configuration':settings,'input_sha256':inputs,'rdkit_version':rdBase.rdkitVersion,
           'scope':'Four receptor-stable input panels (60 winners) plus two tip-sensitive input controls (30 winners); no new docking',
           'new_docking_performed':False,'records':[],'references':[],'failures':[],'products':[]}
    save_json(out/'audit.json',audit);contacts_rows=[];hbond_rows=[];reference_candidates=defaultdict(list)
    geometry_writer=Chem.SDWriter(str(out/'strain_geometries.sdf'));reference_writer=Chem.SDWriter(str(out/'reference_geometries.sdf'))
    plan=[{'canonical_product_id':m['canonical_product_id'],'member_id':m['member_id'],'seed':seed,'runs':state['configuration']['candidate_runs_per_seed']} for m in state['members'] for seed in state['configuration']['seeds']]
    for product in state['products']:
        canonical=product['product_id'];context=comparison_context(context_for(sources[canonical]));model=amide_model(context)
        selected_members=[m for m in state['members'] if m['canonical_product_id']==canonical];assignment_id=selected_members[0]['assignment_id']
        expected=next(a['bits'] for a in product['assignments'] if a['assignment_id']==assignment_id)
        stable=next(r['receptor_stable_input_panels'] for r in analysis['results'] if r['product_id']==canonical)
        audit['products'].append({'product_id':canonical,'aliases':product['aliases'],'amide_assignment_id':assignment_id,'expected_orbit':expected,'stable_panels':stable})
        for variant in state['variants']:
            if variant['native_status']!='passed':continue
            name=variant['variant_id'];prep=ROOT/variant['preparation_dir'];directory=source/'variants'/name
            recs,metrics,cached=load_product(directory,{'configuration':state['configuration'],'plan':plan},{'members':state['members']},product,context,receptor_data(prep),grid_box(prep));rich=receptor_context(prep)
            for member in selected_members:
                panel=member['member_id'].split('__')[-1];role='receptor_stable' if panel in stable else 'tip_sensitive_input_control'
                for seed in state['configuration']['seeds']:
                    record=min((r for r in recs if r['member_id']==member['member_id'] and r['seed']==seed),key=key)
                    pose_id=f'{canonical}__{panel}__{name}__seed_{seed}'
                    profile,contacts,hbs=profile_record(record,cached,rich)
                    row={'pose_id':pose_id,'product_id':canonical,'aliases':product['aliases'],'member_id':member['member_id'],'panel':panel,'variant_id':name,'role':role,'seed':seed,'pose_index':record['pose_index'],'docking_score_kcal_mol':record['score'],'contacts':profile,'relaxations':{}}
                    contacts_rows.extend(dict(pose_id=pose_id,product_id=canonical,panel=panel,variant_id=name,seed=seed,role=role,**c) for c in contacts)
                    hbond_rows.extend(dict(pose_id=pose_id,product_id=canonical,panel=panel,variant_id=name,seed=seed,role=role,**h) for h in hbs)
                    heavy=canonical_pose(context,record['xyz'])
                    try:
                        hmol,hdata=relax(heavy,context,model,expected,settings,'hydrogens_only');row['relaxations']['hydrogens_only']=hdata
                        export(geometry_writer,hmol,{'geometry_id':pose_id+'__hydrogens_only','pose_id':pose_id,'stage':'hydrogens_only','candidate_aliases':product['aliases']})
                        for stage in ('two_cap_atoms_fixed','three_cap_atoms_fixed'):
                            mol,data=relax(hmol,context,model,expected,settings,stage);row['relaxations'][stage]=data
                            xyz=Chem.RemoveHs(mol).GetConformer().GetPositions();data.update(ligand_fixed_frame_rmsd_A=symmetry_rmsd(xyz,record['xyz'],context['permutations'],context['ligand_indices']),
                                local_core_fitted_rmsd_A=core_rmsd(xyz,record['xyz'],product['fixed_core']),SG_movement_A=float(np.linalg.norm(xyz[context['n']+2]-record['xyz'][context['n']+2])))
                            export(geometry_writer,mol,{'geometry_id':pose_id+'__'+stage,'pose_id':pose_id,'stage':stage,'candidate_aliases':product['aliases']})
                            if stage=='two_cap_atoms_fixed':reference_candidates[canonical].append({'reference_id':pose_id+'__'+stage,'kind':'docked_pose_relaxed','energy_kcal_mol':data['energy_kcal_mol']})
                        row['strain_status']='complete'
                    except Exception as error:
                        row['strain_status']='held';row['strain_error']=str(error);audit['failures'].append({'pose_id':pose_id,'reason':str(error)})
                    audit['records'].append(row)
            save_json(out/'audit.json',audit);print('Audited '+canonical+' / '+name,flush=True)
        # Independent reference generation keeps the same chemical graph, amide orbit and two fixed cap anchors.
        candidates=[(m['member_id'],None,m) for m in ensemble['members'] if m['canonical_product_id']==canonical and m['assignment_id']==assignment_id]
        candidates += [('ETKDG_'+str(seed),seed,None) for seed in settings['reference_seeds']]
        for reference_id,seed,member in candidates:
            try:
                if seed is None:
                    ref=Chem.SDMolSupplier(str(ROOT/member['input_dir']/'adduct_start.sdf'))[0];match=ref.GetSubstructMatch(context['molecule'],useChirality=True)
                    if len(match)!=context['molecule'].GetNumAtoms():raise ValueError('Reference atom mapping failed')
                    heavy=canonical_pose(context,ref.GetConformer().GetPositions()[list(match)])
                else:
                    cfg={**ensemble['configuration'],'minimization_iterations':settings['max_iterations']}
                    assignment={'bits':expected};candidate,error=force_candidate(context,model,assignment,cfg,seed=seed)
                    if candidate is None:raise ValueError(error)
                    heavy=Chem.RemoveHs(candidate['molecule'])
                hmol,hdata=relax(heavy,context,model,expected,settings,'hydrogens_only');mol,data=relax(hmol,context,model,expected,settings,'two_cap_atoms_fixed')
                entry={'product_id':canonical,'reference_id':canonical+'__'+reference_id,'kind':'independent_ETKDG' if seed is not None else 'historical_preparation_relaxed','energy_kcal_mol':data['energy_kcal_mol'],'checks':data}
                audit['references'].append(entry);reference_candidates[canonical].append(entry)
                export(reference_writer,mol,{'geometry_id':entry['reference_id'],'product_id':canonical,'candidate_aliases':product['aliases']})
            except Exception as error:audit['failures'].append({'reference_id':canonical+'__'+reference_id,'reason':str(error)})
        print('Reference pool completed for '+canonical,flush=True);save_json(out/'audit.json',audit)
    geometry_writer.close();reference_writer.close()
    audit['sampled_reference_minima']={p:min(rows,key=lambda r:(r['energy_kcal_mol']['total'],r['reference_id'])) for p,rows in reference_candidates.items()}
    for row in audit['records']:
        if row['strain_status']!='complete':continue
        stages=row['relaxations'];pose=stages['hydrogens_only']['energy_kcal_mol'];local=stages['two_cap_atoms_fixed']['energy_kcal_mol'];cap3=stages['three_cap_atoms_fixed']['energy_kcal_mol'];ref=audit['sampled_reference_minima'][row['product_id']]['energy_kcal_mol']
        row.update(two_anchor_relaxation_penalty_kcal_mol=pose['total']-local['total'],three_cap_fixed_relaxation_penalty_kcal_mol=pose['total']-cap3['total'],
                   sampled_reference_penalty_kcal_mol=pose['total']-ref['total'],relaxed_local_minimum_excess_kcal_mol=local['total']-ref['total'],
                   penalty_term_components_kcal_mol={term:pose[term]-ref[term] for term in TERMS})
        if min(row['two_anchor_relaxation_penalty_kcal_mol'],row['three_cap_fixed_relaxation_penalty_kcal_mol'])<-.05:
            row['strain_status']='held';audit['failures'].append({'pose_id':row['pose_id'],'reason':'Relaxation increased unrestrained MMFF energy'})
    uniform_csv(out/'atom_contacts.csv',contacts_rows);uniform_csv(out/'hydrogen_bond_candidates.csv',hbond_rows)
    uniform_csv(out/'pose_audit.csv',serialize(audit['records']));uniform_csv(out/'reference_pool.csv',serialize(audit['references']))
    audit['status']='complete' if all(r['strain_status']=='complete' for r in audit['records']) else 'complete_with_strain_holds'
    audit['output_sha256']={str(p.relative_to(out)):sha(p) for p in out.iterdir() if p.is_file() and p.name!='audit.json'}
    save_json(out/'audit.json',audit);print(json.dumps({'output':str(out.relative_to(ROOT)),'status':audit['status'],'poses':len(audit['records']),'references':len(audit['references']),'rejections_or_holds':len(audit['failures'])}),flush=True)


if __name__=='__main__':main()
