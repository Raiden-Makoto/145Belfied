"""Bounded refinement of the 53 stereo-01 packing family, with no H-bond forces."""
import argparse,json,tomllib
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem.rdMolTransforms import GetAngleDeg,GetDihedralDeg
from run_redocking import ROOT,save_json,symmetry_rmsd,analysis_context
from dock_candidates import sha,verify_hashes,context_for,grid_box,uniform_csv
from prepare_candidate_adducts import plain_smiles
from prepare_ligand_ensemble import amide_model
from report_shortlist_followup import comparison_context
from audit_strain_contacts import energies,canonical_pose,bits_for,export
from report_ensemble_docking import serialize
from inspect_candidate_poses import receptor_context,hbond_geometry,feature_atoms
from refine_core02 import hydrogen_start,build_field,refine as refine_native


def load_sources(settings):
    audit_dir=ROOT/settings['source_audit'];audit=json.loads((audit_dir/'audit.json').read_text());report=json.loads((audit_dir/'report.json').read_text())
    for data in (audit,report):
        verify_hashes(data['input_sha256']);verify_hashes({str((audit_dir/p).relative_to(ROOT)):h for p,h in data['output_sha256'].items()})
    if settings['product_id']!='candidate_053_site_01_stereo_01' or settings['panel']!='core_01':raise ValueError('Expected the checked 53 stereo01 core01 family')
    if settings['arms']!=['position_only','pocket_no_contact'] or any(k.startswith('contact_') for k in settings):raise ValueError('No H-bond force settings or steered arms allowed')
    source=ROOT/audit['configuration']['source_run'];state=json.loads((source/'experiment.json').read_text())
    verify_hashes(state['input_sha256']);verify_hashes({str((source/p).relative_to(ROOT)):h for p,h in state['output_sha256'].items()})
    if len(state['variants'])!=3 or any(v['native_status']!='passed' for v in state['variants']):raise ValueError('Native-qualified three-receptor panel required')
    ensemble=json.loads((ROOT/state['source_ensemble']).read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text());product=next(p for p in followup['source_products'] if p['product_id']==settings['product_id'])
    context=comparison_context(context_for(product));context.update(beta=product['site_atom_indices'][0],alpha=product['site_atom_indices'][1])
    references={};reference_files=[]
    for name,panel in [('core01','core_01'),('shared_pooled','pooled')]:
        file=source/'poses'/f"{product['product_id']}__baseline__{panel}.sdf";reference_files.append(file)
        mol=min(Chem.SDMolSupplier(str(file)),key=lambda m:(float(m.GetProp('score')),int(m.GetProp('seed')),m.GetProp('member_id'),int(m.GetProp('pose_index'))))
        references[name]=mol.GetConformer().GetPositions()
    return audit,report,source,state,product,context,references,reference_files


def contact_profile(mol,context,receptor):
    xyz=mol.GetConformer().GetPositions();n=context['n'];distances=np.linalg.norm(xyz[:n,None,:]-receptor['xyz'][None,:,:],axis=2)
    near=[a for a,hit in zip(receptor['heavy'],np.any(distances<=4.,axis=0)) if hit]
    result={'contacted_ligand_atom_fraction_4A':float(np.mean(distances.min(axis=1)<=4.)),
        'contact_residues_4A':sorted({a['residue'].replace(' ','') for a in near}),
        'template_repaired_contact_atoms':sorted({a['residue'].replace(' ','')+':'+a['name'] for a in near if a['origin']=='template_repaired'}),
        'modified_observed_contact_atoms':sorted({a['residue'].replace(' ','')+':'+a['name'] for a in near if a['origin']=='modified_observed_position'})}
    features=feature_atoms(context['molecule']);hbonds=[]
    def add(index,direction,atom,donor,hydrogen,acceptor):
        ok,da,ha,angle=hbond_geometry(donor,hydrogen,acceptor)
        if ok:hbonds.append({'ligand_atom_index':int(index),'direction':direction,'receptor_residue':atom['residue'].replace(' ',''),
            'receptor_atom':atom['name'],'receptor_origin':atom['origin'],'DA_A':da,'HA_A':ha,'DHA_degrees':angle})
    for i in features['Donor']:
        if i>=n:continue
        for h in mol.GetAtomWithIdx(i).GetNeighbors():
            if h.GetAtomicNum()==1:
                for a in receptor['acceptors']:add(i,'ligand_donor',a,xyz[i],xyz[h.GetIdx()],a['xyz'])
    for d,h in receptor['donors']:
        for i in features['Acceptor']:
            if i<n:add(i,'receptor_donor',d,d['xyz'],h['xyz'],xyz[i])
    result['observed_position_hbonds']=sum(h['receptor_origin']=='observed_position' for h in hbonds)
    result['hbonds']=hbonds;result['hydrogen_coordinates']='locally optimized explicit H; diagnostic only'
    return result


def evaluate_packing(mol,original,context,model,receptor,settings,window,box,references):
    heavy=Chem.RemoveHs(mol);xyz=heavy.GetConformer().GetPositions();before=Chem.RemoveHs(original).GetConformer().GetPositions();n=context['n'];issues=[]
    stereo=Chem.Mol(heavy);Chem.AssignStereochemistryFrom3D(stereo,replaceExistingTags=True)
    if plain_smiles(stereo)!=plain_smiles(context['molecule']):issues.append('graph_or_stereochemistry_changed')
    if bits_for(heavy,model)!=bits_for(original,model):issues.append('amide_orbit_changed')
    fixed=[n,n+1,n+2,context['beta']];fixed_error=float(np.max(np.linalg.norm(xyz[fixed]-before[fixed],axis=1)))
    if fixed_error>1e-7:issues.append('fixed_covalent_atoms_moved')
    move=float(np.max(np.linalg.norm(xyz[context['ligand_indices']]-before[context['ligand_indices']],axis=1)))
    if move>window+settings['movement_tolerance_angstrom']:issues.append('movement_window_exceeded')
    cov_change=abs(GetAngleDeg(mol.GetConformer(),n+2,context['beta'],context['alpha'])-GetAngleDeg(original.GetConformer(),n+2,context['beta'],context['alpha']))
    if cov_change>settings['covalent_angle_window_degrees']+settings['constraint_angle_tolerance_degrees']:issues.append('covalent_angle_changed')
    deviations=[]
    for spec in model['specs']:
        initial=GetDihedralDeg(original.GetConformer(),*spec['indices']);target=180. if abs(initial)>=90 else 0.
        angle=GetDihedralDeg(mol.GetConformer(),*spec['indices']);deviations.append(abs((angle-target+180)%360-180))
    if max(deviations,default=0)>settings['amide_window_degrees']+settings['constraint_angle_tolerance_degrees']:issues.append('amide_window_exceeded')
    pt=Chem.GetPeriodicTable();lr=np.array([pt.GetRvdw(heavy.GetAtomWithIdx(int(i)).GetAtomicNum()) for i in context['ligand_indices']]);rr=np.array([pt.GetRvdw(pt.GetAtomicNumber(a['element'])) for a in receptor['heavy']])
    distance=np.linalg.norm(xyz[context['ligand_indices'],None,:]-receptor['xyz'][None,:,:],axis=2);overlap=lr[:,None]+rr-distance;severe=int((overlap>settings['severe_overlap_angstrom']).sum())
    if severe:issues.append('severe_pocket_overlap')
    radii=np.array([pt.GetRvdw(a.GetAtomicNum()) for a in heavy.GetAtoms()]);d=np.linalg.norm(xyz[:,None,:]-xyz[None,:,:],axis=2)
    intra=int(np.tril((Chem.GetDistanceMatrix(heavy)>3)&(radii[:,None]+radii-d>settings['severe_overlap_angstrom']),-1).sum())
    if intra:issues.append('severe_intra_adduct_overlap')
    if not (np.all(xyz>=box[0]) and np.all(xyz<box[1])):issues.append('outside_original_grid')
    family={name:symmetry_rmsd(xyz,ref,context['permutations'],context['ligand_indices']) for name,ref in references.items()}
    return {'geometry_ok':not issues,'geometry_issues':issues,'fixed_covalent_atom_error_A':fixed_error,'max_ligand_heavy_movement_A':move,
        'ligand_fixed_frame_rmsd_A':symmetry_rmsd(xyz,before,context['permutations'],context['ligand_indices']),
        'covalent_angle_change_degrees':cov_change,'maximum_amide_target_deviation_degrees':max(deviations,default=0.),
        'max_pocket_vdw_overlap_A':float(overlap.max()),'severe_pocket_overlap_pairs':severe,'severe_intra_adduct_overlap_pairs':intra,
        'family_reference_rmsd_A':family,'family_retained':all(v<settings['family_rmsd_cutoff_angstrom'] for v in family.values()),
        'contacts':contact_profile(mol,context,receptor)}


def refine_packing(original,context,model,receptor,settings,window,arm,box,references):
    if arm not in ('position_only','pocket_no_contact'):raise ValueError('Hydrogen-bond steering is prohibited')
    mol=Chem.Mol(original);field,description=build_field(mol,original,context,model,receptor,settings,window,arm,'candidate');status=1
    for block in range(settings['minimization_blocks']):
        status=field.Minimize(maxIts=settings['max_iterations'],forceTol=1e-4,energyTol=1e-6)
        if status==0:break
    checks=evaluate_packing(mol,original,context,model,receptor,settings,window,box,references);energy=energies(mol)
    checks.update(description,converged=status==0,iteration_blocks=block+1,energy_kcal_mol=energy,
        objective_energy_with_restraints_kcal_mol=float(field.CalcEnergy()),restraint_energy_kcal_mol=float(field.CalcEnergy())-energy['total'])
    if status:checks['geometry_ok']=False;checks['geometry_issues'].append('not_converged')
    return mol,checks


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',default='runs/packing_refinement.toml');args=parser.parse_args();config_path=ROOT/args.config;settings=tomllib.loads(config_path.read_text())
    audit,report,source,state,product,context,references,reference_files=load_sources(settings);model=amide_model(context)
    out=ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out.mkdir(parents=True)
    paths=[config_path,Path(__file__),ROOT/'scripts/docking/refine_core02.py',ROOT/'scripts/docking/refine_packing.r',ROOT/settings['source_audit']/'audit.json',ROOT/settings['source_audit']/'report.json',source/'experiment.json',*reference_files]
    inputs={str(p.relative_to(ROOT)):sha(p) for p in paths};inputs.update(audit['input_sha256'])
    result={'status':'running','configuration':settings,'input_sha256':inputs,'rdkit_version':rdBase.rdkitVersion,'new_docking_performed':False,
        'source_reference_energy_kcal_mol':report['reference_minima'][settings['product_id']]['energy_kcal_mol']['total'],
        'family_references':{k:v.tolist() for k,v in references.items()},'records':[],'failures':[],'planned_refinements':120}
    writer=Chem.SDWriter(str(out/'refined_geometries.sdf'));save_json(out/'refinement.json',result);print(json.dumps({'output':str(out.relative_to(ROOT)),'planned_refinements':120}),flush=True)
    for variant in state['variants']:
        name=variant['variant_id'];prep=ROOT/variant['preparation_dir'];receptor=receptor_context(prep);box=grid_box(prep)
        records=[r for r in audit['records'] if r['product_id']==product['product_id'] and r['panel']==settings['panel'] and r['variant_id']==name]
        if len(records)!=5:raise ValueError('Missing audited packing winners')
        for record in records:
            file=source/'poses'/f"{product['product_id']}__{name}__{settings['panel']}.sdf";inputs[str(file.relative_to(ROOT))]=sha(file)
            mol=next(m for m in Chem.SDMolSupplier(str(file)) if int(m.GetProp('seed'))==record['seed'] and m.GetProp('rank')=='1')
            original=hydrogen_start(canonical_pose(context,mol.GetConformer().GetPositions()),settings);before=energies(original)
            if abs(before['total']-record['relaxations']['hydrogens_only']['energy_kcal_mol']['total'])>.001:raise ValueError('Starting energy differs from audit')
            initial=evaluate_packing(original,original,context,model,receptor,settings,settings['primary_window_angstrom'],box,references)
            if not initial['family_retained']:raise ValueError('Starting winner lies outside the predeclared references')
            for window in settings['movement_windows_angstrom']:
                for arm in settings['arms']:
                    identity=f"{record['pose_id']}__window_{window}__{arm}"
                    row={'refinement_id':identity,'kind':'candidate','source_pose_id':record['pose_id'],'product_id':product['product_id'],'aliases':record['aliases'],
                        'variant_id':name,'seed':record['seed'],'window_A':window,'arm':arm,'before_energy_kcal_mol':before,'initial_checks':initial,'contact_restraint_active':False}
                    try:
                        refined,data=refine_packing(original,context,model,receptor,settings,window,arm,box,references)
                        row.update(data,energy_drop_kcal_mol=before['total']-data['energy_kcal_mol']['total'],sampled_reference_penalty_kcal_mol=data['energy_kcal_mol']['total']-result['source_reference_energy_kcal_mol'])
                        row['joint_feasible']=bool(data['geometry_ok'] and data['family_retained'] and row['energy_drop_kcal_mol']>settings['energy_drop_tolerance_kcal_mol'])
                        export(writer,refined,{'geometry_id':identity,'refinement_id':identity,'candidate_aliases':record['aliases'],'kind':'candidate','arm':arm,'window_A':window})
                    except Exception as error:row.update(converged=False,geometry_ok=False,joint_feasible=False,error=str(error));result['failures'].append({'refinement_id':identity,'reason':str(error)})
                    result['records'].append(row)
            save_json(out/'refinement.json',result)
        native=analysis_context(prep,{'ligand_heavy_atoms':50});native_mol=Chem.RemoveHs(native['native']);n=50
        nc=comparison_context({'molecule':native_mol,'permutations':native['permutations'],'ligand_indices':native['ligand_indices'],'n':n});tether=[t for t in native_mol.GetSubstructMatches(Chem.MolFromSmarts('[#6]-[#6]-[#16]-[#6]-[#6]-[#6](=[#8])')) if t[:3]==(50,51,52)]
        if len(tether)!=1 or tether[0][3]!=native['ce']:raise ValueError('Native tether mapping ambiguous')
        nc.update(beta=tether[0][3],alpha=tether[0][4]);nm=amide_model(nc)
        for seed in state['configuration']['seeds']:
            file=source/'variants'/name/'9BC2_native_control/poses'/f'seed_{seed}_top5.sdf';inputs[str(file.relative_to(ROOT))]=sha(file)
            mol=next(m for m in Chem.SDMolSupplier(str(file)) if m.GetProp('distinct_rank')=='1');original=hydrogen_start(canonical_pose(nc,mol.GetConformer().GetPositions()),settings);before=energies(original)
            for arm in settings['arms']:
                identity=f'native__{name}__seed_{seed}__{arm}';row={'refinement_id':identity,'kind':'native_geometry_control','variant_id':name,'seed':seed,'window_A':settings['primary_window_angstrom'],'arm':arm,'before_energy_kcal_mol':before,'contact_restraint_active':False}
                try:
                    refined,data=refine_native(original,original,nc,nm,receptor,settings,settings['primary_window_angstrom'],arm,'native',box,native['reference'])
                    row.update(data,energy_drop_kcal_mol=before['total']-data['energy_kcal_mol']['total']);row['native_retained']=bool(data['geometry_ok'] and data['native_reference_rmsd_A']<=2.)
                    export(writer,refined,{'geometry_id':identity,'refinement_id':identity,'kind':'native_geometry_control','arm':arm,'window_A':settings['primary_window_angstrom']})
                except Exception as error:row.update(converged=False,geometry_ok=False,native_retained=False,error=str(error));result['failures'].append({'refinement_id':identity,'reason':str(error)})
                result['records'].append(row)
        save_json(out/'refinement.json',result);print('Completed packing refinements for '+name,flush=True)
    writer.close();result.update(status='complete' if not result['failures'] else 'complete_with_holds',input_sha256=inputs)
    uniform_csv(out/'refinement_metrics.csv',serialize(result['records']));result['output_sha256']={p.name:sha(p) for p in (out/'refined_geometries.sdf',out/'refinement_metrics.csv')}
    save_json(out/'refinement.json',result);print(json.dumps({'output':str(out.relative_to(ROOT)),'status':result['status'],'records':len(result['records']),'holds':len(result['failures'])}),flush=True)

if __name__=='__main__':main()
