"""Local geometry-feasibility test with fixed-pocket bumpers and contact controls."""
import argparse
import json
import math
import tomllib
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolTransforms import GetAngleDeg,GetDihedralDeg

from run_redocking import ROOT,save_json,symmetry_rmsd,analysis_context
from dock_candidates import sha,verify_hashes,context_for,grid_box,uniform_csv
from prepare_candidate_adducts import plain_smiles
from prepare_ligand_ensemble import amide_model
from report_shortlist_followup import comparison_context
from audit_strain_contacts import properties,energies,canonical_pose,bits_for,export
from report_ensemble_docking import serialize
from inspect_candidate_poses import receptor_context,hbond_geometry

ARMS=('position_only','pocket_no_contact','pocket_contact','contact_then_release')


def hydrogen_start(heavy,settings):
    mol=Chem.AddHs(Chem.RemoveHs(Chem.Mol(heavy)),addCoords=True);field=AllChem.MMFFGetMoleculeForceField(mol,properties(mol));n=heavy.GetNumAtoms()
    xyz=mol.GetConformer().GetPositions()[:n].copy()
    for i in range(n):field.AddFixedPoint(i)
    status=1
    for block in range(settings['minimization_blocks']):
        status=field.Minimize(maxIts=settings['max_iterations'],forceTol=1e-4,energyTol=1e-6)
        if status==0:break
    if status or np.max(np.abs(xyz-mol.GetConformer().GetPositions()[:n]))>1e-8:raise ValueError('Hydrogen-only preparation failed')
    return mol


def point(field,xyz):return field.AddExtraPoint(*[float(v) for v in xyz],fixed=True)-1


def target_contact(mol,receptor,donor=5):
    acceptor=next(a for a in receptor['heavy'] if a['residue'].replace(' ','')=='A276' and a['name']=='OE1')
    if acceptor['origin']!='observed_position':raise ValueError('Gln276 acceptor is not at an observed position')
    hydrogens=[a.GetIdx() for a in mol.GetAtomWithIdx(donor).GetNeighbors() if a.GetAtomicNum()==1]
    if len(hydrogens)!=1:raise ValueError('Expected one N5 polar hydrogen')
    xyz=mol.GetConformer().GetPositions();ok,da,ha,angle=hbond_geometry(xyz[donor],xyz[hydrogens[0]],acceptor['xyz'])
    return {'retained':bool(ok),'donor_index':donor,'hydrogen_index':hydrogens[0],'acceptor_origin':acceptor['origin'],
            'DA_A':da,'HA_A':ha,'DHA_degrees':angle}


def build_field(mol,original,context,model,receptor,settings,window,arm,kind):
    field=AllChem.MMFFGetMoleculeForceField(mol,properties(mol));n=context['n'];fixed=[n,n+1,n+2,context['beta']]
    for i in fixed:field.AddFixedPoint(i)
    # Virtual-point tethers always refer to the original docked coordinates,
    # including after contact release, rather than allowing cumulative drift.
    for i in context['ligand_indices']:
        if int(i) not in fixed:field.MMFFAddDistanceConstraint(int(i),point(field,original.GetConformer().GetAtomPosition(int(i))),False,0.,window,settings['position_force_constant'])
    for spec in model['specs']:
        angle=GetDihedralDeg(original.GetConformer(),*spec['indices'])
        target=(180. if abs(angle)>=90 else 0.) if kind=='candidate' else angle
        field.MMFFAddTorsionConstraint(*spec['indices'],False,target-settings['amide_window_degrees'],target+settings['amide_window_degrees'],settings['amide_force_constant'])
    cov_angle=GetAngleDeg(original.GetConformer(),n+2,context['beta'],context['alpha'])
    field.MMFFAddAngleConstraint(n+2,context['beta'],context['alpha'],False,cov_angle-settings['covalent_angle_window_degrees'],cov_angle+settings['covalent_angle_window_degrees'],settings['covalent_angle_force_constant'])
    pair_count=0;extra={}
    def receptor_point(j):
        if j not in extra:extra[j]=point(field,receptor['heavy'][j]['xyz'])
        return extra[j]
    if arm!='position_only':
        pt=Chem.GetPeriodicTable();xyz=original.GetConformer().GetPositions()
        rr=np.asarray([pt.GetRvdw(pt.GetAtomicNumber(a['element'])) for a in receptor['heavy']])
        for i in context['ligand_indices']:
            i=int(i);radius=pt.GetRvdw(mol.GetAtomWithIdx(i).GetAtomicNum());minimum=radius+rr-settings['pocket_target_overlap_angstrom']
            distance=np.linalg.norm(xyz[i]-receptor['xyz'],axis=1)
            for j in np.where(distance<=minimum+max(settings['movement_windows_angstrom'])+settings['pocket_pair_safety_angstrom'])[0]:
                field.MMFFAddDistanceConstraint(i,receptor_point(int(j)),False,float(minimum[j]),1e6,settings['pocket_force_constant']);pair_count+=1
    if arm=='pocket_contact':
        contact=target_contact(mol,receptor);donor=contact['donor_index'];hydrogen=contact['hydrogen_index']
        j=next(j for j,a in enumerate(receptor['heavy']) if a['residue'].replace(' ','')=='A276' and a['name']=='OE1');acceptor=receptor_point(j)
        field.MMFFAddDistanceConstraint(donor,acceptor,False,*settings['contact_DA_range_angstrom'],settings['contact_force_constant'])
        field.MMFFAddDistanceConstraint(hydrogen,acceptor,False,*settings['contact_HA_range_angstrom'],settings['contact_force_constant'])
        field.MMFFAddAngleConstraint(donor,hydrogen,acceptor,False,settings['contact_angle_min_degrees'],180.,settings['contact_force_constant'])
    field.Initialize();return field,{'fixed_atom_indices':fixed,'pocket_distance_constraints':pair_count,'fixed_receptor_points':len(extra),
        'contact_restraint_active':arm=='pocket_contact','amide_policy':'canonical_planar' if kind=='candidate' else 'preserve_native_input_angles'}


def evaluate(mol,original,context,model,receptor,settings,window,kind,box,native_reference=None):
    n=context['n'];heavy=Chem.RemoveHs(mol);xyz=heavy.GetConformer().GetPositions();before=Chem.RemoveHs(original).GetConformer().GetPositions();issues=[]
    stereo=Chem.Mol(heavy);Chem.AssignStereochemistryFrom3D(stereo,replaceExistingTags=True)
    if plain_smiles(stereo)!=plain_smiles(context['molecule']):issues.append('graph_or_stereochemistry_changed')
    if bits_for(heavy,model)!=bits_for(original,model):issues.append('amide_orbit_changed')
    fixed=[n,n+1,n+2,context['beta']];fixed_error=float(np.max(np.linalg.norm(xyz[fixed]-before[fixed],axis=1)))
    if fixed_error>1e-7:issues.append('fixed_covalent_atoms_moved')
    max_move=float(np.max(np.linalg.norm(xyz[context['ligand_indices']]-before[context['ligand_indices']],axis=1)))
    if max_move>window+settings['movement_tolerance_angstrom']:issues.append('movement_window_exceeded')
    cov_change=abs(GetAngleDeg(mol.GetConformer(),n+2,context['beta'],context['alpha'])-GetAngleDeg(original.GetConformer(),n+2,context['beta'],context['alpha']))
    if cov_change>settings['covalent_angle_window_degrees']+settings['constraint_angle_tolerance_degrees']:issues.append('covalent_angle_changed')
    amide_deviation=[]
    for spec in model['specs']:
        a=GetDihedralDeg(mol.GetConformer(),*spec['indices']);initial=GetDihedralDeg(original.GetConformer(),*spec['indices'])
        target=(180. if abs(initial)>=90 else 0.) if kind=='candidate' else initial
        amide_deviation.append(abs((a-target+180)%360-180))
    if max(amide_deviation,default=0.)>settings['amide_window_degrees']+settings['constraint_angle_tolerance_degrees']:issues.append('amide_window_exceeded')
    pt=Chem.GetPeriodicTable();lr=np.asarray([pt.GetRvdw(heavy.GetAtomWithIdx(int(i)).GetAtomicNum()) for i in context['ligand_indices']]);rr=np.asarray([pt.GetRvdw(pt.GetAtomicNumber(a['element'])) for a in receptor['heavy']])
    distances=np.linalg.norm(xyz[context['ligand_indices'],None,:]-receptor['xyz'][None,:,:],axis=2);overlap=lr[:,None]+rr-distances
    severe=int((overlap>settings['severe_overlap_angstrom']).sum())
    if severe:issues.append('severe_pocket_overlap')
    radii=np.asarray([pt.GetRvdw(a.GetAtomicNum()) for a in heavy.GetAtoms()]);d=np.linalg.norm(xyz[:,None,:]-xyz[None,:,:],axis=2);topology=Chem.GetDistanceMatrix(heavy)
    intra=int(np.tril((topology>3)&(radii[:,None]+radii-d>settings['severe_overlap_angstrom']),-1).sum())
    if intra:issues.append('severe_intra_adduct_overlap')
    if not (np.all(xyz>=box[0]) and np.all(xyz<box[1])):issues.append('outside_original_grid')
    result={'geometry_ok':not issues,'geometry_issues':issues,'fixed_covalent_atom_error_A':fixed_error,'max_ligand_heavy_movement_A':max_move,
            'ligand_fixed_frame_rmsd_A':symmetry_rmsd(xyz,before,context['permutations'],context['ligand_indices']),
            'covalent_angle_change_degrees':cov_change,'maximum_amide_target_deviation_degrees':max(amide_deviation,default=0.),
            'max_pocket_vdw_overlap_A':float(overlap.max()),'severe_pocket_overlap_pairs':severe,'severe_intra_adduct_overlap_pairs':intra}
    if kind=='candidate':result['Gln276_contact']=target_contact(mol,receptor)
    if native_reference is not None:result['native_reference_rmsd_A']=symmetry_rmsd(xyz,native_reference,context['permutations'],context['ligand_indices'])
    return result


def refine(start,original,context,model,receptor,settings,window,arm,kind,box,native_reference=None):
    mol=Chem.Mol(start);field,description=build_field(mol,original,context,model,receptor,settings,window,arm,kind)
    status=1
    for block in range(settings['minimization_blocks']):
        status=field.Minimize(maxIts=settings['max_iterations'],forceTol=1e-4,energyTol=1e-6)
        if status==0:break
    checks=evaluate(mol,original,context,model,receptor,settings,window,kind,box,native_reference)
    energy=energies(mol);checks.update(description,converged=status==0,iteration_blocks=block+1,energy_kcal_mol=energy,
        objective_energy_with_restraints_kcal_mol=float(field.CalcEnergy()),restraint_energy_kcal_mol=float(field.CalcEnergy())-energy['total'])
    if status:checks['geometry_ok']=False;checks['geometry_issues'].append('not_converged')
    return mol,checks


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',default='runs/restrained_refinement.toml');args=parser.parse_args()
    config_path=ROOT/args.config;settings=tomllib.loads(config_path.read_text());audit_dir=ROOT/settings['source_audit'];audit=json.loads((audit_dir/'audit.json').read_text());report=json.loads((audit_dir/'report.json').read_text())
    verify_hashes(audit['input_sha256']);verify_hashes(report['input_sha256']);verify_hashes({str((audit_dir/p).relative_to(ROOT)):h for p,h in audit['output_sha256'].items()});verify_hashes({str((audit_dir/p).relative_to(ROOT)):h for p,h in report['output_sha256'].items()})
    if audit['status']!='complete' or settings['product_id']!='candidate_006_site_01_stereo_01' or settings['panel']!='core_02':raise ValueError('Expected the assessed 6/39 stable alternative')
    source=ROOT/audit['configuration']['source_run'];state=json.loads((source/'experiment.json').read_text());ensemble=json.loads((ROOT/state['source_ensemble']).read_text());followup=json.loads((ROOT/ensemble['source_followup']).read_text());source_product=next(p for p in followup['source_products'] if p['product_id']==settings['product_id']);candidate_context=comparison_context(context_for(source_product));candidate_context.update(beta=source_product['site_atom_indices'][0],alpha=source_product['site_atom_indices'][1]);candidate_model=amide_model(candidate_context)
    out=ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out.mkdir(parents=True)
    paths=[config_path,Path(__file__),audit_dir/'audit.json',audit_dir/'report.json',ROOT/'scripts/docking/audit_strain_contacts.py',ROOT/'scripts/docking/inspect_candidate_poses.py',ROOT/'scripts/docking/prepare_ligand_ensemble.py']
    inputs={str(p.relative_to(ROOT)):sha(p) for p in paths};inputs.update(audit['input_sha256'])
    result={'status':'running','configuration':settings,'input_sha256':inputs,'rdkit_version':rdBase.rdkitVersion,'new_docking_performed':False,
            'source_reference_energy_kcal_mol':report['reference_minima'][settings['product_id']]['energy_kcal_mol']['total'],'records':[],'failures':[]}
    writer=Chem.SDWriter(str(out/'refined_geometries.sdf'));save_json(out/'refinement.json',result)
    for variant in state['variants']:
        if variant['native_status']!='passed':continue
        name=variant['variant_id'];prep=ROOT/variant['preparation_dir'];receptor=receptor_context(prep);box=grid_box(prep)
        for record in (r for r in audit['records'] if r['product_id']==settings['product_id'] and r['panel']==settings['panel'] and r['variant_id']==name):
            file=source/'poses'/f"{record['product_id']}__{name}__{record['panel']}.sdf";mol=next(m for m in Chem.SDMolSupplier(str(file)) if int(m.GetProp('seed'))==record['seed'] and m.GetProp('rank')=='1')
            inputs[str(file.relative_to(ROOT))]=sha(file);heavy=canonical_pose(candidate_context,mol.GetConformer().GetPositions());original=hydrogen_start(heavy,settings);before=energies(original)
            if abs(before['total']-record['relaxations']['hydrogens_only']['energy_kcal_mol']['total'])>.001:raise ValueError('Starting energy differs from checked strain audit')
            initial_contact=target_contact(original,receptor)
            for window in settings['movement_windows_angstrom']:
                guided=None
                for arm in ARMS:
                    identity=f"{record['pose_id']}__window_{window}__{arm}"
                    row={'refinement_id':identity,'kind':'candidate','source_pose_id':record['pose_id'],'product_id':record['product_id'],'aliases':record['aliases'],'variant_id':name,'seed':record['seed'],'window_A':window,'arm':arm,
                        'before_energy_kcal_mol':before,'initial_H_optimized_contact':initial_contact,'original_docked_contact':True}
                    try:
                        if arm=='contact_then_release' and guided is None:raise ValueError('No converged contact-steered start')
                        start=guided if arm=='contact_then_release' else original
                        refined,data=refine(start,original,candidate_context,candidate_model,receptor,settings,window,arm,'candidate',box)
                        if arm=='pocket_contact' and data['converged']:guided=refined
                        row.update(data,energy_drop_kcal_mol=before['total']-data['energy_kcal_mol']['total'],sampled_reference_penalty_kcal_mol=data['energy_kcal_mol']['total']-result['source_reference_energy_kcal_mol'])
                        row['joint_feasible']=bool(data['geometry_ok'] and data['Gln276_contact']['retained'] and row['energy_drop_kcal_mol']>settings['energy_drop_tolerance_kcal_mol'])
                        export(writer,refined,{'geometry_id':identity,'refinement_id':identity,'candidate_aliases':record['aliases'],'kind':'candidate','arm':arm,'window_A':window})
                    except Exception as error:row.update(converged=False,geometry_ok=False,joint_feasible=False,error=str(error));result['failures'].append({'refinement_id':identity,'reason':str(error)})
                    result['records'].append(row)
            save_json(out/'refinement.json',result)
        # Local geometry controls start from already recovered native poses.
        native=analysis_context(prep,{'ligand_heavy_atoms':50});native_mol=Chem.RemoveHs(native['native']);n=50
        nc=comparison_context({'molecule':native_mol,'permutations':native['permutations'],'ligand_indices':native['ligand_indices'],'n':n})
        tether=[t for t in native_mol.GetSubstructMatches(Chem.MolFromSmarts('[#6]-[#6]-[#16]-[#6]-[#6]-[#6](=[#8])')) if t[:3]==(50,51,52)]
        if len(tether)!=1 or tether[0][3]!=native['ce']:raise ValueError('Native tether mapping ambiguous')
        nc.update(beta=tether[0][3],alpha=tether[0][4]);nm=amide_model(nc)
        for seed in state['configuration']['seeds']:
            file=source/'variants'/name/'9BC2_native_control/poses'/f'seed_{seed}_top5.sdf';inputs[str(file.relative_to(ROOT))]=sha(file)
            mol=next(m for m in Chem.SDMolSupplier(str(file)) if m.GetProp('distinct_rank')=='1');original=hydrogen_start(canonical_pose(nc,mol.GetConformer().GetPositions()),settings);before=energies(original)
            for arm in ('position_only','pocket_no_contact'):
                identity=f'native__{name}__seed_{seed}__{arm}';row={'refinement_id':identity,'kind':'native_geometry_control','variant_id':name,'seed':seed,'window_A':settings['primary_window_angstrom'],'arm':arm,'before_energy_kcal_mol':before}
                try:
                    refined,data=refine(original,original,nc,nm,receptor,settings,settings['primary_window_angstrom'],arm,'native',box,native['reference']);row.update(data,energy_drop_kcal_mol=before['total']-data['energy_kcal_mol']['total'])
                    row['native_retained']=bool(data['geometry_ok'] and data['native_reference_rmsd_A']<=2.)
                    export(writer,refined,{'geometry_id':identity,'refinement_id':identity,'kind':'native_geometry_control','arm':arm,'window_A':settings['primary_window_angstrom']})
                except Exception as error:row.update(converged=False,geometry_ok=False,native_retained=False,error=str(error));result['failures'].append({'refinement_id':identity,'reason':str(error)})
                result['records'].append(row)
        save_json(out/'refinement.json',result);print('Completed local refinements for '+name,flush=True)
    writer.close();result['input_sha256']=inputs;result['status']='complete' if not result['failures'] else 'complete_with_holds'
    uniform_csv(out/'refinement_metrics.csv',serialize(result['records']));result['output_sha256']={str(p.relative_to(out)):sha(p) for p in out.iterdir() if p.is_file() and p.name!='refinement.json'}
    save_json(out/'refinement.json',result);print(json.dumps({'output':str(out.relative_to(ROOT)),'status':result['status'],'records':len(result['records']),'holds':len(result['failures'])}),flush=True)


if __name__=='__main__':main()
