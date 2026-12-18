"""Prepare a finite, symmetry-aware amide/core ensemble and a balanced docking plan."""
import argparse
import itertools
import json
import math
import tomllib
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolAlign
from rdkit.Chem.rdMolTransforms import SetDihedralDeg, GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, save_json, redact_paths, verify_benchmark_inputs
from dock_candidates import context_for, verify_hashes, sha, uniform_csv
from report_shortlist_followup import comparison_context
from prepare_candidate_adducts import AMIDE, plain_smiles
from followup_shortlist import secondary_cis_amides
from peptide_geometry import rotatable_amides
from validate_ranking import execute

ADAMANTANE=Chem.MolFromSmiles('C1C2CC3CC1CC(C2)C3')


def amide_model(context):
    mol=context['molecule'];specs=[]
    for carbon,oxygen,nitrogen in mol.GetSubstructMatches(AMIDE):
        left=[a.GetIdx() for a in mol.GetAtomWithIdx(carbon).GetNeighbors()
              if a.GetIdx() not in (oxygen,nitrogen) and a.GetAtomicNum()>1]
        right=[a.GetIdx() for a in mol.GetAtomWithIdx(nitrogen).GetNeighbors()
               if a.GetIdx()!=carbon and a.GetAtomicNum()>1]
        if not left or not right:continue
        if mol.GetBondBetweenAtoms(carbon,nitrogen).IsInRing():
            raise ValueError('Cyclic carbonyl–N amides need a dedicated ring protocol')
        specs.append({'indices':[left[0],carbon,nitrogen,right[0]],'oxygen':oxygen,
                      'N_neighbors':right,'tertiary':len(right)==2})
    variable=[i for i,s in enumerate(specs) if s['tertiary']]
    if len(variable)>6:raise ValueError('Amide assignment limit exceeded')
    actions=[]
    for permutation in context['permutations']:
        mask=[];valid=True
        for i in variable:
            s=specs[i];left,carbon,nitrogen,right=s['indices']
            if any(permutation[j]!=j for j in (left,carbon,nitrogen,s['oxygen'])):
                valid=False;break
            mapped=int(permutation[right])
            if mapped not in s['N_neighbors']:valid=False;break
            mask.append(int(mapped!=right))
        if valid:actions.append((tuple(mask),tuple(int(v) for v in permutation)))
    if not actions:raise ValueError('No valid amide symmetry action')
    masks=sorted({a[0] for a in actions})
    assignments={}
    for bits in itertools.product((0,1),repeat=len(variable)):
        key=min(tuple(b^m for b,m in zip(bits,mask)) for mask in masks)
        assignments.setdefault(key,[]).append(bits)
    return {'specs':specs,'variable_spec_indices':variable,'actions':actions,'masks':masks,
            'assignments':[{'bits':list(key),'equivalent_index_assignments':[list(b) for b in values]}
                           for key,values in sorted(assignments.items())]}


def canonical_bits(bits,model):
    return min(tuple(b^m for b,m in zip(bits,mask)) for mask in model['masks'])


def targets_for(assignment,model):
    targets=[180.0]*len(model['specs'])
    for i,bit in zip(model['variable_spec_indices'],assignment['bits']):targets[i]=180.0*bit
    return targets


def fixed_core(context,model):
    mol=context['molecule'];cage={i for match in mol.GetSubstructMatches(ADAMANTANE) for i in match}
    rings=[list(r) for r in mol.GetRingInfo().AtomRings() if len(r) in (5,6)
           and not set(r)<=cage and not any(mol.GetAtomWithIdx(i).GetIsAromatic() for i in r)]
    core={i for ring in rings for i in ring}
    if not core:raise ValueError('No supported saturated small-ring core')
    for s in model['specs']:
        if s['indices'][2] in core:core.update(s['indices']+[s['oxygen']])
    core=sorted(core)
    maps=sorted({tuple(int(p[i]) for i in core) for p in context['permutations']
                 if {int(p[i]) for i in core}==set(core)})
    if not maps:raise ValueError('No symmetry maps preserve the core')
    return {'atom_indices':core,'rings':rings,'symmetry_maps':maps}


def core_rmsd(first,second,core):
    # This local geometry comparison deliberately fits only the fixed core.
    # It is not a receptor-frame pose RMSD or a pose-accuracy measurement.
    b=np.asarray(second)[core['atom_indices']];b=b-b.mean(0);best=float('inf')
    for mapping in core['symmetry_maps']:
        a=np.asarray(first)[list(mapping)];a=a-a.mean(0)
        u,_,v=np.linalg.svd(a.T@b)
        if np.linalg.det(u@v)<0:u[:,-1]*=-1
        best=min(best,float(np.sqrt(np.mean(np.sum((a@(u@v)-b)**2,axis=1)))))
    return best


def force_candidate(context,model,assignment,settings,seed=None,reference=None):
    heavy=Chem.Mol(context['molecule']);heavy.RemoveAllConformers()
    if reference is not None:
        xyz=reference.GetConformer().GetPositions()
        ref_bits=tuple(int(abs(GetDihedralDeg(reference.GetConformer(),*model['specs'][i]['indices']))>=90)
                       for i in model['variable_spec_indices'])
        # Relabel equivalent branches before minimization, without moving the
        # physical reference geometry or manufacturing another chemical state.
        action=next((p for mask,p in model['actions']
                     if tuple(b^m for b,m in zip(ref_bits,mask))==tuple(assignment['bits'])),None)
        if action is None:return None,'reference_belongs_to_other_assignment'
        conf=Chem.Conformer(heavy.GetNumAtoms())
        for i,p in enumerate(np.asarray(xyz)[list(action)]):conf.SetAtomPosition(i,p)
        heavy.AddConformer(conf);mol=Chem.AddHs(heavy,addCoords=True)
    else:
        mol=Chem.AddHs(heavy);params=AllChem.ETKDGv3()
        params.randomSeed=seed;params.useRandomCoords=True;params.useSmallRingTorsions=True
        params.maxIterations=settings['embedding_max_iterations']
        if AllChem.EmbedMolecule(mol,params)!=0:return None,'embedding_failed'
    targets=targets_for(assignment,model)
    for s,target in zip(model['specs'],targets):SetDihedralDeg(mol.GetConformer(),*s['indices'],target)
    n=context['n'];rdMolAlign.AlignMol(mol,context['molecule'],atomMap=[(n,n),(n+1,n+1)])
    for i in (n,n+1):mol.GetConformer().SetAtomPosition(i,context['initial'][i])
    props=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant='MMFF94')
    if props is None:return None,'missing_MMFF_parameters'
    force=AllChem.MMFFGetMoleculeForceField(mol,props)
    for i in (n,n+1):force.AddFixedPoint(i)
    for s,target in zip(model['specs'],targets):
        force.MMFFAddTorsionConstraint(*s['indices'],False,target-settings['amide_window_degrees'],
                                       target+settings['amide_window_degrees'],settings['amide_force_constant'])
    if force.Minimize(maxIts=settings['minimization_iterations'])!=0:return None,'minimization_not_converged'
    actual=[GetDihedralDeg(mol.GetConformer(),*s['indices']) for s in model['specs']]
    if any(abs((a-t+180)%360-180)>10 for a,t in zip(actual,targets)):return None,'amide_target_mismatch'
    stripped=Chem.RemoveHs(mol);stereo=Chem.Mol(stripped);Chem.AssignStereochemistryFrom3D(stereo,replaceExistingTags=True)
    if plain_smiles(stereo)!=plain_smiles(context['molecule']):return None,'stereochemistry_or_graph_changed'
    if secondary_cis_amides(stripped):return None,'cis_secondary_amide'
    xyz=stripped.GetConformer().GetPositions();distance=Chem.GetDistanceMatrix(stripped);pt=Chem.GetPeriodicTable()
    for i in range(stripped.GetNumAtoms()):
        for j in range(i):
            if distance[i,j]<=3:continue
            overlap=pt.GetRvdw(stripped.GetAtomWithIdx(i).GetAtomicNum())+pt.GetRvdw(stripped.GetAtomWithIdx(j).GetAtomicNum())-np.linalg.norm(xyz[i]-xyz[j])
            if overlap>1:return None,'severe_intraligand_overlap'
    energy=AllChem.MMFFGetMoleculeForceField(mol,props).CalcEnergy()
    return {'molecule':mol,'xyz':xyz,'singlepoint_MMFF94_kcal_mol':float(energy),
            'amide_angles_degrees':actual,'target_angles_degrees':targets,'embedding_seed':seed,
            'source':'reference_reminimized' if reference is not None else 'ETKDGv3_small_ring'},None


def select_members(candidates,core,settings):
    if not candidates:return [],{}
    ordered=sorted(candidates,key=lambda c:(c['singlepoint_MMFF94_kcal_mol'],c['sample_id']))
    minimum=ordered[0]['singlepoint_MMFF94_kcal_mol']
    allowed=[c for c in ordered if c['singlepoint_MMFF94_kcal_mol']<=minimum+settings['mmff_energy_window_within_assignment_kcal_mol']]
    selected=[allowed[0]]
    while len(selected)<settings['max_new_members_per_assignment']:
        remaining=[c for c in allowed if all(c is not s for s in selected)]
        if not remaining:break
        distances=[min(core_rmsd(c['xyz'],s['xyz'],core) for s in selected) for c in remaining]
        i=int(np.argmax(distances))
        if distances[i]<settings['core_rmsd_cutoff_angstrom']:break
        selected.append(remaining[i])
    # Count the sampled geometry classes separately from the retained panel.
    clusters=[]
    for c in allowed:
        if all(core_rmsd(c['xyz'],s['xyz'],core)>=settings['core_rmsd_cutoff_angstrom'] for s in clusters):clusters.append(c)
    return selected,{'valid_candidates':len(candidates),'energy_window_candidates':len(allowed),
                     'sampled_core_clusters':len(clusters),'selected_core_representatives':len(selected),
                     'lowest_singlepoint_MMFF94_kcal_mol':minimum,'finite_panel_truncation':len(clusters)>len(selected)}


def prepare_input(candidate,folder,product,protein):
    folder.mkdir(parents=True);(folder/'raw').mkdir()
    writer=Chem.SDWriter(str(folder/'adduct_start.sdf'));writer.write(candidate['molecule']);writer.close()
    n=product['ligand_heavy_atoms'];tether='[#6]-[#6]-[#16]-[#6]-[#6]-[#6](=[#8])'
    wanted=(n,n+1,n+2,*product['site_atom_indices'])
    if candidate['molecule'].GetSubstructMatches(Chem.MolFromSmarts(tether))!=(wanted,):
        raise ValueError('Tether selection is not the unique intended site')
    execute(['mk_prepare_ligand.py','-i',str(folder/'adduct_start.sdf'),'--receptor',str(protein),
             '--rec_residue','A:CYS:277','--tether_smarts',tether,'--tether_smarts_indices','1','2',
             '--rigidify_bonds_smarts','[#6](=[#8])-[#7]','--rigidify_bonds_indices','1','3',
             '-o',str(folder/'adduct_flex.pdbqt')],ROOT,folder/'raw/meeko.log')
    pdbqt=folder/'adduct_flex.pdbqt'
    if rotatable_amides(pdbqt):raise ValueError('Prepared ensemble member has rotatable amides')
    reconstructed=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(pdbqt)),keep_flexres=True)
    if len(reconstructed)!=1 or reconstructed[0] is None or plain_smiles(Chem.RemoveHs(reconstructed[0]))!=product['canonical_product_smiles']:
        raise ValueError('Meeko roundtrip changed the product graph/stereochemistry')
    return {'graph_stereo_roundtrip':True,'all_amides_rigid':True,'unique_tether':True,
            'sdf_sha256':sha(folder/'adduct_start.sdf'),'pdbqt_sha256':sha(pdbqt)}


def allocate_budget(members,budget,offset=0):
    groups=defaultdict(list)
    for m in members:groups[m['assignment_id']].append(m)
    groups=sorted(groups.items());allocations={}
    for i,(_,items) in enumerate(groups):
        group_budget=budget//len(groups)+int((i-offset)%len(groups)<budget%len(groups))
        items=sorted(items,key=lambda m:m['member_id'])
        for j,m in enumerate(items):
            amount=group_budget//len(items)+int((j-offset)%len(items)<group_budget%len(items))
            if amount<1:raise ValueError('Budget too small for balanced ensemble panel')
            allocations[m['member_id']]=amount
    if sum(allocations.values())!=budget:raise ValueError('Budget allocation mismatch')
    return allocations


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',default='runs/ligand_ensemble.toml')
    args=parser.parse_args();config_path=ROOT/args.config;settings=tomllib.loads(config_path.read_text())
    followup_path=ROOT/settings['followup'];followup=json.loads(followup_path.read_text())
    planned_seeds=settings['planned_docking']['seeds']
    if len(planned_seeds)!=len(set(planned_seeds)) or set(planned_seeds)&set(followup['configuration']['seeds']):
        raise ValueError('Planned ensemble comparison must have distinct, fresh seeds')
    comparison_path=ROOT/settings['comparison'];comparison=json.loads(comparison_path.read_text())
    if followup['status']!='complete' or sha(followup_path)!=comparison['source_followup_sha256']:
        raise ValueError('Expected completed, matching follow-up/comparison')
    verify_hashes(followup['input_sha256'])
    verify_hashes({str((followup_path.parent/p).relative_to(ROOT)):h for p,h in followup['output_sha256'].items()})
    verify_hashes({str((comparison_path.parent/p).relative_to(ROOT)):h for p,h in comparison['output_sha256'].items()})
    active_path=ROOT/'tools/docking/active_reference.json';active=json.loads(active_path.read_text())
    benchmark_path=ROOT/active['benchmark'];benchmark=json.loads(benchmark_path.read_text())
    if active['entry']!='9BC2' or sha(benchmark_path)!=active['benchmark_sha256'] or not benchmark['passed']:
        raise ValueError('Expected passed 9BC2 native reference')
    verify_benchmark_inputs(benchmark)
    out=ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');out.mkdir(parents=True)
    protein=ROOT/followup['configuration']['reference_preparation']/'protein_H.pdb'
    input_paths=[config_path,followup_path,comparison_path,active_path,benchmark_path,protein,Path(__file__),
                 ROOT/'scripts/docking/report_shortlist_followup.py',ROOT/'scripts/docking/prepare_candidate_adducts.py']
    state={'status':'preparing','configuration':settings,'source_followup':settings['followup'],
           'rdkit_version':rdBase.rdkitVersion,'input_sha256':{str(p.relative_to(ROOT)):sha(p) for p in input_paths},
           'members':[],'products':[],'docking_performed':False,'sampling_failures':[]}
    save_json(out/'ensemble.json',state)
    for product in followup['source_products']:
        context=comparison_context(context_for(product));model=amide_model(context);core=fixed_core(context,model)
        references=[p for p in followup['products'] if p['canonical_product_id']==product['product_id']]
        reference_mols={r['preparation_condition']:Chem.SDMolSupplier(str(ROOT/r['input_dir']/'adduct_start.sdf'))[0] for r in references}
        product_summary={'product_id':product['product_id'],'aliases':product['aliases'],
                         'canonical_product_smiles':product['canonical_product_smiles'],
                         'ligand_heavy_atoms':product['ligand_heavy_atoms'],'site_atom_indices':product['site_atom_indices'],
                         'amide_model':model,'fixed_core':core,
                         'assignments':[],'historical_control_coverage':{}}
        for number,assignment in enumerate(model['assignments'],1):
            assignment_id=f'assignment_{number:02d}';candidates=[]
            samples=[('ETKDG_'+str(seed),seed,None) for seed in settings['embedding_seeds']]
            samples+=[('reference_'+name,None,mol) for name,mol in reference_mols.items()]
            for sample_id,seed,reference in samples:
                candidate,error=force_candidate(context,model,assignment,settings,seed,reference)
                if candidate is None:
                    if error!='reference_belongs_to_other_assignment':
                        state['sampling_failures'].append({'product_id':product['product_id'],'assignment_id':assignment_id,'sample_id':sample_id,'reason':error})
                    continue
                candidate['sample_id']=sample_id;candidates.append(candidate)
            chosen,audit=select_members(candidates,core,settings)
            if not chosen:raise ValueError('No checked conformer for '+product['product_id']+' '+assignment_id)
            product_summary['assignments'].append({'assignment_id':assignment_id,**assignment,**audit})
            for i,candidate in enumerate(chosen,1):
                member_id=f"{product['product_id']}__{assignment_id}__core_{i:02d}"
                folder=out/'members'/member_id;checks=prepare_input(candidate,folder,product,protein)
                record={'member_id':member_id,'canonical_product_id':product['product_id'],'aliases':product['aliases'],
                        'role':'new_ensemble_member','assignment_id':assignment_id,'target_angles_degrees':candidate['target_angles_degrees'],
                        'amide_angles_degrees':candidate['amide_angles_degrees'],'sample_id':candidate['sample_id'],
                        'singlepoint_MMFF94_kcal_mol':candidate['singlepoint_MMFF94_kcal_mol'],
                        'input_dir':str(folder.relative_to(ROOT)),'checks':checks}
                state['members'].append(record)
        for source in references:
            mol=reference_mols[source['preparation_condition']]
            bits=tuple(int(abs(GetDihedralDeg(mol.GetConformer(),*model['specs'][i]['indices']))>=90) for i in model['variable_spec_indices'])
            key=canonical_bits(bits,model);number=next(i+1 for i,a in enumerate(model['assignments']) if tuple(a['bits'])==key)
            state['members'].append({'member_id':source['product_id']+'__reference_control',
                 'canonical_product_id':product['product_id'],'aliases':product['aliases'],'role':'historical_reference_control',
                 'assignment_id':f'assignment_{number:02d}','input_dir':source['input_dir'],
                 'checks':{'previous_followup_validated':True,'sdf_sha256':sha(ROOT/source['input_dir']/'adduct_start.sdf'),
                           'pdbqt_sha256':sha(ROOT/source['input_dir']/'adduct_flex.pdbqt')}})
            nearby=[]
            for member in state['members']:
                if member['canonical_product_id']!=product['product_id'] or member['role']!='new_ensemble_member':continue
                candidate=Chem.SDMolSupplier(str(ROOT/member['input_dir']/'adduct_start.sdf'))[0]
                nearby.append(core_rmsd(mol.GetConformer().GetPositions(),candidate.GetConformer().GetPositions(),core))
            product_summary['historical_control_coverage'][source['preparation_condition']]=min(nearby)
        state['products'].append(product_summary);save_json(out/'ensemble.json',state)
        print(f"Prepared {product['product_id']}: {len(model['assignments'])} symmetry-distinct amide assignments",flush=True)
    plan=[];planned=settings['planned_docking']
    for product in state['products']:
        members=[m for m in state['members'] if m['canonical_product_id']==product['product_id']]
        for index,seed in enumerate(planned['seeds']):
            allocations=allocate_budget(members,planned['searches_per_product_per_seed'],index)
            for m in members:plan.append({'canonical_product_id':product['product_id'],'member_id':m['member_id'],'role':m['role'],
                'assignment_id':m['assignment_id'],'input_dir':m['input_dir'],'seed':seed,'rng':f'{seed},{seed+1000},{seed+2000}',
                'runs':allocations[m['member_id']],'execution_status':'planned_only'})
    for seed in planned['seeds']:
        plan.append({'canonical_product_id':'9BC2_native','member_id':'9BC2_native_control','role':'native_reference_control',
                     'assignment_id':'native_deposited_product','input_dir':followup['configuration']['reference_preparation'],
                     'seed':seed,'rng':f'{seed},{seed+1000},{seed+2000}','runs':planned['native_control_runs_per_seed'],
                     'execution_status':'planned_only'})
    uniform_csv(out/'docking_plan.csv',plan)
    uniform_csv(out/'member_index.csv',[{k:json.dumps(v) if isinstance(v,(dict,list)) else v for k,v in m.items()} for m in state['members']])
    for m in state['members']:
        for name in ('adduct_start.sdf','adduct_flex.pdbqt'):
            path=ROOT/m['input_dir']/name;state['input_sha256'][str(path.relative_to(ROOT))]=sha(path)
    state.update(status='ready_for_ensemble_pilot',unique_products=len(state['products']),
                 new_members=sum(m['role']=='new_ensemble_member' for m in state['members']),
                 historical_controls=sum(m['role']=='historical_reference_control' for m in state['members']),
                 planned_jobs=len(plan),planned_searches=sum(r['runs'] for r in plan),
                 scope='Finite sampled geometry ensemble; not exhaustive conformers, thermodynamic populations, or isolated proof of one causal DOF',
                 energy_interpretation='Constrained MMFF94 local minima; unrestrained singlepoint energies only screen within an assignment, never rank candidates or estimate binding',
                 core_rmsd_interpretation='Local fitted core RMSD for preparation diversity only; not receptor-frame docking RMSD',
                 planned_protocol='Equal total searches per product and seed, stratified by amide-assignment orbit then input member; reference controls retained; native control separate')
    state['output_sha256']={str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file() and p.name!='ensemble.json' and 'raw' not in p.relative_to(out).parts}
    save_json(out/'ensemble.json',state)
    print(json.dumps({'output':str(out.relative_to(ROOT)),**{k:state[k] for k in ('status','new_members','historical_controls','planned_jobs','planned_searches','docking_performed')}}),flush=True)


if __name__=='__main__':main()
