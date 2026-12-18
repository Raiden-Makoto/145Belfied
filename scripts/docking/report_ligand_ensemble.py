"""Independently validate prepared ensemble artifacts and report the planned budget."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate
from run_redocking import ROOT, save_json
from dock_candidates import sha, verify_hashes
from prepare_candidate_adducts import plain_smiles
from prepare_ligand_ensemble import canonical_bits
from peptide_geometry import rotatable_amides


def validate(folder):
    state=json.loads((folder/'ensemble.json').read_text())
    assert state['status']=='ready_for_ensemble_pilot' and not state['docking_performed']
    verify_hashes(state['input_sha256'])
    verify_hashes({str((folder/p).relative_to(ROOT)):h for p,h in state['output_sha256'].items()})
    followup=json.loads((ROOT/state['source_followup']).read_text())
    sources={p['product_id']:p for p in followup['source_products']}
    products={p['product_id']:p for p in state['products']}
    assert set(products)==set(sources) and len(products)==6
    checked=[]
    for member in state['members']:
        product=products[member['canonical_product_id']];model=product['amide_model']
        path=ROOT/member['input_dir'];mol=Chem.SDMolSupplier(str(path/'adduct_start.sdf'))[0]
        assert mol is not None and plain_smiles(mol)==product['canonical_product_smiles']
        stereo=Chem.Mol(mol);Chem.AssignStereochemistryFrom3D(stereo,replaceExistingTags=True)
        assert plain_smiles(stereo)==product['canonical_product_smiles']
        assert not rotatable_amides(path/'adduct_flex.pdbqt')
        angles=[GetDihedralDeg(mol.GetConformer(),*s['indices']) for s in model['specs']]
        assert all(min(abs(a),180-abs(a))<10 for a in angles)
        assert all(abs(angles[i])>170 for i,s in enumerate(model['specs']) if not s['tertiary'])
        bits=[int(abs(angles[i])>=90) for i in model['variable_spec_indices']]
        assignment=next(a for a in product['assignments'] if a['assignment_id']==member['assignment_id'])
        assert canonical_bits(bits,model)==tuple(assignment['bits'])
        original=Chem.SDMolSupplier(str(ROOT/sources[product['product_id']]['input_dir']/'adduct_start.sdf'))[0]
        n=product['ligand_heavy_atoms'];xyz=mol.GetConformer().GetPositions()
        anchor_error=float(np.max(np.linalg.norm(xyz[[n,n+1]]-original.GetConformer().GetPositions()[[n,n+1]],axis=1)))
        assert anchor_error<.001
        rebuilt=RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(path/'adduct_flex.pdbqt')),keep_flexres=True)
        assert len(rebuilt)==1 and rebuilt[0] is not None
        reconstructed=Chem.RemoveHs(rebuilt[0]);assert plain_smiles(reconstructed)==product['canonical_product_smiles']
        checked.append({'member_id':member['member_id'],'role':member['role'],'anchor_error_angstrom':anchor_error})
    rows=list(csv.DictReader((folder/'docking_plan.csv').open()))
    amounts=defaultdict(int);by_assignment=defaultdict(Counter);native=Counter()
    members={m['member_id']:m for m in state['members']}
    for row in rows:
        assert row['execution_status']=='planned_only' and int(row['runs'])>0
        seed=int(row['seed']);assert seed in state['configuration']['planned_docking']['seeds']
        if row['role']=='native_reference_control':native[seed]+=int(row['runs']);continue
        member=members[row['member_id']]
        assert all(row[k]==member[k] for k in ('canonical_product_id','role','assignment_id','input_dir'))
        key=(row['canonical_product_id'],seed);amounts[key]+=int(row['runs']);by_assignment[key][row['assignment_id']]+=int(row['runs'])
    assert len(amounts)==30 and set(amounts.values())=={100}
    assert len(native)==5 and set(native.values())=={50}
    for (product,seed),counts in by_assignment.items():
        assert set(counts)=={a['assignment_id'] for a in products[product]['assignments']}
        assert max(counts.values())-min(counts.values())<=1
    assert len(rows)==state['planned_jobs'] and sum(int(r['runs']) for r in rows)==3250
    assert Counter(m['role'] for m in state['members'])=={'new_ensemble_member':32,'historical_reference_control':12}
    return state,{'passed':True,'source_ensemble_sha256':sha(folder/'ensemble.json'),
                  'validator_sha256':sha(Path(__file__)),'checked_members':checked,
                  'checked_jobs':len(rows),'ensemble_searches':sum(amounts.values()),'native_searches':sum(native.values()),
                  'docking_performed':False}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('folder');args=parser.parse_args()
    folder=ROOT/args.folder;state,validation=validate(folder)
    truncated=sum(a['finite_panel_truncation'] for p in state['products'] for a in p['assignments'])
    lines=['# Prepared ligand ensemble','',
           'Prepared and independently checked **32 new inputs plus 12 historical controls** for six unique shortlisted adducts (candidate groups 6/39, 12 and 53; both stereoisomers). No docking was executed in this phase.','',
           '## Coverage','',
           '| Product | Amide assignment orbits | New inputs | Sampled core clusters |',
           '|---|---:|---:|---:|']
    for p in state['products']:
        count=sum(m['canonical_product_id']==p['product_id'] and m['role']=='new_ensemble_member' for m in state['members'])
        lines.append(f"| {p['product_id']} | {len(p['assignments'])} | {count} | {sum(a['sampled_core_clusters'] for a in p['assignments'])} |")
    lines += ['',
        'Amide states are reduced by joint molecular symmetry, preserving coupled branch exchanges. Secondary amides remain trans; all carbonyl–N amide bonds are rigid in the docking inputs. Eight ETKDG seeds per assignment and reminimized historical geometries supply the finite pool. [RDKit conformer methods](https://www.rdkit.org/docs/Cookbook.html) and [Meeko preparation options](https://meeko.readthedocs.io/en/develop/lig_cli_options.html) describe the underlying methods.','',
        f'All {truncated} assignment panels retain two representatives and truncate additional sampled core clusters. This is a pilot panel, not exhaustive conformer coverage. Three attempts were rejected: two unconverged minimizations and one severe intraligand overlap. Historical inputs remain unchanged and available even where the new panel does not closely cover their core geometry. Per-assignment counts and historical coverage distances are in `ensemble.json`.','',
        'The 0.15 Å core comparison fits the local ring/amide core with symmetry correction. It measures preparation diversity, not docking pose accuracy in the receptor frame. MMFF94 singlepoint energies filter geometries only within each assignment (10 kcal/mol window); they do not rank compounds or estimate binding or state populations. Other frozen geometry can vary, so the comparison will not isolate a single causal degree of freedom.','',
        '## Validation and planned comparison','',
        'All 44 inputs passed file provenance, molecular graph and 3D stereochemistry, amide assignment/planarity, trans-secondary-amide, fixed Cys CA/CB anchor, rigid-amide and Meeko graph roundtrip checks. Every assignment is represented. Candidate 6/39 provenance aliases are retained rather than counted as independent products.','',
        '**225 planned jobs / 3,250 searches:** 100 searches per product per seed across five fresh seeds (3,000), plus 50 native-reference searches per seed (250). Product budgets are divided equally by amide assignment, then among its input members; integer remainders rotate by seed. The original validated receptor, grids and scoring/search limits must remain shared.','',
        '[Input manifest](ensemble.json) · [Input index](member_index.csv) · [Docking plan](docking_plan.csv) · [Validation](validation.json)','',
        '**Next step: execute the balanced ensemble docking comparison against 9BC2 alongside the native control, then assess cross-seed pose consistency before prioritizing candidates.**','']
    (folder/'report.md').write_text('\n'.join(lines))
    validation['report_sha256']=sha(folder/'report.md');save_json(folder/'validation.json',validation)
    print(json.dumps({k:v for k,v in validation.items() if k!='checked_members'}))


if __name__=='__main__':main()
