"""Build site-specific Michael product hypotheses; never infer activity or approval."""
import argparse
import csv
import hashlib
import itertools
import json
import sys
import tomllib
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdDepictor, rdMolAlign
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

from run_redocking import ROOT, save_json, write_csv
from validate_ranking import execute
from peptide_geometry import rotatable_amides

MICHAEL = Chem.MolFromSmarts('[C;!a]=[C;!a]-[C](=[O])')
AMIDE = Chem.MolFromSmarts('[C](=[O])-[N]')
METHOD_SOURCE = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5308545/'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def plain_smiles(mol):
    copy = Chem.Mol(mol)
    for atom in copy.GetAtoms():
        atom.SetAtomMapNum(0)
    # 3D/PDBQT reconstruction can attach tetrahedral tags to symmetric cage
    # atoms that are not stereocenters. Compare actual stereocenters only.
    centers = {i for i, _ in Chem.FindMolChiralCenters(copy, includeUnassigned=True)}
    for atom in copy.GetAtoms():
        if atom.GetIdx() not in centers:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return Chem.MolToSmiles(copy, isomericSmiles=True)


def mapped_smiles(mol):
    copy = Chem.Mol(mol)
    for i, atom in enumerate(copy.GetAtoms()):
        atom.SetAtomMapNum(i + 1)
    return Chem.MolToSmiles(copy, isomericSmiles=True)


def michael_sites(parent):
    """Indices are beta, alpha, carbonyl carbon, oxygen; one product per site."""
    return sorted(set(parent.GetSubstructMatches(MICHAEL)))


def make_product(parent, site):
    beta, alpha, carbonyl, oxygen = site
    if parent.GetBondBetweenAtoms(beta, alpha).GetBondType() != Chem.BondType.DOUBLE:
        raise ValueError('Michael site is not an alkene')
    product = Chem.RWMol(parent)
    n = parent.GetNumAtoms()
    # Atom maps distinguish otherwise equivalent cage branches in RDKit's
    # stereoperception. Keep the chemical graph unmapped until serialization.
    for atom in product.GetAtoms():
        atom.SetAtomMapNum(0)
    # Saturate the conjugated alkene, add sulfur at beta, protonate alpha.
    bond = product.GetBondBetweenAtoms(beta, alpha)
    bond.SetBondType(Chem.BondType.SINGLE)
    bond.SetStereo(Chem.BondStereo.STEREONONE)
    for i in (beta, alpha):
        atom = product.GetAtomWithIdx(i)
        atom.SetNumExplicitHs(parent.GetAtomWithIdx(i).GetTotalNumHs() + (i == alpha))
        atom.SetNoImplicit(True)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        for neighbor_bond in atom.GetBonds():
            neighbor_bond.SetBondDir(Chem.BondDir.NONE)
    for element in ('C', 'C', 'S'):
        atom = Chem.Atom(element)
        product.AddAtom(atom)
    product.AddBond(n, n + 1, Chem.BondType.SINGLE)
    product.AddBond(n + 1, n + 2, Chem.BondType.SINGLE)
    product.AddBond(n + 2, beta, Chem.BondType.SINGLE)
    result = product.GetMol()
    Chem.SanitizeMol(result)
    Chem.AssignStereochemistry(result, cleanIt=True, force=True)
    if Chem.GetFormalCharge(result) != Chem.GetFormalCharge(parent):
        raise ValueError('Michael addition changed formal charge')
    if len(Chem.GetMolFrags(result)) != 1:
        raise ValueError('Disconnected adduct')
    if result.GetAtomWithIdx(alpha).GetTotalNumHs() != parent.GetAtomWithIdx(alpha).GetTotalNumHs() + 1:
        raise ValueError('Incorrect alpha protonation')
    if result.GetAtomWithIdx(beta).GetTotalNumHs() != parent.GetAtomWithIdx(beta).GetTotalNumHs():
        raise ValueError('Incorrect beta hydrogen count')
    return result


def product_variants(parent, site):
    """Enumerate new carbon centers only; retain unspecified parent centers."""
    product = make_product(parent, site)
    parent_centers = dict(Chem.FindMolChiralCenters(parent, includeUnassigned=True))
    new_centers = [i for i, code in Chem.FindMolChiralCenters(product, includeUnassigned=True)
                   if i < parent.GetNumAtoms() and i not in parent_centers]
    if len(new_centers) > 6:
        raise ValueError('New stereocenter enumeration exceeds explicit limit')
    seen = set()
    for bits in itertools.product((Chem.ChiralType.CHI_TETRAHEDRAL_CW,
                                   Chem.ChiralType.CHI_TETRAHEDRAL_CCW), repeat=len(new_centers)):
        variant = Chem.Mol(product)
        for i, tag in zip(new_centers, bits):
            variant.GetAtomWithIdx(i).SetChiralTag(tag)
        Chem.AssignStereochemistry(variant, cleanIt=True, force=True)
        key = Chem.MolToSmiles(variant)
        if key not in seen:
            seen.add(key)
            yield variant, new_centers


def amide_dihedrals(mol):
    result = []
    for carbon, oxygen, nitrogen in mol.GetSubstructMatches(AMIDE):
        left = [a.GetIdx() for a in mol.GetAtomWithIdx(carbon).GetNeighbors()
                if a.GetIdx() not in (oxygen, nitrogen) and a.GetAtomicNum() > 1]
        right = [a.GetIdx() for a in mol.GetAtomWithIdx(nitrogen).GetNeighbors()
                 if a.GetIdx() != carbon and a.GetAtomicNum() > 1]
        if left and right:
            result.append([left[0], carbon, nitrogen, right[0]])
    return result


def embed_product(product, reference, anchor_ids, settings):
    """Use only protein CA/CB coordinates; no bound ligand coordinates."""
    expected = plain_smiles(product)
    failures = []
    for attempt in range(settings['embedding_attempts']):
        mol = Chem.AddHs(product)
        parameters = AllChem.ETKDGv3()
        parameters.randomSeed = settings['random_seed'] + attempt
        parameters.useRandomCoords = True
        parameters.maxIterations = settings['embedding_max_iterations']
        if AllChem.EmbedMolecule(mol, parameters) != 0:
            failures.append('embedding')
            continue
        rdMolAlign.AlignMol(mol, reference, atomMap=list(zip(anchor_ids[:2], settings['reference_anchor_indices'][:2])))
        for i, j in zip(anchor_ids[:2], settings['reference_anchor_indices'][:2]):
            mol.GetConformer().SetAtomPosition(i, reference.GetConformer().GetAtomPosition(j))
        properties = AllChem.MMFFGetMoleculeProperties(mol)
        if properties is None:
            raise ValueError('MMFF parameters unavailable')
        force = AllChem.MMFFGetMoleculeForceField(mol, properties)
        for i in anchor_ids[:2]:
            force.AddFixedPoint(i)
        dihedrals = amide_dihedrals(mol)
        for ids in dihedrals:
            angle = GetDihedralDeg(mol.GetConformer(), *ids)
            nearest = 180 if abs(angle) >= 90 else 0
            force.MMFFAddTorsionConstraint(*ids, False, nearest - 5, nearest + 5, 100)
        if force.Minimize(maxIts=settings['minimization_iterations']) != 0:
            failures.append('minimization_not_converged')
            continue
        stereo = Chem.RemoveHs(mol)
        Chem.AssignStereochemistryFrom3D(stereo, replaceExistingTags=True)
        if plain_smiles(stereo) != expected:
            failures.append('3D_stereochemistry_mismatch')
            continue
        angles = [GetDihedralDeg(mol.GetConformer(), *ids) for ids in dihedrals]
        if any(min(abs(v), abs(180 - abs(v))) > 10 for v in angles):
            failures.append('nonplanar_amide')
            continue
        return mol, {'embedding_seed': settings['random_seed'] + attempt,
                     'mmff_converged': True, 'amide_angles_degrees': angles,
                     'previous_attempt_failures': failures}
    raise ValueError('No checked independent conformer: ' + ', '.join(failures))


def prepare_variant(product, folder, reference, protein, anchor_ids, site, settings):
    folder.mkdir(parents=True)
    mol, checks = embed_product(product, reference, anchor_ids, settings)
    sdf = folder / 'adduct_start.sdf'
    writer = Chem.SDWriter(str(sdf))
    writer.write(mol)
    writer.close()
    raw = folder / 'raw'
    raw.mkdir()
    # Held multisite parents never reach this function. Check that Meeko's
    # SMARTS selects exactly the intended appended anchor and reaction site.
    tether = '[#6]-[#6]-[#16]-[#6]-[#6]-[#6](=[#8])'
    query = Chem.MolFromSmarts(tether)
    matches = mol.GetSubstructMatches(query)
    wanted = tuple(anchor_ids) + tuple(site[:3]) + (site[3],)
    if matches != (wanted,):
        raise ValueError('Tether SMARTS does not uniquely identify intended reaction site')
    execute(['mk_prepare_ligand.py', '-i', str(sdf), '--receptor', str(protein),
             '--rec_residue', 'A:CYS:277', '--tether_smarts', tether,
             '--tether_smarts_indices', '1', '2', '--rigidify_bonds_smarts', '[#6](=[#8])-[#7]',
             '--rigidify_bonds_indices', '1', '3', '-o', str(folder / 'adduct_flex.pdbqt')],
            ROOT, raw / 'meeko.log')
    path = folder / 'adduct_flex.pdbqt'
    if rotatable_amides(path):
        raise ValueError('Meeko retained a rotatable amide')
    parsed = PDBQTMolecule.from_file(str(path))
    recovered = RDKitMolCreate.from_pdbqt_mol(parsed, keep_flexres=True)
    if len(recovered) != 1 or recovered[0] is None:
        raise ValueError('Could not reconstruct tethered product')
    roundtrip = Chem.RemoveHs(recovered[0])
    if plain_smiles(roundtrip) != plain_smiles(product):
        raise ValueError('Meeko changed product graph or stereochemistry')
    checks.update({'graph_and_stereo_roundtrip': True, 'all_amides_rigid': True,
                   'unique_tether_site': True, 'sdf_sha256': digest(sdf),
                   'pdbqt_sha256': digest(path)})
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config', default='runs/adducts.toml')
    args = parser.parse_args()
    config_path = (ROOT / args.config).resolve()
    config = tomllib.loads(config_path.read_text())
    run = ROOT / config['run_dir']
    source = run / 'screening_candidates.csv'
    review = run / 'docking_readiness/warhead_review.json'
    review_state = json.loads(review.read_text())
    if review_state['source_sha256'] != digest(source):
        raise ValueError('Candidate table changed since warhead review')
    active_path = ROOT / 'tools/docking/active_reference.json'
    active = json.loads(active_path.read_text())
    if active['entry'] != '9BC2' or digest(ROOT / active['benchmark']) != active['benchmark_sha256']:
        raise ValueError('Expected verified 9BC2 reference')
    benchmark = json.loads((ROOT / active['benchmark']).read_text())
    if not benchmark['passed']:
        raise ValueError('Reference native benchmark did not pass')
    preparation = ROOT / benchmark['configuration']['preparation_dir']
    protein = preparation / 'protein_H.pdb'
    native_path = preparation / 'native_adduct_bound.sdf'
    if digest(native_path) != benchmark['input_sha256'][str(native_path.relative_to(ROOT))]:
        raise ValueError('Reference native adduct changed')
    reference = Chem.SDMolSupplier(str(native_path), removeHs=False)[0]
    with (preparation / 'native_atom_mapping.csv').open() as handle:
        mapping = list(csv.DictReader(handle))
    reference_anchor_indices = [int(next(r for r in mapping if r['role'] == 'cysteine_anchor'
                                         and r['atom_name'] == name)['rdkit_index']) for name in ('CA', 'CB', 'SG')]
    settings = dict(config['geometry'], reference_anchor_indices=reference_anchor_indices)
    stamp = datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    out = run / 'docking_readiness/adducts' / stamp
    out.mkdir(parents=True)
    inputs = {str(p.relative_to(ROOT)): digest(p) for p in
              [source, review, config_path, active_path, native_path, protein, Path(__file__)]}
    manifest = {'status': 'preparing', 'created_at_utc': stamp, 'reference': '9BC2',
                'input_sha256': inputs, 'configuration': config,
                'rdkit_version': rdBase.rdkitVersion, 'method_source': METHOD_SOURCE,
                'assumptions': ['Neutral keto thioether product; no reactivity or binding claim',
                                'Input protonation/tautomer retained; no pH-state enumeration',
                                'Cysteine CA/CB/SG cap follows validated tethered model',
                                'Only new stereocenters enumerated; unspecified parent centers held',
                                'Existing screening flags retained; no automatic chemistry approval'],
                'docking_performed': False, 'candidates_excluded': 0}
    save_json(out / 'preparation.json', manifest)
    with source.open() as handle:
        candidates = list(csv.DictReader(handle))
    rows = []
    products_writer = Chem.SDWriter(str(out / 'product_hypotheses.sdf'))
    for candidate in candidates:
        parent = Chem.MolFromSmiles(candidate['canonical_smiles'])
        sites = michael_sites(parent)
        common = {'candidate_index': candidate['candidate_index'],
                  'parent_smiles': candidate['canonical_smiles'],
                  'screening_review_flags': candidate['review_flags'],
                  'parent_molecule_chembl_id': candidate['parent_molecule_chembl_id'],
                  'parent_activity_id': candidate['parent_activity_id'],
                  'parent_assay_chembl_id': candidate['parent_assay_chembl_id'],
                  'chemistry_approved': False, 'docking_performed': False}
        if not sites:
            rows.append(dict(common, variant_id='', status='separate_reactivity_review', site_count=0))
            continue
        unspecified = [i for i, code in Chem.FindMolChiralCenters(parent, includeUnassigned=True) if code == '?']
        for site_number, site in enumerate(sites, 1):
            for stereo_number, (product, new_centers) in enumerate(product_variants(parent, site), 1):
                variant_id = f"candidate_{int(candidate['candidate_index']):03d}_site_{site_number:02d}_stereo_{stereo_number:02d}"
                reasons = []
                if unspecified:
                    reasons.append('unspecified_parent_stereochemistry')
                if len(sites) > 1:
                    reasons.append('multiple_reaction_sites')
                if not any(a.GetAtomicNum() == 7 for a in parent.GetAtomWithIdx(site[2]).GetNeighbors()):
                    reasons.append('non_amide_Michael_acceptor')
                row = dict(common, variant_id=variant_id, site_count=len(sites),
                           site_number=site_number, site_atom_indices=json.dumps(site),
                           new_stereocenter_indices=json.dumps(new_centers),
                           unspecified_parent_indices=json.dumps(unspecified),
                           product_smiles=plain_smiles(product), mapped_product_smiles=mapped_smiles(product),
                           review_reasons=';'.join(reasons),
                           status='held_for_review' if reasons else 'prepared_pending_chemistry_review')
                depiction = Chem.Mol(product)
                depiction.SetProp('_Name', variant_id)
                for key, value in row.items():
                    depiction.SetProp(key, str(value))
                rdDepictor.Compute2DCoords(depiction)
                products_writer.write(depiction)
                folder = out / variant_id
                folder.mkdir()
                n = parent.GetNumAtoms()
                atom_map = [{'rdkit_index': i, 'atom_map_number': i + 1,
                             'role': 'ligand' if i < n else 'cysteine_anchor',
                             'parent_atom_index': i if i < n else None,
                             'anchor_name': '' if i < n else ('CA', 'CB', 'SG')[i - n]}
                            for i in range(product.GetNumAtoms())]
                save_json(folder / 'atom_mapping.json', atom_map)
                if not reasons:
                    try:
                        row['geometry_checks'] = prepare_variant(product, folder / 'docking_input', reference,
                                                                protein, [n, n + 1, n + 2], site, settings)
                    except Exception as error:
                        row['status'] = 'preparation_failed'
                        row['error'] = str(error)
                save_json(folder / 'variant.json', row)
                rows.append(row)
    products_writer.close()
    fields = list(dict.fromkeys(k for row in rows for k in row))
    write_csv(out / 'adduct_review.csv', [
        {k: json.dumps(row.get(k, '')) if isinstance(row.get(k), dict) else row.get(k, '') for k in fields}
        for row in rows])
    counts = Counter(r['status'] for r in rows)
    manifest.update(status='complete_with_errors' if counts['preparation_failed'] else 'complete',
                    candidate_count=len(candidates), michael_candidate_count=sum(bool(michael_sites(Chem.MolFromSmiles(r['canonical_smiles']))) for r in candidates),
                    product_variant_count=sum(bool(r['variant_id']) for r in rows),
                    record_status_counts=dict(counts),
                    output_sha256={str(p.relative_to(out)): digest(p) for p in out.rglob('*')
                                   if p.is_file() and p.name != 'preparation.json' and 'raw' not in p.parts})
    save_json(out / 'preparation.json', manifest)
    print(json.dumps({'output_dir': str(out.relative_to(ROOT)), **{k: manifest[k] for k in
                     ('status', 'candidate_count', 'michael_candidate_count', 'product_variant_count', 'record_status_counts')}}), flush=True)
    return 1 if counts['preparation_failed'] else 0


if __name__ == '__main__':
    sys.exit(main())
