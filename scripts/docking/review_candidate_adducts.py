"""Audit candidate chemistry and prepared inputs, without changing or docking them."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import Draw
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from rdkit.Chem.rdMolTransforms import GetDihedralDeg
from meeko import PDBQTMolecule, RDKitMolCreate

from prepare_candidate_adducts import plain_smiles, michael_sites
from peptide_geometry import rotatable_amides
from run_redocking import ROOT, save_json, write_csv

ADAMANTANE = Chem.MolFromSmiles('C1C2CC3CC1CC(C2)C3')
SOURCES = {
    'reaction': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC5308545/',
    'tetrazole': 'https://pmc.ncbi.nlm.nih.gov/articles/PMC3640829/',
    'piperazine': 'https://pubs.rsc.org/en/content/articlehtml/2022/ra/d2ra03761k',
    'stereo': 'https://www.rdkit.org/docs/RDKit_Book.html#identification-of-potential-stereoatoms-stereobonds',
    'alerts': 'https://github.com/rdkit/rdkit/blob/master/Code/GraphMol/FilterCatalog/README',
    'amide': 'https://www.sciencedirect.com/science/article/abs/pii/S0040403918306361',
    'gpu_atom_types': 'https://raw.githubusercontent.com/forlilab/AutoDock-GPU/v1.6/host/src/processligand.cpp',
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def catalog(name):
    params = FilterCatalogParams()
    params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
    return FilterCatalog(params)


def alert_details(mol, filters):
    return [{'name': entry.GetDescription(),
             'matches': [[p.target for p in match.atomPairs] for match in entry.GetFilterMatches(mol)]}
            for entry in filters.GetMatches(mol)]


def basic_amines(mol):
    """Flag plausible aliphatic bases; this is not a pKa calculation."""
    result = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 7 or atom.GetIsAromatic() or atom.GetFormalCharge():
            continue
        if any(b.GetBondType() != Chem.BondType.SINGLE for b in atom.GetBonds()):
            continue
        neighbors = list(atom.GetNeighbors())
        if any(a.GetAtomicNum() != 6 or a.GetIsAromatic() for a in neighbors):
            continue
        conjugated = any(any(b.GetBondType() == Chem.BondType.DOUBLE and
                             b.GetOtherAtom(a).GetAtomicNum() in (7, 8, 16)
                             for b in a.GetBonds()) for a in neighbors)
        if not conjugated:
            result.append(atom.GetIdx())
    return result


def stereo_review(mol):
    original = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=True))
    modern = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))
    # Modern perception also reports dependent bridgehead descriptors in the
    # standard adamantane cage. Its rigid topology is not four independent
    # unresolved stereocenters. Keep these in the audit, separately from genuine
    # additional dependent ring stereochemistry outside that exact cage graph.
    cage = {i for match in mol.GetSubstructMatches(ADAMANTANE) for i in match}
    extra = [i for i, code in modern.items() if code == '?' and i not in original and i not in cage]
    cage_dependent = [i for i, code in modern.items() if code == '?' and i not in original and i in cage]
    return {'unspecified_centers': [i for i, code in original.items() if code == '?'],
            'additional_dependent_ring_sites': extra, 'topology_fixed_adamantane_sites': cage_dependent}


def chemical_features(mol):
    sites = michael_sites(mol)
    tetrazoles = [list(ring) for ring in mol.GetRingInfo().AtomRings()
                 if len(ring) == 5 and sum(mol.GetAtomWithIdx(i).GetAtomicNum() == 7 for i in ring) == 4
                 and any(mol.GetAtomWithIdx(i).GetTotalNumHs() for i in ring)]
    matches = lambda query: [list(m) for m in mol.GetSubstructMatches(Chem.MolFromSmarts(query))]
    beta_hetero = [[site[0], a.GetIdx()] for site in sites
                  for a in mol.GetAtomWithIdx(site[0]).GetNeighbors()
                  if a.GetIdx() != site[1] and a.GetAtomicNum() in (7, 8, 16)]
    return {'sites': [list(s) for s in sites], 'basic_amine_indices': basic_amines(mol),
            'acidic_tetrazole_rings': tetrazoles, 'carboxylic_acids': matches('[C](=[O])-[O;H1]'),
            'free_thiols': matches('[S;H1]'), 'hydrazides': matches('[C](=[O])-[N]-[N]'),
            'N_methylene_O': matches('[N]-[CH2]-[O]'),
            'hemiaminals': matches('[N]-[C;X4](-[O;H1])'),
            'beta_heteroatom_substitution': beta_hetero, **stereo_review(mol)}


def grid_type(atom_type):
    # AutoDock-GPU v1.6 init_liganddata/set_liganddata_typeid: CGx defaults
    # to the carbon map; Gx glue pseudoatoms ignore maps by default.
    if len(atom_type) == 3 and atom_type.startswith('CG') and atom_type[2].isdigit():
        return 'C'
    if len(atom_type) == 2 and atom_type[0] == 'G' and atom_type[1].isdigit():
        return None
    return atom_type


def inspect_geometry(folder, variant, parent, reference_positions, reference_ids, grids):
    product = Chem.SDMolSupplier(str(folder / 'adduct_start.sdf'))[0]
    if product is None:
        raise ValueError('Unreadable 3D product')
    n = parent.GetNumAtoms()
    site = json.loads(variant['site_atom_indices'])
    beta, alpha = site[:2]
    xyz = product.GetConformer().GetPositions()
    issues = []
    for bond in parent.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        actual = product.GetBondBetweenAtoms(i, j)
        expected = Chem.BondType.SINGLE if {i, j} == {beta, alpha} else bond.GetBondType()
        if actual is None or actual.GetBondType() != expected:
            issues.append('unexpected_parent_bond_change')
    if product.GetNumAtoms() != n + 3 or product.GetNumBonds() != parent.GetNumBonds() + 3:
        issues.append('incorrect_atom_or_bond_balance')
    for i in range(n):
        original, actual = parent.GetAtomWithIdx(i), product.GetAtomWithIdx(i)
        if (original.GetAtomicNum(), original.GetFormalCharge()) != (actual.GetAtomicNum(), actual.GetFormalCharge()):
            issues.append('parent_atom_changed')
        if actual.GetTotalNumHs() != original.GetTotalNumHs() + (i == alpha):
            issues.append('incorrect_hydrogen_balance')
    if product.GetBondBetweenAtoms(n + 2, beta) is None:
        issues.append('missing_intended_sulfur_bond')
    if plain_smiles(product) != variant['product_smiles']:
        issues.append('product_smiles_mismatch')
    stereo3d = Chem.Mol(product)
    Chem.AssignStereochemistryFrom3D(stereo3d, replaceExistingTags=True)
    if plain_smiles(stereo3d) != plain_smiles(product):
        issues.append('3D_stereochemistry_mismatch')
    anchor_error = float(np.max(np.abs(xyz[[n, n+1]] - reference_positions[reference_ids])))
    if anchor_error > 0.00011:
        issues.append('protein_anchor_mismatch')
    sulfur_length = float(np.linalg.norm(xyz[n+2] - xyz[beta]))
    if not 1.65 <= sulfur_length <= 2.05:
        issues.append('sulfur_beta_bond_length')
    cis = []
    for carbon, oxygen, nitrogen in product.GetSubstructMatches(Chem.MolFromSmarts('[C](=[O])-[N;H1]')):
        if product.GetBondBetweenAtoms(carbon, nitrogen).IsInRing():
            continue
        left = [a.GetIdx() for a in product.GetAtomWithIdx(carbon).GetNeighbors() if a.GetIdx() not in (oxygen, nitrogen)]
        right = [a.GetIdx() for a in product.GetAtomWithIdx(nitrogen).GetNeighbors() if a.GetIdx() != carbon]
        if left and right:
            ids = [left[0], carbon, nitrogen, right[0]]
            angle = GetDihedralDeg(product.GetConformer(), *ids)
            if abs(angle) < 30:
                cis.append({'indices': ids, 'degrees': angle})
    distances = Chem.GetDistanceMatrix(product)
    pt = Chem.GetPeriodicTable()
    clashes = []
    for i in range(product.GetNumAtoms()):
        for j in range(i):
            if distances[i, j] < 3:
                continue
            d = float(np.linalg.norm(xyz[i]-xyz[j]))
            threshold = 0.60*(pt.GetRvdw(product.GetAtomWithIdx(i).GetAtomicNum()) + pt.GetRvdw(product.GetAtomWithIdx(j).GetAtomicNum()))
            if d < threshold:
                clashes.append({'indices': [i, j], 'distance': d, 'threshold': threshold})
    if clashes:
        issues.append('severe_intraligand_overlap')
    pdbqt = folder / 'adduct_flex.pdbqt'
    reconstructed = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(pdbqt)), keep_flexres=True)
    if len(reconstructed) != 1 or reconstructed[0] is None or plain_smiles(Chem.RemoveHs(reconstructed[0])) != plain_smiles(product):
        issues.append('pdbqt_graph_or_stereo_mismatch')
    if rotatable_amides(pdbqt):
        issues.append('rotatable_amide')
    atoms = [l.split() for l in pdbqt.read_text().splitlines() if l.startswith(('ATOM ', 'HETATM '))]
    atom_types = sorted({a[-1] for a in atoms})
    missing_maps = [t for t in atom_types if grid_type(t) is not None
                    and not (grids / f'receptor_rigid.{grid_type(t)}.map').exists()]
    if missing_maps:
        issues.append('missing_grid_atom_type')
    return {'technical_issues': sorted(set(issues)), 'cis_secondary_amides': cis,
            'sulfur_beta_distance_angstrom': sulfur_length, 'max_anchor_coordinate_error_angstrom': anchor_error,
            'severe_heavy_atom_overlaps': clashes, 'pdbqt_atom_types': atom_types,
            'uses_flexible_ring_closure': any(t.startswith('CG') for t in atom_types),
            'missing_maps': missing_maps, 'partial_charge_sum': sum(float(a[-2]) for a in atoms)}


def recommendation(features, variants, original_statuses):
    reasons = []
    if not features['sites']:
        return 'separate_method_review', ['No carbonyl-Michael site; do not force this attachment']
    if features['unspecified_centers']:
        reasons.append('Unspecified parent stereochemistry')
    if features['additional_dependent_ring_sites']:
        reasons.append('Additional unresolved dependent ring stereochemistry')
    if len(features['sites']) > 1:
        reasons.append('Multiple electrophile sites; choose or explicitly compare mono-adduct routes')
    if 'held_for_review' in original_statuses:
        reasons.append('Existing product hold remains')
    if features['basic_amine_indices']:
        reasons.append('Evaluate neutral/protonated amine microstates at the selected pH')
    if features['acidic_tetrazole_rings']:
        reasons.append('Evaluate tetrazolate/prototropic states; neutral-only input is insufficient')
    if features['carboxylic_acids']:
        reasons.append('Evaluate carboxylate state at the selected pH')
    if any(v['geometry_checks']['cis_secondary_amides'] for v in variants):
        reasons.append('Frozen cis-like secondary amide; prepare and compare supported rotamers')
    if any(v['geometry_checks'].get('uses_flexible_ring_closure', False) for v in variants):
        reasons.append('Flexible-ring closure is outside the native benchmark; add explicit closure validation')
    if features['free_thiols']:
        reasons.append('Additional thiol reactivity/intramolecular reaction needs review')
    if features['N_methylene_O'] or features['hemiaminals']:
        reasons.append('N,O-acetal/hemiaminal stability requires chemistry review')
    if features['hydrazides']:
        reasons.append('Hydrazide N-N chemistry and protonation need separate assessment')
    if features['beta_heteroatom_substitution']:
        reasons.append('Beta heteroatom substitution changes the reference-warhead electronics')
    if any(v['geometry_checks']['technical_issues'] for v in variants):
        reasons.append('Prepared-input technical checks failed')
    if not variants and 'held_for_review' not in original_statuses:
        reasons.append('No checked 3D variant exists')
    return ('defer_pending_preparation' if reasons else 'consider_for_pilot'), reasons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--preparation', default='runs/2026-12-12_03-20-53.983620Z/docking_readiness/adducts/2026-12-18_02-01-20.116738Z')
    args = parser.parse_args()
    prep = ROOT / args.preparation
    manifest_path = prep / 'preparation.json'
    manifest = json.loads(manifest_path.read_text())
    if manifest['status'] != 'complete' or manifest['docking_performed']:
        raise ValueError('Expected completed, undocked candidate preparation')
    for p, expected in manifest['input_sha256'].items():
        if sha(ROOT / p) != expected:
            raise ValueError('Preparation input changed: ' + p)
    for p, expected in manifest['output_sha256'].items():
        if sha(prep / p) != expected:
            raise ValueError('Preparation output changed: ' + p)
    source = ROOT / manifest['configuration']['run_dir'] / 'screening_candidates.csv'
    with source.open() as handle:
        candidates = list(csv.DictReader(handle))
    with (prep / 'adduct_review.csv').open() as handle:
        products = list(csv.DictReader(handle))
    reference_dir = ROOT / 'tools/9BC2/redocking'
    reference = Chem.SDMolSupplier(str(reference_dir / 'native_adduct_bound.sdf'))[0]
    with (reference_dir / 'native_atom_mapping.csv').open() as handle:
        mapping = list(csv.DictReader(handle))
    reference_ids = [int(next(r for r in mapping if r['role']=='cysteine_anchor' and r['atom_name']==name)['rdkit_index'])
                     for name in ('CA', 'CB')]
    filters = {name: catalog(name) for name in ('BRENK', 'PAINS')}
    stamp = datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    out = prep / 'reviews' / stamp
    out.mkdir(parents=True)
    candidate_rows, variant_rows = [], []
    for c in candidates:
        mol = Chem.MolFromSmiles(c['canonical_smiles'])
        features = chemical_features(mol)
        entries = [r for r in products if r['candidate_index'] == c['candidate_index']]
        audited = []
        for entry in entries:
            if entry['status'] != 'prepared_pending_chemistry_review':
                continue
            check = inspect_geometry(prep / entry['variant_id'] / 'docking_input', entry, mol,
                                     reference.GetConformer().GetPositions(), reference_ids, reference_dir / 'grids')
            v = {'candidate_index': c['candidate_index'], 'variant_id': entry['variant_id'], 'geometry_checks': check,
                 'docking_authorized': False, 'docking_performed': False}
            audited.append(v)
            variant_rows.append(v)
        action, reasons = recommendation(features, audited, {r['status'] for r in entries})
        cautions = []
        if float(c['molecular_weight']) > 500:
            cautions.append('Parent MW >500; context flag, not exclusion')
        if int(c['rotatable_bonds']) > 8:
            cautions.append('High parent flexibility; context flag, not exclusion')
        if features['sites'] and any(mol.GetAtomWithIdx(s[0]).GetTotalNumHs() < 2 or
                                     mol.GetAtomWithIdx(s[1]).GetTotalNumHs() < 1 for s in features['sites']):
            cautions.append('Substituted acceptor; retain all enumerated product stereoisomers')
        candidate_rows.append({'candidate_index': c['candidate_index'], 'recommendation': action,
                               'reasons': '; '.join(reasons), 'cautions': '; '.join(cautions),
                               'prepared_variant_count': len(audited), 'total_product_hypotheses': sum(bool(r['variant_id']) for r in entries),
                               'canonical_smiles': c['canonical_smiles'], 'features': features,
                               'brenk_matches': alert_details(mol, filters['BRENK']),
                               'pains_matches': alert_details(mol, filters['PAINS']),
                               'original_review_flags': c['review_flags'], 'original_brenk_alerts': c['brenk_alerts'],
                               'parent_MW': c['molecular_weight'], 'parent_rotatable_bonds': c['rotatable_bonds'],
                               'protonation_assessment': 'Qualitative functional-group review; no measured/predicted candidate pKa or fixed assay pH',
                               'docking_authorized': False, 'docking_performed': False})
    for filename, rows in [('candidate_review.csv', candidate_rows), ('variant_review.csv', variant_rows)]:
        write_csv(out / filename, [{k: json.dumps(v) if isinstance(v, (dict, list)) else v for k, v in r.items()} for r in rows])
    counts = Counter(r['recommendation'] for r in candidate_rows)
    pilot = [r for r in candidate_rows if r['recommendation']=='consider_for_pilot']
    summary = {'status': 'complete', 'review_scope': 'Chemistry/input audit only; recommendation for user decision, not docking authorization',
               'preparation': str(prep.relative_to(ROOT)), 'preparation_sha256': sha(manifest_path),
               'candidate_count': len(candidate_rows), 'audited_3D_variants': len(variant_rows),
               'candidate_recommendations': dict(counts), 'pilot_candidate_ids': [int(r['candidate_index']) for r in pilot],
               'pilot_variant_count': sum(r['prepared_variant_count'] for r in pilot),
               'docking_authorized': False, 'docking_performed': False, 'rdkit_version': rdBase.rdkitVersion,
               'review_script_sha256': sha(__file__), 'sources': SOURCES,
               'limitations': ['No experimental reactivity, stability, binding or candidate pKa measurements',
                               'No selected assay pH; microstate recommendations are conditional',
                               'No candidate docking, receptor-fit assessment, potency ranking or exclusion',
                               'Single frozen amide/conformer model per stereoisomer; pilot status does not establish conformational completeness',
                               'Dependent adamantane bridgehead descriptors retained as topology-fixed audit entries, not independently enumerated'],
               'candidate_records': candidate_rows, 'variant_records': variant_rows}
    lines = ['# Chemistry review before candidate docking', '',
             '**No candidate docking is authorized or performed by this review. Original inputs are unchanged.**', '',
             '| Recommendation | Candidates | Prepared variants |', '| --- | ---: | ---: |']
    for name in ('consider_for_pilot', 'defer_pending_preparation', 'separate_method_review'):
        group = [r for r in candidate_rows if r['recommendation']==name]
        lines.append(f"| {name} | {len(group)} | {sum(r['prepared_variant_count'] for r in group)} |")
    lines += ['', '**Candidates reasonable to consider for a first pilot:** ' + ', '.join(r['candidate_index'] for r in pilot) + '.', '',
              'These have one amide-Michael site, no detected unresolved non-cage parent stereo, no identified strong acid/free aliphatic base requiring a different microstate, and no flagged technical defect or frozen cis-like secondary amide. This is a computational chemistry recommendation, not proof of reactivity or a drug-quality classification. Substituted acceptors retain every prepared stereoisomer. All existing alerts remain attached.', '',
              '## Findings that change the initial preparation assessment', '',
              '- **1:** the acylurea region contains a secondary amide frozen near 4 degrees. Planarity alone passed preparation, but a cis-like rotamer needs a supported alternative before comparison; it is not declared chemically impossible.',
              '- **8:** Meeko opened the seven-membered diazepane with CG0/G0 closure pseudoatoms. AutoDock-GPU v1.6 supports those types (CG0 uses C; G0 needs no map), so absent literal CG0/G0 map files are not a defect. Defer from the simple pilot until ring-closure evaluation is added; that branch was not exercised by 9BC2 native recovery.',
              '- **5, 20, 26:** free aliphatic amines require a pH-dependent neutral/protonated-state assessment. Do not assume the neutral supplied SMILES is the only relevant state.',
              '- **20:** modern stereo perception additionally finds unresolved relative stereochemistry on the disubstituted cyclohexane. The earlier legacy-center check missed this.',
              '- **45:** the acidic tetrazole requires tetrazolate/tautomer assessment. Both newly generated adduct stereoisomers remain separate.',
              '- **27:** N–CH2–O functionality merits stability review. **50:** the actual structure contains an acylhydrazide N–N bond; its catalog label `Oxygen-nitrogen_single_bond` is not a literal description of the matched atoms. Both need chemistry assessment.',
              '- **43:** the beta carbon is directly attached to pyrrolic nitrogen; the activated-alkene electronics are not a plain alkyl-substituted acrylamide. Defer rather than treating the motif match alone as transfer validation.',
              '- Existing holds remain for unspecified parent stereo, candidate 9’s competing sites, and candidate 24’s non-amide/beta-dicarbonyl chemistry. Candidate 40 also has a free thiol; candidate 25 has a hemiaminal.', '',
              '## All candidate decisions', '', '| Candidate | Recommendation | Prepared variants | Reason / caution |', '| --- | --- | ---: | --- |']
    for r in candidate_rows:
        lines.append(f"| {r['candidate_index']} | {r['recommendation']} | {r['prepared_variant_count']} | {r['reasons'] or 'No additional blocker identified'}{'; '+r['cautions'] if r['cautions'] else ''} |")
    lines += ['', '## Evidence and limits', '',
              'Every saved source/output hash was verified before review. The audit independently checks product atom/bond/hydrogen balance, the intended sulfur link, 3D stereochemistry, Meeko graph reconstruction, fixed amides, protein-anchor coordinates, sulfur bond length, severe intraligand overlap, and grid atom-type coverage. Variant-level details are in `variant_review.csv` and `summary.json`. Initial conformer contacts with the receptor are not used as a fit gate: those coordinates are undocked starts.', '',
              'A Michael-acceptor catalog alert is expected for the intended electrophile. No PAINS/Brenk alert is treated here as a potency measurement or an automatic exclusion. Long chains, parent mass, and flexibility are context flags; no oral-drug cutoff or NLL-based potency ranking is imposed.', '',
              'Modern stereo perception reports dependent bridgehead sites in the standard adamantane cage as well as genuine additional relative ring stereo. The known rigid adamantane topology is recorded separately; those cage descriptors are not blindly enumerated as independent stereoisomers. No ambiguity outside that exact cage is waived.', '',
              'Protonation assessment is qualitative. No candidate-specific pKa, assay pH, reaction rate, stability measurement, or microstate population is claimed. The pilot list still uses one frozen amide/conformer model per stereoisomer; later comparisons should account for preparation sensitivity. A known native-reference recovery result does not establish candidate affinity.', '',
              '## Structure sheets', '',
              'Parent structures with candidate IDs and review routes: [1–18](parent_structures_1.svg), [19–36](parent_structures_2.svg), [37–54](parent_structures_3.svg). These sheet ranges are record positions; candidate IDs retain their original numbering.', '',
              '## Sources', '']
    lines += [f'- [{name}]({url})' for name, url in SOURCES.items()]
    (out / 'report.md').write_text('\n'.join(lines)+'\n')
    for page, start in enumerate(range(0, len(candidate_rows), 18), 1):
        group = candidate_rows[start:start+18]
        molecules = [Chem.MolFromSmiles(r['canonical_smiles']) for r in group]
        legends = [f"Candidate {r['candidate_index']}: {r['recommendation']}" for r in group]
        svg = Draw.MolsToGridImage(molecules, molsPerRow=3, subImgSize=(420, 280), legends=legends, useSVG=True)
        (out / f'parent_structures_{page}.svg').write_text(svg)
    summary['output_sha256'] = {str(p.relative_to(out)): sha(p) for p in out.iterdir() if p.is_file()}
    save_json(out / 'summary.json', summary)
    print(json.dumps({'output': str(out.relative_to(ROOT)), 'candidate_recommendations': dict(counts),
                      'pilot_candidate_ids': summary['pilot_candidate_ids'], 'pilot_variant_count': summary['pilot_variant_count'],
                      'docking_performed': False}), flush=True)


if __name__ == '__main__':
    main()
