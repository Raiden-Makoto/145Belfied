"""Identify rotatable amides in Meeko PDBQT torsion trees."""
from pathlib import Path
from meeko import PDBQTMolecule
from rdkit import Chem


def rotatable_amides(path):
    parsed = PDBQTMolecule.from_file(str(path))
    result = []
    branches = {frozenset(map(int, line.split()[1:3]))
                for line in Path(path).read_text().splitlines() if line.startswith('BRANCH ')}
    for key, smiles in parsed._pose_data['smiles'].items():
        molecule = Chem.MolFromSmiles(smiles)
        flat = parsed._pose_data['smiles_index_map'][key]
        serials = dict(zip(flat[::2], flat[1::2]))
        for carbon, oxygen, nitrogen in molecule.GetSubstructMatches(Chem.MolFromSmarts('[#6](=[#8])-[#7]')):
            pair = [serials[carbon+1], serials[nitrogen+1]]
            if frozenset(pair) in branches:
                result.append({'carbon_serial':pair[0], 'nitrogen_serial':pair[1]})
    return result


def torsion_bonds(path):
    """Return bonds by canonical SMILES indices, independent of PDBQT ordering."""
    parsed = PDBQTMolecule.from_file(str(path))
    if len(parsed._pose_data['smiles']) != 1:
        raise ValueError('Expected one tethered adduct')
    key = next(iter(parsed._pose_data['smiles']))
    flat = parsed._pose_data['smiles_index_map'][key]
    canonical_by_serial = dict(zip(flat[1::2],flat[::2]))
    return {frozenset(canonical_by_serial[int(serial)] for serial in line.split()[1:3])
            for line in Path(path).read_text().splitlines() if line.startswith('BRANCH ')}
