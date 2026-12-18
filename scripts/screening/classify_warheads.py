"""Structural reactivity-motif review; no activity or covalent reaction is inferred."""
import csv
import hashlib
import json
import sys
from pathlib import Path
from rdkit import Chem

ROOT=Path(__file__).resolve().parents[2]
PATTERNS={
    'acrylamide_like':'[#6]=[#6]-[#6](=[#8])-[#7]',
    'michael_acceptor_carbonyl':'[#6]=[#6]-[#6](=[#8])',
    'vinyl_sulfonyl':'[#6]=[#6]-[#16](=[#8])(=[#8])',
    'diazoketone_DON_like':'[#6](=[#8])-[#6]=[N+]=[N-]',
    'epoxide':'[O;r3]1[C;r3][C;r3]1',
    'nitrile':'[#6]#[#7]',
    'free_thiol':'[#16;H1]'}
QUERIES={name:Chem.MolFromSmarts(pattern) for name,pattern in PATTERNS.items()}


def classify(smiles):
    mol=Chem.MolFromSmiles(smiles)
    if mol is None:raise ValueError('Invalid candidate SMILES')
    matches={name:[list(match) for match in mol.GetSubstructMatches(query)] for name,query in QUERIES.items()}
    labels=[name for name,value in matches.items() if value]
    return {'motifs':';'.join(labels),'atom_matches':json.dumps(matches,sort_keys=True),
        'michael_reference_class_match':bool(matches['michael_acceptor_carbonyl']),
        'DON_reference_class_match':bool(matches['diazoketone_DON_like']),
        'route':'Michael-adduct chemistry review against 9BC2' if matches['michael_acceptor_carbonyl'] else 'Separate binding-mode/reactivity review',
        'status':'Structural motif only; reaction/adduct and binding mode unverified'}


def main():
    run=ROOT/'runs/2026-12-12_03-20-53.983620Z';source=run/'screening_candidates.csv'
    with source.open() as handle:candidates=list(csv.DictReader(handle))
    out=run/'docking_readiness';out.mkdir(exist_ok=True)
    rows=[{'candidate_index':r['candidate_index'],'canonical_smiles':r['canonical_smiles'],**classify(r['canonical_smiles'])} for r in candidates]
    with (out/'warhead_review.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    counts={name:sum(name in r['motifs'].split(';') for r in rows) for name in PATTERNS}
    report={'candidate_count':len(rows),'motif_counts':counts,'source':str(source.relative_to(ROOT)),
        'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'patterns':PATTERNS,'interpretation':'Motif membership does not establish reactivity, TG2 binding, or efficacy; labels overlap; no candidates are docked or excluded.'}
    (out/'warhead_review.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
