"""Diagnostic ablation: rerank the same 250 poses using receptor maps alone."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule,RDKitMolCreate

from run_redocking import ROOT,analysis_context,rank_distinct_poses,symmetry_rmsd,verify_benchmark_inputs,write_csv,save_json
from analyze_ranking import GridTerms,read_atoms


def main():
    ranking=json.loads((ROOT/'tools/2Q3Z/redocking/diagnostics/diagnosis.json').read_text())
    benchmark=ROOT/ranking['amide_control_benchmark'];state=json.loads(benchmark.read_text());verify_benchmark_inputs(state)
    directory=benchmark.parent;prep=ROOT/state['configuration']['preparation_dir'];settings=state['configuration']['evaluation']
    context=analysis_context(prep,settings);grid=GridTerms(prep/'grids');template_atoms=read_atoms(prep/'adduct_flex.pdbqt')
    out=directory/'receptor_map_ablation';out.mkdir(exist_ok=True)
    manifest={'status':'running','benchmark':str(benchmark.relative_to(ROOT)),
        'benchmark_sha256':hashlib.sha256(benchmark.read_bytes()).hexdigest(),
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'method':'Rerank unchanged poses by receptor-map total; remove the entire internal-energy term; no fitted weights; fixed original clustering and acceptance threshold',
        'scope':'Diagnostic ablation only; excludes internal strain/self interactions and is not adopted as a screening score'}
    save_json(out/'ablation.json',manifest)
    summaries=[];pose_rows=[]
    for seed in state['configuration']['seeds']:
        parsed=PDBQTMolecule.from_file(str(directory/'raw'/f'seed_{seed}.dlg'),is_dlg=True)
        mol=Chem.RemoveHs(RDKitMolCreate.from_pdbqt_mol(parsed,keep_flexres=True)[0]);match=mol.GetSubstructMatch(context['native'],useChirality=True)
        coordinates=[c.GetPositions()[list(match)] for c in mol.GetConformers()];scores=[]
        for i,positions in enumerate(parsed._positions):
            atoms=[dict(a,xyz=pos) for a,pos in zip(template_atoms,positions)]
            score=float(grid.terms(atoms[2:]).sum());scores.append(score)
            pose_rows.append({'seed':seed,'pose_index':i+1,'original_score_kcal_mol':float(parsed._pose_data['free_energies'][i]),
                'receptor_map_score_kcal_mol':score,
                'ligand_rmsd_angstrom':symmetry_rmsd(coordinates[i],context['reference'],context['permutations'],context['ligand_indices'])})
        ranked,reps=rank_distinct_poses(coordinates,scores,context,settings['distinct_pose_rmsd_angstrom'])
        rmsd=lambda i:symmetry_rmsd(coordinates[i],context['reference'],context['permutations'],context['ligand_indices'])
        top=rmsd(ranked[0]);best=min(rmsd(i) for i in reps[:settings['top_poses']])
        summaries.append({'seed':seed,'top_ranked_rmsd_angstrom':top,'best_top5_rmsd_angstrom':best,
            'top1_within_2A':top<=settings['rmsd_threshold_angstrom'],'top5_passed':best<=settings['rmsd_threshold_angstrom']})
    write_csv(out/'pose_metrics.csv',pose_rows);write_csv(out/'seed_metrics.csv',summaries)
    manifest.update({'status':'complete','top1_successful_seeds':sum(r['top1_within_2A'] for r in summaries),
        'top5_successful_seeds':sum(r['top5_passed'] for r in summaries),'seed_results':summaries})
    save_json(out/'ablation.json',manifest)
    print(json.dumps(manifest,indent=2))


if __name__=='__main__':main()
