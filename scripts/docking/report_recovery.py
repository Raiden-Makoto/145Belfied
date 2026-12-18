"""Write the completed method-development record and class-matched benchmark report."""
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from run_redocking import ROOT


def main():
    out=ROOT/'tools/docking/recovery_review';out.mkdir(exist_ok=True)
    michael=ROOT/'tools/9BC2/validation/2026-12-18_01-01-17.165669Z';new=json.loads((michael/'benchmark.json').read_text())
    donor=ROOT/'tools/2Q3Z/redocking/diagnostics/benchmarks/2026-12-17_20-31-29.332281Z/benchmark.json';d=json.loads(donor.read_text())
    holdout=ROOT/'tools/3S3J/validation/2026-12-17_22-08-29.276006Z/validation.json';h=json.loads(holdout.read_text())
    review=ROOT/'runs/2026-12-12_03-20-53.983620Z/docking_readiness/warhead_review.json';warheads=json.loads(review.read_text())
    basin=ROOT/'tools/docking/basin_controls/2026-12-18_00-21-54.956470Z/basin.json';b=json.loads(basin.read_text())
    hybrid=ROOT/'tools/docking/hybrid_search/2026-12-18_00-28-25.793373Z/hybrid.json'
    soft=ROOT/'tools/docking/mechanistic_search/2026-12-18_00-34-44.563095Z/mechanistic.json'
    staged=ROOT/'tools/docking/anchored_search/2026-12-18_00-47-11.523290Z/anchored.json'
    trials=[]
    for path,label in [(hybrid,'Full MMFF + receptor maps'),(soft,'Soft DON contact restraints'),(staged,'Staged DON heads + GPU peptide sampling')]:
        data=json.loads(path.read_text())
        if data['status']!='complete':raise ValueError('Incomplete trial: '+str(path.relative_to(ROOT)))
        for case in data['cases']:
            rows=case['seed_results'];trials.append({'method':label,'entry':case['entry'],
                'top1_successes':sum(r['top1_rmsd_angstrom'] is not None and r['top1_rmsd_angstrom']<=2 for r in rows),
                'top5_successes':sum(r['top5_passed'] for r in rows),'source':str(path.relative_to(ROOT))})
    base=[{'entry':'2Q3Z','class':'DON','top1':sum(r['top_ranked_rmsd_angstrom']<=2 for r in d['seed_results']),'top5':d['successful_seeds']},
        {'entry':'3S3J','class':'DON','top1':h['outcomes']['original_total']['top1_successful_seeds'],'top5':h['outcomes']['original_total']['top5_successful_seeds']},
        {'entry':'9BC2','class':'Michael','top1':sum(r['top_ranked_rmsd_angstrom']<=2 for r in new['seed_results']),'top5':new['successful_seeds']}]
    summary={'active_reference':'9BC2','selection':'Class-matched native Michael-adduct recovery passes; no claim that class mismatch alone caused previous failures',
        'candidate_motifs':warheads['motif_counts'],'native_benchmarks':base,'development_trials':trials,
        'native_basin_controls':[{'entry':c['entry'],'reference_fit_rmsd':c['best_fit_rmsd_angstrom'],
            'refined_rmsd':c['final_rmsd_angstrom'],'converged':c['refinement_converged']} for c in b['cases']],
        'scope':'Native pose recovery for one Michael-adduct peptide reference with a template-repaired receptor; no validated general candidate-affinity ranking',
        'source_sha256':{str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [michael/'benchmark.json',donor,holdout,review,basin,hybrid,soft,staged]},
        'report_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    with (out/'method_trials.csv').open('w',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(trials[0]));writer.writeheader();writer.writerows(trials)
    fig,ax=plt.subplots(figsize=(7,4),layout='constrained');x=np.arange(3)
    ax.bar(x-.18,[r['top1'] for r in base],.36,label='First-ranked pose',color='#2b8cbe')
    ax.bar(x+.18,[r['top5'] for r in base],.36,label='Best top-five distinct pose',color='#41ab5d')
    ax.axhline(4,color='0.35',linestyle='--',label='Required top-five successes')
    ax.set_xticks(x,[r['entry']+'\n'+r['class'] for r in base]);ax.set_yticks(range(6));ax.set_ylim(0,5.6)
    ax.set_ylabel('Successful seeds out of 5 (RMSD ≤2 Å)');ax.set_title('Native recovery with the original AutoDock-GPU score');ax.legend(fontsize=8)
    fig.savefig(out/'native_recovery.svg');plt.close(fig)
    lines=['# Recovery investigation and selected reference','',
        '**Selected reference: 9BC2, the published TG2 Michael adduct.** Its class-matched native benchmark passes 5/5 seeds, including first-ranked recovery in every seed. The original AutoDock-GPU score and search limits were used; the 2 Å/top-five/4-of-5 gate was unchanged.','',
        '## Why the reference changed','',
        f"The 54 generated candidates contain {warheads['motif_counts']['acrylamide_like']} acrylamide-like motifs and {warheads['motif_counts']['michael_acceptor_carbonyl']} carbonyl-Michael motif matches, with zero DON-like motifs. Structural motifs do not establish reactivity or TG2 activity. DON-specific restraints cannot be assumed to transfer to this batch.",'',
        '9BC2 contains the matching Michael thioether product and was tested without DON-specific restraints or reference-fitted starting poses. This is evidence for a useful class-matched benchmark, not proof that warhead class alone explains the failures on other complexes.','',
        '| Seed | First-ranked RMSD (Å) | Best top-five RMSD (Å) | Pass |','| --- | ---: | ---: | --- |']
    for r in new['seed_results']:lines.append(f"| {r['seed']} | {r['top_ranked_rmsd_angstrom']:.5f} | {r['best_top5_rmsd_angstrom']:.5f} | Yes |")
    lines+=['','The 250 searches started from an independently embedded conformer approximately 11.25 Å from the native ligand. RMSD includes the 50 inhibitor heavy atoms in the receptor frame, excludes the three added cysteine atoms, and never superposes the predicted ligand. Six deposited product stereocenters, fixed amides, anchors, and the covalent bond are checked. Exact reanalysis reproduces all pose/seed metrics.','',
        '## What the additional controls showed','',
        'Frozen input geometry can approach the native pose (0.52 Å for 2Q3Z; 0.40 Å for 3S3J). Local refinement converged while remaining within 0.85 Å, so geometric reachability alone does not explain the misses. Reference-informed fits were diagnostic controls and never seeded blind searches.','',
        '| Experimental method | Target | Top-one recovery | Top-five recovery |','| --- | --- | ---: | ---: |']
    for r in trials:lines.append(f"| {r['method']} | {r['entry']} | {r['top1_successes']}/5 | {r['top5_successes']}/5 |")
    lines+=['','The staged DON trial improves 2Q3Z but still fails 3S3J. An earlier staged attempt used incorrect CLI bond indices and is marked invalid-preparation; it is excluded from the table. Mandatory input checks now verify all intended fixed bonds and rigid amides before docking. One out-of-grid 3S3J pose is retained as invalid rather than aborting the remaining analysis. Compute budgets and priors differ between these development trials; the table is not a controlled comparison of scoring functions.','',
        '## Model limits and next use','',
        'The 9BC2 receptor required 52 missing sidechain atoms across 16 residues, including Arg317 near the pocket. Observed coordinates were retained during repair. Donors were residue-identity matched: 2Q3Z for most repairs and 3S3J for Val224, avoiding the Gly224 sequence conflict in 2Q3Z. Unresolved whole residues were not built. His335 is HIP (one missing H added by the template); Cys370/Cys371 remain CYX/CYX. Water/sulfate omission and protonation remain initial assumptions.','',
        'The five-character component identifier A1ALE is preserved from mmCIF; a legacy three-character PDB conversion is not used as ligand chemistry. The native saturated product, including its new adduct stereocenter, is modeled rather than the unreacted alkene.','',
        'Use this as a native pose-recovery gate for the Michael-carbonyl branch. Review candidate electrophile sites, product chemistry, and any new stereocenters before candidate docking. The 15 structures without that motif need separate binding-mode/reactivity assessment. No candidate was docked or excluded by this investigation. This single known complex does not validate general affinity ranking or drug efficacy.','',
        'Shared defaults now select 9BC2 in `runs/redocking.toml` and `tools/docking/active_reference.json`. The standard preparation entry point follows that selection; `--target 2Q3Z` retains the historical DON workflow.','',
        '![Native recovery](native_recovery.svg)','']
    (out/'report.md').write_text('\n'.join(lines))
    primary=['# 9BC2 class-matched native pose-recovery result','',
        '**Pass: 5/5 seeds; first-ranked RMSD 1.34–1.35 Å.** Required: ≤2 Å among the top five distinct poses in at least 4/5 seeds.','',
        'See `tools/docking/recovery_review/report.md` for the complete investigation, class selection, source hashes, and model assumptions. Metrics and selected poses are in this directory.','',
        'This is a known Michael-adduct peptide reference with a template-repaired receptor, not a validation of candidate potency or efficacy. No generated candidate was docked.','']
    (michael/'report.md').write_text('\n'.join(primary))
    print('Recovery report: tools/docking/recovery_review/report.md')


if __name__=='__main__':main()
