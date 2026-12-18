"""Record evidence-based inspection recommendations; never launch follow-up docking."""
import argparse
import csv
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

from rdkit import Chem, RDConfig, rdBase
from run_redocking import ROOT, save_json, symmetry_rmsd
from dock_candidates import context_for


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inspection',type=Path)
    args=parser.parse_args();out=(ROOT/args.inspection).resolve()
    source=out/'inspection.json';inspection=json.loads(source.read_text())
    if inspection['status']!='complete':raise ValueError('Inspection is incomplete')
    for p,h in inspection['input_sha256'].items():
        if sha(ROOT/p)!=h:raise ValueError('Inspection input changed: '+p)
    for p,h in inspection['output_sha256'].items():
        if sha(out/p)!=h:raise ValueError('Inspection output changed: '+p)
    run=ROOT/inspection['docking_run'];state=json.loads((run/'docking.json').read_text())
    with (out/'hydrogen_bond_candidates.csv').open() as h:hbonds=list(csv.DictReader(h))
    roles={6:'primary_followup',12:'primary_followup',53:'comparison_followup',
           29:'receptor_sensitivity_control',32:'receptor_sensitivity_control',44:'receptor_sensitivity_control',
           30:'resolve_competing_modes',48:'resolve_competing_modes',55:'resolve_competing_modes'}
    reasons={6:'Both adduct stereoisomers reproduce Trp241 NE1 / Cys277 backbone N donor contacts in five seeds; no direct rebuilt-atom contacts in inspected poses. Candidate 39 is an alias, not an independent hit.',
             12:'Both stereoisomers are reproducible, with observed Gln276 OE1 or Asn333 ND2 contact candidates in five seeds. The former residue-level Arg317 flag does not correspond to a rebuilt-atom contact.',
             53:'Both stereoisomers are reproducible and avoid direct rebuilt-atom contacts in inspected poses. Stereo 02 has a persistent Asn333 backbone-N donor contact; stereo 01 has no persistent detected N/O hydrogen bond. Retain both as a bulkier comparison, with parent MW 542.5 and only 74–77% of parent heavy atoms within 4 Å of protein in the best poses. This proximity fraction is not SASA or a solubility measurement.',
             29:'Compact, reproducible and favorably scored, but the modeled pose has a His335 ND1 donor contact under the HIP assignment and lies near rebuilt Glu329 OE2. Test receptor/protonation sensitivity before interpreting the score.',
             32:'Reproducible observed Trp241/Cys277 donor contacts, plus proximity to rebuilt Glu329 OE2. Useful paired stereochemical control with 44 after receptor sensitivity is addressed.',
             44:'Same observed donor-contact pattern as 32, but a different methyl stereocenter and pose/score. Keep as a paired control; rebuilt Glu329 CD/OE2 proximity prevents treating the score gap as measured stereoselectivity.',
             30:'Lowest-score family is rare (top 1 in one seed), touches rebuilt Glu329, and uses a His335 donor contact; a different, recurrent family uses Trp241/Cys277 donor geometry. Pose choice remains unresolved.',
             48:'The lowest-score family occurs in only two top-five seed sets and touches rebuilt Glu329. Alternative families recur across all seeds; no persistent top-one N/O hydrogen bond distinguishes a unique mode.',
             55:'Top-one poses split between Glu329-adjacent and extended families with different observed-backbone hydrogen-bond candidates. Score/consensus do not identify a unique reliable mode.'}
    decisions=[];shortlist=[]
    for p in inspection['products']:
        cid=p['aliases'][0]['candidate_index'];role=roles.get(cid,'reserve_consistent')
        rationale=reasons.get(cid,'Retain as an exploratory reserve. The compact shortlist favors recurring directional contact evidence and lower direct exposure to rebuilt atoms; absent detected hydrogen bonds do not establish weak binding.')
        decision={'product_id':p['product_id'],'aliases':p['aliases'],'role':role,'rationale':rationale,
                  'best_cluster_top1_seeds':p['best_cluster_top1_seeds'],'parent_MW':p['parent_MW'],
                  'persistent_top1_hbonds':p['persistent_top1_hbonds'],
                  'direct_rebuilt_contact_top1_seeds':p['top1_seeds_contacting_rebuilt_atoms'],
                  'followup_docking_started':False}
        decisions.append(decision)
        if role in ('primary_followup','comparison_followup'):shortlist.append(decision)
    if len(shortlist)!=6:raise ValueError('Unexpected shortlisted product count')
    comparisons=[]
    alternatives={30:2,48:4,55:2}
    for cid,alt in alternatives.items():
        product=next(p for p in state['products'] if p['aliases'][0]['candidate_index']==cid)
        clusters=[c for c in inspection['clusters'] if c['product_id']==product['product_id']]
        best=next(c for c in clusters if c['cluster']==1);other=next(c for c in clusters if c['cluster']==alt)
        first=Chem.SDMolSupplier(str(out/'representatives'/f"{best['pose_id']}.sdf"))[0]
        second=Chem.SDMolSupplier(str(out/'representatives'/f"{other['pose_id']}.sdf"))[0]
        context=context_for(product)
        rmsd=symmetry_rmsd(first.GetConformer().GetPositions(),second.GetConformer().GetPositions(),
                           context['permutations'],context['ligand_indices'])
        comparisons.append({'candidate_index':cid,'best_cluster':1,'alternative_cluster':alt,
             'representative_rmsd_A':rmsd,'score_gap_kcal_mol':other['best_score_kcal_mol']-best['best_score_kcal_mol'],
             'best_cluster_top1_top5_seeds':[best['seed_support_top1'],best['seed_support_top5']],
             'alternative_cluster_top1_top5_seeds':[other['seed_support_top1'],other['seed_support_top5']],
             'best_rebuilt_contacts':best['template_repaired_contact_atoms'],'alternative_rebuilt_contacts':other['template_repaired_contact_atoms']})
    repaired_best=sum(bool(p['best_pose']['template_repaired_contact_atoms']) for p in inspection['products'])
    any_modified=sum(bool(p['modified_observed_contact_atoms']) for p in inspection['poses'])
    report=['# Representative-pose inspection and proposed follow-up','',
            '**Recommended set: candidate groups 6/39 and 12 as the primary follow-up, plus 53 as a bulkier comparison. Retain both adduct stereoisomers in every group: six unique products / eight provenance-linked variant records.** Candidate 39 shares the same products as 6. No follow-up docking was launched by this inspection.','',
            'This is a compact computational follow-up set chosen from contact evidence, reproducibility and model sensitivity. It is not an affinity ranking, a list of confirmed inhibitors, or proof that a carbonyl-Michael motif will react with TG2.','',
            '## Selected groups','',
            '| Group | Unique products | Role | Evidence / limit |','| --- | ---: | --- | --- |',
            '| 6/39 | 2 | Primary | Both stereoisomers: five-seed Trp241/Cys277 geometric donor contacts; no direct rebuilt-atom contacts in inspected poses. Duplicate provenance retained. |',
            '| 12 | 2 | Primary | Five-seed recurring poses; Gln276 OE1 or Asn333 ND2 contact candidates. No direct rebuilt-atom contacts. CF3 substitution and parent MW 481.6 remain context. |',
            '| 53 | 2 | Bulkier comparison | Five-seed recurring poses, no direct rebuilt-atom contacts; stereo 02 has Asn333 backbone-N donor geometry. Stereo 01 lacks a persistent detected N/O H-bond. Parent MW 542.5 and a more exposed pose make this a comparison, not a presumed superior lead. |','',
            'No stereoisomer is dropped based on a score difference. No molecular-weight cutoff excludes a compound; the 53 comparison tests a different pose/contact pattern. Lack of a detected protein H-bond is not evidence of inactivity.','',
            '## What atom-level review changed','',
            f'- The earlier 13/19 repaired-residue proximity flags reduce to **{repaired_best}/19 best poses with direct contacts to rebuilt atoms** at 4 Å. Candidate 12 stereo 02 contacts observed atoms of Arg317; candidate 41 contacts observed atoms of Glu329. Neither flag justifies claiming direct contact to a rebuilt atom.',
            '- All direct rebuilt-atom contacts in the best poses involve **Glu329 CD and/or OE2**. These are proximity observations, not evidence that rebuilding caused the pose or improved its score. None meets the defined hydrogen-bond geometry to a rebuilt receptor atom.',
            '- The prepared receptor has 52 template-repaired heavy atoms and 63 other atom-name/coordinate differences from deposited positions. The latter can include preparation flips and symmetry-related atom renaming; they are not 63 newly built atoms. '
            f'Contacts to those modified/name-different observed positions occur in {any_modified}/{inspection["pose_count"]} inspected poses at the chosen cutoff.',
            '- Candidate 29 has a persistent His335 ND1 donor contact in the current HIP model. Observed heavy-atom coordinates do not verify the protonation assignment. It is a useful receptor/protonation-sensitivity control, not a clean reason to prefer its favorable score.',
            '- Candidates 32/44 give a useful matched stereochemical pair: both reproduce Trp241/Cys277 geometry, but both sit near rebuilt Glu329. Their docking-score difference is not measured stereoselectivity.','',
            '## Competing families: 30, 48 and 55','',
            '| Candidate | Lowest-score family: top 1 / top 5 seeds | Alternative family: top 1 / top 5 | Representative RMSD | Alternative minus best score |',
            '| --- | --- | --- | ---: | ---: |']
    for c in comparisons:
        report.append(f"| {c['candidate_index']} | {c['best_cluster_top1_top5_seeds'][0]}/5 / {c['best_cluster_top1_top5_seeds'][1]}/5 | "
                      f"{c['alternative_cluster_top1_top5_seeds'][0]}/5 / {c['alternative_cluster_top1_top5_seeds'][1]}/5 | "
                      f"{c['representative_rmsd_A']:.2f} Å | {c['score_gap_kcal_mol']:.2f} kcal/mol |")
    report+=['','The alternative shown is cluster 2 for 30/55 and cluster 4 for 48. Those alternatives recur among the top five in all seeds and have no direct Glu329 rebuilt-atom contact in their representatives. All clusters, including other competing families, are retained in `cluster_inspection.csv` and the view bundle.','',
             '- **30:** the low-score, Glu329-adjacent family uses a His335 donor contact; the recurrent extended family instead shows Trp241/Cys277 donor geometry. This is a distinct binding-mode hypothesis, not merely duplicate poses.',
             '- **48:** the Glu329-adjacent lowest-score family competes with several extended families. Its intermittent recovery and lack of a persistent top-one directional contact prevent a clear pose choice.',
             '- **55:** the low-score family has hydroxyl-to-Ser328-backbone geometry; the extended alternative has Gln276 and Ile331-backbone contact candidates. Different pocket placements and interaction patterns remain unresolved.',
             '', 'Do not discard these compounds as inactive. They need sampling and receptor-model sensitivity work before their best scores support a follow-up choice.','',
             '## Complete product recommendations','',
             '| Product | Candidate aliases | Role | Top-one seeds in best cluster | Direct rebuilt-atom-contact seeds |',
             '| --- | --- | --- | ---: | ---: |']
    for d in decisions:
        report.append(f"| {d['product_id']} | {'/'.join(str(a['candidate_index']) for a in d['aliases'])} | {d['role']} | "
                      f"{d['best_cluster_top1_seeds']}/5 | {d['direct_rebuilt_contact_top1_seeds']}/5 |")
    report+=['','## Views and reproducibility','',
             f"The inspection covers **{inspection['pose_count']} saved poses**, including all 95 seed winners and **28 cluster representatives**. All 12 competing cluster representatives for 30/48/55 are included. [Three-view molecular inspection PDF](pose_inspection.pdf) and per-representative PNGs/SDFs retain the fixed receptor frame.",'',
             '`contacts.csv` records specific receptor atom identities and atom origins. `hydrogen_bond_candidates.csv` records donor–acceptor and H–acceptor distances plus angles. `product_inspection.csv` records seed persistence and the fraction of parent heavy atoms within 4 Å of protein; that fraction is neither SASA nor a burial/free-energy calculation.','',
             'Geometric H-bond candidates use D–A ≤3.5 Å, H–A ≤2.6 Å and D–H–A ≥120°, actual docked polar H coordinates, and the prepared receptor hydrogens. Only N/O donor/acceptor sites are classified; sulfur/halogen and water-mediated interactions are not exhaustively typed. The ligand cysteine cap is excluded; observed Cys277 backbone atoms are included. [Rule-based interaction background](https://github.com/pharmai/plip/blob/master/DOCUMENTATION.md), [RDKit feature definitions](https://github.com/rdkit/rdkit/blob/master/Data/BaseFeatures.fdef).','',
             'These contacts depend on prepared hydrogen positions and the rigid receptor. No pKa, thermodynamic occupancy, complete conformational strain, receptor ensemble, solvent free energy or binding potency is inferred. Direct-contact avoidance lowers one source of model sensitivity; it does not make any pose independent of receptor preparation.','',
             'The next computational follow-up is higher-budget, independent-seed sampling of the six shortlisted products with preparation-sensitivity checks. Any changed receptor/protonation model needs its native-reference control assessed before score comparisons. This inspection does not launch that follow-up.','']
    (out/'report.md').write_text('\n'.join(report))
    decisions_path=out/'shortlist.json'
    save_json(decisions_path,{'source_inspection':str(source.relative_to(ROOT)),'source_inspection_sha256':sha(source),
         'selection_policy':'Compact, qualitative follow-up recommendation; evidence from recurrent poses, observed contact geometry, direct repaired-atom exposure; not an affinity ranking',
         'primary_unique_products':4,'comparison_unique_products':2,'unique_products':len(shortlist),
         'variant_records':sum(len(p['aliases']) for p in shortlist),
         'candidate_ids':sorted({a['candidate_index'] for p in shortlist for a in p['aliases']}),
         'new_docking_performed':False,'followup_started':False,'shortlist':shortlist,'all_product_recommendations':decisions,
         'competing_mode_comparisons':comparisons})
    save_json(out/'report.json',{'inspection_sha256':sha(source),'report_script_sha256':sha(__file__),
              'feature_definitions_sha256':sha(Path(RDConfig.RDDataDir)/'BaseFeatures.fdef'),
              'software_versions':{'rdkit':rdBase.rdkitVersion,'meeko':version('meeko'),'matplotlib':version('matplotlib')},
              'output_sha256':{n:sha(out/n) for n in ('report.md','shortlist.json')},'new_docking_performed':False})
    print(json.dumps({'output':str(out.relative_to(ROOT)),'shortlist_unique_products':6,
                     'primary_groups':['6/39','12'],'comparison_group':'53','new_docking_performed':False}))


if __name__=='__main__':main()
