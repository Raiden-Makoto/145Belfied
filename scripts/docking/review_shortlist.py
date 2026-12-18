"""Update pose-validation priorities from completed recovery/contact/strain evidence."""
import argparse
import csv
import io
import json
import os
import tomllib
from datetime import datetime,timezone
from pathlib import Path
from statistics import median

from run_redocking import ROOT,save_json
from dock_candidates import sha,verify_hashes,uniform_csv
from report_ensemble_docking import serialize

P6='candidate_006_site_01_stereo_01'
P53='candidate_053_site_01_stereo_01'
VARIANTS=('baseline','mm_30','mp0')
NEXT='Run the same bounded, pocket-aware refinement feasibility test on candidate 53 stereo 01 core 01, without a hydrogen-bond target, checking deformation reduction, covalent geometry, pocket clashes and preservation of its recovered family before any matched redocking.'


def read(path):return json.loads(path.read_text())

def interval(values):return {'minimum':min(values),'median':median(values),'maximum':max(values)}


def checked_manifest(path):
    data=read(path)
    for field in ('input_sha256','execution_input_sha256'):verify_hashes(data.get(field,{}))
    verify_hashes({str((path.parent/p).relative_to(ROOT)):h for p,h in data.get('output_sha256',{}).items()})
    return data


def collect(config):
    paths={k:ROOT/v for k,v in config.items() if k.endswith('_run') or k=='initial_shortlist'}
    initial=read(paths['initial_shortlist']);verify_hashes({initial['source_inspection']:initial['source_inspection_sha256']})
    paired=checked_manifest(paths['paired_run']/'experiment.json');analysis=checked_manifest(paths['paired_run']/'analysis.json')
    strain=checked_manifest(paths['strain_run']/'report.json');audit=checked_manifest(paths['strain_run']/'audit.json')
    if sha(paths['strain_run']/'audit.json')!=strain['audit_manifest_sha256']:raise ValueError('Strain report/audit mismatch')
    sensitivity=checked_manifest(paths['sensitivity_run']/'analysis.json');sensitivity_state=checked_manifest(paths['sensitivity_run']/'experiment.json')
    ensemble=checked_manifest(paths['ensemble_run']/'analysis.json')
    if paired['status']!='complete' or analysis['valid_candidate_poses']!=1500:raise ValueError('Expected qualified completed paired run')
    if analysis['source_manifest_input_sha256']!=paired['input_sha256']:raise ValueError('Paired analysis source mismatch')
    if abs(paired['reference_energy_kcal_mol']-strain['reference_minima'][P6]['energy_kcal_mol']['total'])>1e-9:raise ValueError('6/39 reference changed')
    if any(v['native_status']!='passed' for v in paired['variants']+sensitivity_state['variants']):raise ValueError('Native gate missing')
    views=list(csv.DictReader(io.StringIO((paths['sensitivity_run']/'view_summary.csv').read_text())))
    winners=list(csv.DictReader(io.StringIO((paths['paired_run']/'seed_winners.csv').read_text())))
    rows=[]
    # Keep every first-ranked pose, including the repaired-tip competitor.
    for member in ('refined','unrefined'):
      for variant in VARIANTS:
        summary=next(r for r in analysis['case_results'] if r['member_id']==member and r['variant_id']==variant)
        own=[json.loads(r['winner']) for r in winners if r['member_id']==member and r['variant_id']==variant]
        if len(own)!=5:raise ValueError('Missing paired winners')
        rows.append({'product_id':P6,'panel':'core_02_'+member,'variant_id':variant,'seeds':paired['configuration']['seeds'],'runs_per_seed':50,
            'top1_family_seeds':summary['top1_target_recovery_seeds'],'top5_family_seeds':summary['top5_target_recovery_seeds'],
            'Gln276_top1_seeds':summary['Gln276_contact_top1_seeds'],'clean_family_and_Gln276_top1_seeds':summary['clean_target_and_Gln276_top1_seeds'],
            'observed_N_O_hbond_winners':sum(w['profile']['observed_position_hbonds']>0 for w in own),
            'penalty_kcal_mol':summary['winner_reference_penalty_kcal_mol'],'family_witness_penalty_kcal_mol':summary['target_witness_reference_penalty_kcal_mol'],
            'heavy_atom_contact_fraction_4A':interval([w['profile']['contacted_ligand_atom_fraction_4A'] for w in own]),
            'rebuilt_contact_winners':summary['winner_rebuilt_contact_seeds'],'modified_observed_contact_winners':summary['winner_modified_observed_contact_seeds'],
            'severe_overlap_winners':summary['winner_severe_overlap_seeds'],'winner_count':5,'source_run':config['paired_run']})
    for panel in ('core_01','core_02'):
      for variant in VARIANTS:
        view=next(r for r in views if r['product_id']==P53 and r['panel']==panel and r['variant_id']==variant)
        own=[r for r in audit['records'] if r['product_id']==P53 and r['panel']==panel and r['variant_id']==variant]
        if len(own)!=5 or any(r['strain_status']!='complete' for r in own):raise ValueError('Incomplete 53 panel')
        reference=strain['reference_minima'][P53]['energy_kcal_mol']['total']
        rows.append({'product_id':P53,'panel':panel,'variant_id':variant,'seeds':sensitivity_state['configuration']['seeds'],
            'runs_per_seed':sensitivity_state['configuration']['candidate_runs_per_seed'],
            'top1_family_seeds':int(view['baseline_family_top1_seeds']),'top5_family_seeds':int(view['baseline_family_top5_seeds']),
            'Gln276_top1_seeds':None,'clean_family_and_Gln276_top1_seeds':None,
            'observed_N_O_hbond_winners':sum(r['contacts']['observed_position_hbonds']>0 for r in own),
            'penalty_kcal_mol':interval([r['relaxations']['hydrogens_only']['energy_kcal_mol']['total']-reference for r in own]),
            'family_witness_penalty_kcal_mol':None,'heavy_atom_contact_fraction_4A':interval([r['contacts']['contacted_ligand_atom_fraction_4A'] for r in own]),
            'rebuilt_contact_winners':sum(bool(r['contacts']['template_repaired_contact_atoms']) for r in own),
            'modified_observed_contact_winners':sum(bool(r['contacts']['modified_observed_contact_atoms']) for r in own),
            'severe_overlap_winners':sum(r['contacts']['severe_overlap_pairs_including_Cys277']>0 for r in own),'winner_count':5,'source_run':config['sensitivity_run']})
    items=[]
    for old in initial['shortlist']:
        pid=old['product_id'];e=next(r for r in ensemble['results'] if r['product_id']==pid)
        item={'product_id':pid,'aliases':old['aliases'],'initial_inspection_role':old['role'],'ensemble_assessment':e['assessment'],
              'shared_new_leader_panel_support':e['shared_new_leader_panel_support'],'priority':None,'selected_panel':None,
              'evidence_rows':[r for r in rows if r['product_id']==pid]}
        if pid==P6:
            item.update(priority=1,role='primary_pose_validation',selected_panel='core_02_refined',
                rationale='Observed Gln276 family meets the 4/5 recovery criterion after refinement/re-preparation and retains a smaller strain advantage over its matched control.',
                limitations=['Geometry-conditional recovery; broader input panels remain sensitive.','Refined penalty rebounds from 9.9 to about 15.4–15.5 kcal/mol.','One mp0 winner contacts repaired Glu329 and displaces the Gln276 family to rank two.'])
        elif pid==P53:
            item.update(priority=2,role='packing_comparison',selected_panel='core_01',
                rationale='Shared family agrees across both tested new geometry panels and all three receptor tips; core 01 has lower within-product deformation than core 02.',
                limitations=['No persistent detected N/O hydrogen bond; packing alone does not establish affinity.','Core 01 penalty is about 25.4 kcal/mol relative to its own sampled reference.','No matched restrained-refinement/re-preparation/redocking test yet; seeds and search budget differ from 6/39.'])
        elif pid=='candidate_053_site_01_stereo_02':
            item.update(role='hold_receptor_and_strain_review',rationale='Original pooled family is Glu329-tip sensitive; its stable alternative core 01 retains a material deformation burden.',limitations=['No equivalent refined/control confirmation.'])
        else:
            item.update(role='hold_geometry_sampling_review',rationale='Completed balanced ensemble reports geometry/sampling sensitivity; this comparison adds no new targeted recovery, contact or strain evidence for this product.',limitations=['Hold for method review; no inference of inactivity.'])
        if pid in (P6,P53):
            member=next(m for m in (paired['members'] if pid==P6 else sensitivity_state['members']) if
                (m['member_id']=='refined' if pid==P6 else m['canonical_product_id']==P53 and m['member_id'].endswith('__core_01')))
            item['selected_input_dir']=member['input_dir']
            item['recovered_pose_files']=[str((paths['paired_run']/'poses'/f'{v}__refined_top5.sdf').relative_to(ROOT)) if pid==P6 else
                str((paths['sensitivity_run']/'poses'/f'{P53}__{v}__core_01.sdf').relative_to(ROOT)) for v in VARIANTS]
        items.append(item)
    source_files=[paths['initial_shortlist'],paths['paired_run']/'experiment.json',paths['paired_run']/'analysis.json',paths['paired_run']/'seed_winners.csv',
        paths['strain_run']/'report.json',paths['strain_run']/'audit.json',paths['sensitivity_run']/'analysis.json',paths['sensitivity_run']/'experiment.json',paths['sensitivity_run']/'view_summary.csv',paths['ensemble_run']/'analysis.json']
    for item in items:
        if item.get('selected_input_dir'):
            source_files.extend(ROOT/item['selected_input_dir']/f for f in ('adduct_start.sdf','adduct_flex.pdbqt'))
            source_files.extend(ROOT/p for p in item['recovered_pose_files'])
    return {'schema_version':1,'status':'complete','selection_policy':'Qualitative pose-validation priority from recovery, observed contacts and intrinsic deformation; no composite affinity score',
        'source_runs':{k:v for k,v in config.items() if k.endswith('_run')},'new_docking_performed':False,'new_refinement_performed':False,'unique_products':len(items),'prioritized_unique_products':2,
        'shortlist':items,'comparison_rows':rows,'ranking_exceptions':analysis['winner_family_contact_exceptions'],
        'matched_6_penalty_delta_kcal_mol':analysis['paired_penalty_delta_kcal_mol'],
        'higher_burden_53_core02_action':'hold_for_refinement; retain as geometry control, not an additional compound',
        'other_catalog_products':{'source':config['initial_shortlist'],'status':'not_reassessed_by_this_review','product_ids':[r['product_id'] for r in initial['all_product_recommendations'] if r['product_id'] not in {i['product_id'] for i in items}]},
        'next_step':NEXT,'source_sha256':{str(p.relative_to(ROOT)):sha(p) for p in source_files}}


def write_report(out,result):
    lines=['# Updated pose-validation shortlist','',
        '**Priority 1: recovered 6/39 stereo 01 core 02. Priority 2: candidate 53 stereo 01 core 01 as the packing comparison.** Candidate 39 aliases the same saturated adduct as 6; it is not another hit. These are computational follow-up priorities, not potency or efficacy rankings.','',
        '| Family / input | First-ranked family seeds: baseline / mm_30 / mp0 | N/O hydrogen-bond evidence | Median MMFF penalty by receptor, kcal/mol |',
        '|---|---|---|---|']
    for panel in ('core_02_refined','core_02_unrefined','core_01','core_02'):
        rows=[r for r in result['comparison_rows'] if r['panel']==panel]
        counts=' / '.join(str(r['top1_family_seeds'])+'/5' for r in rows)
        contacts='Gln276: '+ ' / '.join(str(r['Gln276_top1_seeds'])+'/5' for r in rows) if rows[0]['product_id']==P6 else 'None detected in these winners'
        energy=' / '.join(f"{r['penalty_kcal_mol']['median']:.2f}" for r in rows)
        lines.append(f"| {'6/39' if rows[0]['product_id']==P6 else '53 stereo 01'} / {panel} | {counts} | {contacts} | {energy} |")
    lines += ['',
        'All four input panels recover their respective modeled family in the top five in 5/5 seeds under each receptor, and have zero severe-overlap winners. Native controls pass 5/5 under every receptor in both source experiments. The 53 ensemble also supports the shared new leading family in 5/5 seeds from each new geometry panel. Its two geometries are one product, not two hits.','',
        '## Why this priority','',
        '6/39 supplies a persistent observed-position N5→Gln276 OE1 donor geometry, demonstrated bounded strain reduction without a contact restraint, and fresh-seed refined/control recovery. Its recovered median deformation remains material (about 15.4–15.5 kcal/mol), up from 9.9 after local refinement. The matched unrefined medians remain about 18.0. This priority concerns the Gln276 alternative; the original pooled Glu329-contacting family remains tip-sensitive. Across all 15 paired winners the median refined-minus-control difference is −2.63 kcal/mol, with a range −3.11 to +14.45 because the competing mode is retained.','',
        'The mp0 refined seed 5101 winner loses Gln276, contacts repaired Glu329 CD/OE2, and has a 32.46 kcal/mol penalty. The family remains at rank two, only 0.06 kcal/mol behind, with contact retained and a 15.43 kcal/mol penalty. This is ranking sensitivity; it prevents claiming universal first-ranked recovery. The other 14 refined winners and all 15 unrefined winners have no repaired or repositioned-observed atom contacts.','',
        '53 stereo 01 has the stronger finite agreement across the two independently prepared new core panels and receptor tips. Core 01 has about 25.4 kcal/mol deformation versus 39.3 for core 02, using the same within-product reference. Retain core 01 as the lower-burden packing comparison and hold core 02 as a geometry control. Its observed-atom contact coverage is about 74% for core 01 and 89% for core 02, with no repaired/modified contacts among their 30 winners. More contact coverage does not outweigh the deformation diagnostic or establish stronger binding; absence of detected N/O hydrogen bonds does not establish weak binding.','',
        '## Evidence limits','',
        'The 6/39 paired run uses five fresh seeds ×50 searches per input/receptor. The 53 receptor comparison uses a different five-seed set ×20 searches per input/receptor. No equal-budget head-to-head or refined/control redocking exists for 53. Recovery references are modeled families with frozen pose-derived geometry; 6/39 does not acquire geometry independence from fresh search seeds. Results describe finite panels, not confidence intervals or biological replicates.','',
        'All penalties use hydrogen-only optimization with every docked heavy atom fixed, the same MMFF94 capped-adduct protocol, and product-specific finite sampled references. A cross-product difference is not a binding-energy difference; no raw MMFF or docking scores are subtracted between compounds or combined into a rank score. Pocket contacts use original docked coordinates/polar H and original-position provenance. Coverage within 4 Å is not SASA. Solvent, entropy, kinetics, biochemical potency and efficacy remain unmeasured.','',
        '## Remaining shortlist products','',
        '6/39 stereo 02 and both candidate-12 stereoisomers remain on geometry/sampling review, following the balanced ensemble. Candidate 53 stereo 02 remains on receptor/strain review: its original family was tip-sensitive and the stable alternative still has material strain. These are holds, not inactivity calls. Other original catalog products have not been reassessed here. Earlier inspection and docking snapshots remain the historical evidence; this timestamped shortlist and the active pointer record the new priorities.','',
        '[Current machine-readable shortlist](shortlist.json) · [Per-receptor comparison](comparison.csv) · [All six product decisions](decisions.csv)','',
        '**Next step: '+NEXT+'**','']
    sources=[('Fresh refined/control recovery','paired_run'),('Strain/contact audit','strain_run'),('Glu329 comparison','sensitivity_run'),('Balanced input ensemble','ensemble_run')]
    config=result['source_runs']
    lines += ['## Source evidence','']
    lines += [' · '.join(f'[{label}]({os.path.relpath(ROOT/config[name]/"report.md",out)})' for label,name in sources),'']
    (out/'report.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',default='runs/shortlist_review.toml');parser.add_argument('--output',help='Rebuild an existing review only if its source hashes still match');args=parser.parse_args()
    config_path=ROOT/args.config;config=tomllib.loads(config_path.read_text());result=collect(config)
    result['input_sha256']={**result['source_sha256'],str(config_path.relative_to(ROOT)):sha(config_path),str(Path(__file__).relative_to(ROOT)):sha(Path(__file__)),
        'scripts/docking/review_shortlist.r':sha(ROOT/'scripts/docking/review_shortlist.r')}
    out=ROOT/args.output if args.output else ROOT/config['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ')
    if args.output:
        previous=read(out/'review.json')
        if previous['input_sha256']!=result['input_sha256']:raise ValueError('Review inputs changed; create a new timestamped review')
    out.mkdir(parents=True,exist_ok=True);save_json(out/'shortlist.json',result)
    uniform_csv(out/'comparison.csv',serialize(result['comparison_rows']))
    uniform_csv(out/'decisions.csv',serialize([{k:v for k,v in i.items() if k!='evidence_rows'} for i in result['shortlist']]))
    write_report(out,result)
    manifest={'status':'complete','input_sha256':result['input_sha256'],'new_docking_performed':False,'new_refinement_performed':False,
        'output_sha256':{p.name:sha(p) for p in [out/'shortlist.json',out/'comparison.csv',out/'decisions.csv',out/'report.md']}}
    save_json(out/'review.json',manifest)
    save_json(ROOT/config['active_pointer'],{'review':str((out/'review.json').relative_to(ROOT)),'review_sha256':sha(out/'review.json'),
        'shortlist':str((out/'shortlist.json').relative_to(ROOT)),'shortlist_sha256':sha(out/'shortlist.json'),'report':str((out/'report.md').relative_to(ROOT))})
    print(json.dumps({'output':str(out.relative_to(ROOT)),'prioritized_products':2,'unique_shortlist_products':6,'new_docking':False}),flush=True)

if __name__=='__main__':main()
