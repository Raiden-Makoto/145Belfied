"""Execute the frozen balanced ensemble plan with a fresh native control first."""
import argparse
import csv
import json
import subprocess
import sys
import time
import tomllib
from datetime import datetime, timezone
from pathlib import Path

from run_redocking import ROOT, save_json, redact_paths, verify_benchmark_inputs, analysis_context, analyze_seed
from dock_candidates import sha, verify_hashes, launch_command, uniform_csv
from report_ligand_ensemble import validate


def initialize(config_path):
    settings=tomllib.loads(config_path.read_text());manifest=ROOT/settings['ensemble']
    ensemble,validation=validate(manifest.parent)
    shared=tomllib.loads((ROOT/settings['search_config']).read_text())
    evaluation=tomllib.loads((ROOT/settings['evaluation_config']).read_text())['evaluation']
    followup=json.loads((ROOT/ensemble['source_followup']).read_text())
    if shared['preparation_dir']!=followup['configuration']['reference_preparation']:
        raise ValueError('Ensemble must retain the validated receptor')
    if shared['search']!={**followup['configuration']['search'],'runs_per_seed':50}:
        raise ValueError('Search settings differ from the validated follow-up')
    active_path=ROOT/'tools/docking/active_reference.json';active=json.loads(active_path.read_text())
    benchmark_path=ROOT/active['benchmark'];benchmark=json.loads(benchmark_path.read_text())
    if active['entry']!='9BC2' or sha(benchmark_path)!=active['benchmark_sha256'] or not benchmark['passed']:
        raise ValueError('Expected passed 9BC2 reference')
    verify_benchmark_inputs(benchmark)
    with (manifest.parent/'docking_plan.csv').open() as f:plan=list(csv.DictReader(f))
    # Gate the candidate batch on an unchanged fresh five-seed native control.
    plan.sort(key=lambda r:r['role']!='native_reference_control')
    for row in plan:
        row['seed']=int(row['seed']);row['runs']=int(row['runs'])
        row['job_id']=row['member_id']+'__seed_'+str(row['seed'])
    if len({r['job_id'] for r in plan})!=len(plan):raise ValueError('Duplicate planned job')
    output=ROOT/settings['output_base']/datetime.now(timezone.utc).strftime('%Y-%m-%d_%H-%M-%S.%fZ');output.mkdir(parents=True)
    paths=[config_path,manifest,manifest.parent/'docking_plan.csv',ROOT/settings['search_config'],ROOT/settings['evaluation_config'],
           active_path,benchmark_path,Path(__file__),ROOT/'scripts/docking/dock_candidates.py',ROOT/'scripts/docking/run_redocking.py',
           ROOT/'scripts/docking/report_ligand_ensemble.py']
    hashes={str(p.relative_to(ROOT)):sha(p) for p in paths};hashes.update(ensemble['input_sha256'])
    hashes.update({p:h for p,h in benchmark['input_sha256'].items() if not p.endswith('/preparation.json')})
    state={'status':'running','started_at_utc':datetime.now(timezone.utc).isoformat(),
           'source_ensemble':str(manifest.relative_to(ROOT)),'configuration':{**settings,'reference_preparation':shared['preparation_dir'],
           'search':shared['search'],'evaluation':evaluation,'native_evaluation':shared['evaluation']},
           'input_sha256':hashes,'plan':plan,'executions':[],'planned_jobs':len(plan),'planned_searches':sum(r['runs'] for r in plan),
           'native_results':[],'native_control_passed':False,'docking_performed':False}
    save_json(output/'docking.json',state);return output,state


def native_gate(output,state):
    config=state['configuration'];prep=ROOT/config['reference_preparation'];context=analysis_context(prep,config['native_evaluation'])
    folder=output/'9BC2_native_control';(folder/'poses').mkdir(exist_ok=True)
    all_rows=[];summaries=[]
    for job in (r for r in state['plan'] if r['role']=='native_reference_control'):
        rows,summary=analyze_seed(job['seed'],folder/'raw'/f"seed_{job['seed']}.dlg",context,config['native_evaluation'],folder/'poses')
        if len(rows)!=job['runs']:raise ValueError('Native search count mismatch')
        all_rows+=rows;summaries.append(summary)
    uniform_csv(folder/'pose_metrics.csv',all_rows);uniform_csv(folder/'seed_metrics.csv',summaries)
    state['native_results']=summaries;state['native_control_passed']=sum(r['passed'] for r in summaries)>=config['native_evaluation']['minimum_successful_seeds']
    save_json(output/'docking.json',state)
    if not state['native_control_passed']:raise ValueError('Fresh native control failed the original 4/5 top-five recovery gate')
    print('Fresh native control passed: '+str(sum(r['passed'] for r in summaries))+'/5',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--config',default='runs/ensemble_docking.toml');parser.add_argument('--resume');args=parser.parse_args()
    if args.resume:
        output=ROOT/args.resume;state=json.loads((output/'docking.json').read_text());verify_hashes(state['input_sha256'])
    else:output,state=initialize(ROOT/args.config)
    print(json.dumps({'output':str(output.relative_to(ROOT)),'planned_jobs':state['planned_jobs'],'planned_searches':state['planned_searches']}),flush=True)
    for job in state['plan']:
        previous=next((e for e in state['executions'] if e['job_id']==job['job_id'] and e['exit_code']==0),None)
        if previous:
            verify_hashes({str((output/p).relative_to(ROOT)):h for p,h in previous['raw_sha256'].items()});continue
        if job['role']!='native_reference_control' and not state['native_control_passed']:
            native_gate(output,state)
        config=state['configuration'];local={**config,'search':{**config['search'],'runs_per_seed':job['runs']}}
        product={'product_id':job['member_id'],'input_dir':job['input_dir']}
        raw=output/job['member_id']/'raw';raw.mkdir(parents=True,exist_ok=True)
        command=launch_command(product,job['seed'],output,local)
        print(f"Job {len(state['executions'])+1}/{state['planned_jobs']}: {job['member_id']} seed {job['seed']} ({job['runs']} searches)",flush=True)
        started=time.monotonic();record={k:job[k] for k in ('job_id','member_id','seed','runs','role')}
        record['command']=redact_paths(' '.join(command))
        try:
            proc=subprocess.run(command,cwd=ROOT,capture_output=True,text=True,timeout=config['per_job_timeout_seconds'])
            record['exit_code']=proc.returncode;log=redact_paths(proc.stdout+proc.stderr)
            (raw/f"seed_{job['seed']}.log").write_text(log)
            if proc.returncode==0 and 'Apple M3 Pro' not in log:
                raise ValueError('Expected Apple M3 Pro GPU execution')
        except subprocess.TimeoutExpired:record.update(exit_code=-1,error='Per-job timeout exceeded')
        record['elapsed_seconds']=round(time.monotonic()-started,3);record['raw_sha256']={}
        for path in raw.glob(f"seed_{job['seed']}.*"):
            if path.suffix in ('.xml','.dlg','.log'):
                path.write_text(redact_paths(path.read_text()));record['raw_sha256'][str(path.relative_to(output))]=sha(path)
        if record['exit_code']==0 and not (raw/f"seed_{job['seed']}.dlg").exists():record.update(exit_code=-2,error='No DLG output')
        state['executions']=[e for e in state['executions'] if e['job_id']!=job['job_id']]+[record]
        state['docking_performed']=True;state['status']='running' if record['exit_code']==0 else 'paused_execution_error'
        save_json(output/'docking.json',state)
        print(f"Finished job; exit {record['exit_code']}; {record['elapsed_seconds']} seconds",flush=True)
        if record['exit_code']!=0:return 1
    state['status']='docking_complete_awaiting_analysis';save_json(output/'docking.json',state)
    print('All planned searches complete; ready for ensemble analysis.',flush=True);return 0


if __name__=='__main__':sys.exit(main())
