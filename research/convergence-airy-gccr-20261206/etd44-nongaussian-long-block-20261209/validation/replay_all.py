#!/usr/bin/env python3
"""Replay immutable research checks in separate directories."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'validation'/'cold_replay'
CONFIG=[
 ('window_audit','checks.py','results.json',[]),
 ('growing_cold_bounds','check_gc.py','gc_checks.json',['--output','gc_checks.json']),
 ('root','check_cg.py','cg_checks.json',['--out','cg_checks.json']),
 ('long_block_compression','check_long_block.py','long_block_results.json',[]),
 ('long_block_compression','check_memory_control.py','memory_control_results.json',[]),
 ('validation','check_late_pcv_geometry.py','late_pcv_geometry_results.json',[]),
]

def sha(path):
 return hashlib.sha256(path.read_bytes()).hexdigest()

def run(cfg):
 stream,script,result,args=cfg
 src=BASE/stream/script
 original=BASE/stream/result
 before={'script':sha(src),'result':sha(original)}
 target=OUT/(stream+'_'+Path(script).stem)
 target.mkdir(parents=True,exist_ok=True)
 shutil.copy2(src,target/script)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
 started=time.monotonic()
 with (target/'stdout.log').open('wb') as stdout,(target/'stderr.log').open('wb') as stderr:
  proc=subprocess.run([sys.executable,script,*args],cwd=target,env=env,stdout=stdout,stderr=stderr)
 elapsed=time.monotonic()-started
 generated=target/result
 report={'stream':stream,'script':script,'command':[sys.executable,script,*args],
         'exit_code':proc.returncode,'seconds':round(elapsed,4),
         'stderr_bytes':(target/'stderr.log').stat().st_size,
         'before':before,'after':{'script':sha(src),'result':sha(original)},
         'replayed_script_sha256':sha(target/script),
         'replayed_result_sha256':sha(generated) if generated.exists() else None,
         'stdout_sha256':sha(target/'stdout.log'),'stderr_sha256':sha(target/'stderr.log')}
 report['unchanged_inputs']=report['before']==report['after']
 report['same_script_bytes']=report['replayed_script_sha256']==before['script']
 report['same_result_bytes']=report['replayed_result_sha256']==before['result']
 report['pass']=(proc.returncode==0 and report['stderr_bytes']==0 and
                 report['unchanged_inputs'] and report['same_script_bytes'] and report['same_result_bytes'])
 return report

if __name__=='__main__':
 with ThreadPoolExecutor(max_workers=3) as pool:
  reports=list(pool.map(run,CONFIG))
 output={'date':'2026-12-09','status':'PASS' if all(x['pass'] for x in reports) else 'FAIL',
         'programs':len(reports),'new_etd_credit':0,
         'scope':'Same-container cold replay of fixed programs; no external model or Lean run.',
         'replays':reports}
 (BASE/'REPLAY.json').write_text(json.dumps(output,indent=2,sort_keys=True)+'\n')
 print(json.dumps(output,indent=2,sort_keys=True),flush=True)
 raise SystemExit(0 if output['status']=='PASS' else 1)
