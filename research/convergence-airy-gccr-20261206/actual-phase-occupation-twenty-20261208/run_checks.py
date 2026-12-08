#!/usr/bin/env python3
"""Replay the four independent research checkers with separate logs."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
LOG=ROOT/'replay_logs'
LOG.mkdir(exist_ok=True)
SCRIPTS=[('phase_geometry','checks.py'),('source_price','check_source_price.py'),
         ('boundary_transport','checks.py'),('signed_admission','checks.py')]

def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def run(item):
    name,filename=item
    script=ROOT/name/filename
    before=digest(script)
    start=time.monotonic()
    cp=subprocess.run([sys.executable,str(script)],cwd=script.parent,
                      text=True,capture_output=True)
    (LOG/(name+'.stdout')).write_text(cp.stdout)
    (LOG/(name+'.stderr')).write_text(cp.stderr)
    result={'stream':name,'command':[sys.executable,str(script)],
            'cwd':str(script.parent),'exit_code':cp.returncode,
            'elapsed_seconds':round(time.monotonic()-start,3),
            'script_sha256_before':before,'script_sha256_after':digest(script),
            'stdout':str((LOG/(name+'.stdout')).relative_to(ROOT)),
            'stderr':str((LOG/(name+'.stderr')).relative_to(ROOT)),
            'stdout_sha256':digest(LOG/(name+'.stdout')),
            'stderr_bytes':(LOG/(name+'.stderr')).stat().st_size}
    result['status']='PASS' if cp.returncode==0 and before==result['script_sha256_after'] else 'FAIL'
    return result

results=[]
with ThreadPoolExecutor(max_workers=4) as ex:
    futures=[ex.submit(run,item) for item in SCRIPTS]
    for f in as_completed(futures):
        r=f.result(); results.append(r)
        print(r['stream'],r['status'],'exit',r['exit_code'],'stderr_bytes',r['stderr_bytes'],flush=True)
results.sort(key=lambda r:r['stream'])
out={'task_date':'2026-12-08','packet':'APO20-ACTUAL-PHASE-OCCUPATION',
     'python':sys.version,'platform':platform.platform(),'runs':results,
     'overall':'PASS' if all(r['status']=='PASS' for r in results) else 'FAIL',
     'scope':'Fresh root replay. Exact finite arithmetic and geometry, high precision and floating continuous diagnostics are separately reported by the scripts. No interval enclosure, Lean kernel, outside independent-model review, or interacting Wilson Gibbs sampling.',
     'counts_not_added_to_etd':True}
(ROOT/'REPLAY.json').write_text(json.dumps(out,indent=2)+'\n')
print('OVERALL',out['overall'],flush=True)
sys.exit(0 if out['overall']=='PASS' else 1)
