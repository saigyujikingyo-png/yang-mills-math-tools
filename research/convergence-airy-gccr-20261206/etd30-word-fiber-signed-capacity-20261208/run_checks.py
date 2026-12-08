#!/usr/bin/env python3
"""Replay this packet's eight diagnostics and retain actual process outputs.

Exit codes and file hashes establish what ran. They do not turn floating
quadrature or Monte Carlo into rigorous intervals or a physical proof.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy
import scipy


HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
SCRIPTS=[
    'angle_pairing_checks.py','angle_occupation_checks.py',
    'weighted_word_checks.py','word_continuation_checks.py',
    'word_geometry_checks.py','seam_kernel_checks.py',
    'direct_signed_checks.py','direct_continuation_checks.py',
]


def utc(): return datetime.now(timezone.utc).isoformat()
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()


def run(name):
    p=HERE/name
    before=sha(p)
    env=os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    start=utc(); tick=time.monotonic()
    result=subprocess.run([sys.executable,str(p)],cwd=REPO,env=env,
        text=True,capture_output=True,check=False)
    elapsed=time.monotonic()-tick
    dest=HERE/'replay';dest.mkdir(exist_ok=True)
    out=dest/(p.stem+'.stdout.log');err=dest/(p.stem+'.stderr.log')
    out.write_text(result.stdout);err.write_text(result.stderr)
    parsed=None
    try: parsed=json.loads(result.stdout)
    except json.JSONDecodeError: pass
    return {'script':name,'started_utc':start,'finished_utc':utc(),
        'elapsed_seconds':elapsed,'exit_code':result.returncode,
        'script_sha256':before,'script_unchanged_during_run':before==sha(p),
        'stdout':str(out.relative_to(HERE)),'stdout_sha256':sha(out),
        'stderr':str(err.relative_to(HERE)),'stderr_sha256':sha(err),
        'stderr_bytes':len(result.stderr.encode()),
        'parsed_status':parsed.get('status') if isinstance(parsed,dict) else None}


def main():
    missing=[n for n in SCRIPTS if not (HERE/n).is_file()]
    if missing: raise FileNotFoundError(missing)
    started=utc();records=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        future={pool.submit(run,n):n for n in SCRIPTS}
        for f in as_completed(future):
            row=f.result();records.append(row)
            print(row['script'], 'exit',row['exit_code'],
                  'stderr_bytes',row['stderr_bytes'],flush=True)
    records.sort(key=lambda r:SCRIPTS.index(r['script']))
    ok=all(r['exit_code']==0 and r['script_unchanged_during_run'] for r in records)
    report={'status':'PASS' if ok else 'FAIL','started_utc':started,
        'finished_utc':utc(),'python':sys.version,'platform':platform.platform(),
        'numpy':numpy.__version__,'scipy':scipy.__version__,
        'environment':{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1'},
        'scope':'Finite exact algebra plus continuous quadrature and Haar reference diagnostics; no Wilson Gibbs, Lean, interval certificate, or external model audit.',
        'records':records}
    (HERE/'CHECKS.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PACKET',report['status'],flush=True)
    return 0 if ok else 1


if __name__=='__main__': raise SystemExit(main())
