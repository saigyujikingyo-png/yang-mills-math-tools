#!/usr/bin/env python3
"""Replay the six ETD31B mathematical checkers, preserving complete outputs."""
from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
JOBS = [
    ('local_input/local_checks.py','local_input/local_results.json'),
    ('local_input/gram_checks.py','local_input/gram_results.json'),
    ('row_reserve/checks.py','row_reserve/CHECKS.json'),
    ('relative_capacity/checks.py','relative_capacity/checks.json'),
    ('quotient_transport/checks.py','quotient_transport/results.json'),
    ('global_adjoint/checks.py','global_adjoint/CHECKS.json'),
]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    logs=ROOT/'replay_logs'; logs.mkdir(exist_ok=True)
    results=[]
    for script_name,result_name in JOBS:
        script=ROOT/script_name; result_file=ROOT/result_name
        before=sha(result_file) if result_file.exists() else None
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
        start=time.monotonic()
        process=subprocess.run([sys.executable,str(script)],cwd=script.parent,
                               env=env,capture_output=True,text=True,timeout=240)
        slug=script_name.replace('/','_').removesuffix('.py')
        out=logs/(slug+'.stdout'); err=logs/(slug+'.stderr')
        out.write_text(process.stdout); err.write_text(process.stderr)
        # Every checker prints one complete JSON report. Persist that actual
        # replay report even for a checker whose standalone contract is stdout.
        parsed=None
        if process.returncode==0:
            try:
                parsed=json.loads(process.stdout)
                if isinstance(parsed,dict):
                    result_file.write_text(json.dumps(parsed,indent=2)+'\n')
            except json.JSONDecodeError:
                parsed=None
        record=dict(script=script_name,script_sha256=sha(script),returncode=process.returncode,
                    elapsed_seconds=round(time.monotonic()-start,6),
                    stdout=str(out.relative_to(ROOT)),stdout_sha256=sha(out),
                    stderr=str(err.relative_to(ROOT)),stderr_sha256=sha(err),
                    result=result_name,
                    result_sha256=sha(result_file) if result_file.exists() else None,
                    prior_result_sha256=before)
        if process.returncode==0 and isinstance(parsed,dict):
            record['reported_status']=parsed.get('status','unspecified')
        else:
            record['reported_status']='FAILED'
        results.append(record)
        print(script_name,record['reported_status'],'exit',process.returncode,flush=True)
    passed=all(r['returncode']==0 and r['reported_status']=='PASS' for r in results)
    report=dict(packet='ETD31B actual Gram and signed transport',recorded_date='2026-12-08',
                status='PASS' if passed else 'FAIL',python=sys.version,
                command='python run_checks.py',environment_overrides={'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},
                programs=results,
                scope='Exact finite arithmetic where identified; ordinary floating diagnostics and continuous Haar quadrature. No interval proof, Lean or full interacting Wilson Gibbs sampling.',
                concurrent_etd31_author_archive_replayed=False)
    (ROOT/'REPLAY.json').write_text(json.dumps(report,indent=2)+'\n')
    if not passed: raise SystemExit(1)


if __name__=='__main__': main()
