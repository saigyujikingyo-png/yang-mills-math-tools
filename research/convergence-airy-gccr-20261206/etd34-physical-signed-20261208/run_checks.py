#!/usr/bin/env python3
"""One final root replay, preserving raw stdout/stderr and input hashes."""
from pathlib import Path
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
import numpy
import scipy
import sympy

BASE=Path(__file__).resolve().parent
SCRIPTS=[("root","CHECKS.json"),("cycle_physics","CHECKS.json"),
         ("physical_sources","CHECKS.json"),("transport_dynamics","checks.json")]

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    records=[]
    for subdir,resultfile in SCRIPTS:
        folder=BASE/subdir
        script=folder/"checks.py"
        before=digest(script)
        started=time.monotonic()
        env=dict(os.environ)
        env["OPENBLAS_NUM_THREADS"]="1"
        run=subprocess.run([sys.executable,str(script)],cwd=BASE,env=env,
                           capture_output=True,text=True,timeout=120)
        elapsed=time.monotonic()-started
        (folder/"checks.log").write_text(run.stdout)
        (folder/"checks.stderr").write_text(run.stderr)
        after=digest(script)
        result=folder/resultfile
        parsed=json.loads(result.read_text()) if result.exists() else None
        rec={"chain":subdir,"command":["python",f"{subdir}/checks.py"],
             "exit_code":run.returncode,"seconds":elapsed,
             "script_sha256_before":before,"script_sha256_after":after,
             "script_unchanged":before==after,
             "stdout":f"{subdir}/checks.log","stderr":f"{subdir}/checks.stderr",
             "stderr_empty":not run.stderr,"result":f"{subdir}/{resultfile}",
             "result_json_valid":parsed is not None,
             "result_sha256":digest(result) if result.exists() else None}
        records.append(rec)
        print(json.dumps({"chain":subdir,"exit_code":run.returncode,
                          "stderr_empty":not run.stderr,"script_unchanged":before==after,
                          "result_json_valid":parsed is not None}),flush=True)
        if run.returncode or run.stderr or before!=after or parsed is None:
            raise RuntimeError(f"Replay failure: {subdir}; see raw logs")
    report={"status":"PASS","date":"2026-12-08","replay_count":len(records),
            "environment":{"python":platform.python_version(),"numpy":numpy.__version__,
                           "scipy":scipy.__version__,"sympy":sympy.__version__},
            "records":records,"scope":"Root replay of four same-team programs. Exact finite checks, high-precision evaluations and ordinary floating diagnostics remain separate. No external independent review, Lean, interval physical eigenvalue certificate or interacting Wilson Gibbs sampling.",
            "new_etd_events_from_replay":0}
    (BASE/"REPLAY.json").write_text(json.dumps(report,indent=2)+"\n")
    print("ALL FOUR ROOT REPLAYS PASS",flush=True)

if __name__=="__main__":
    main()
