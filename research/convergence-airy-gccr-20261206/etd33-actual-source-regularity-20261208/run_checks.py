#!/usr/bin/env python3
"""Replay the four research checkers and record exact program/output bytes.

This runner checks execution and declared output contracts. The mathematics
is proved in the reports; passing finite checks is not a continuum proof.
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

HERE=Path(__file__).resolve().parent
PROGRAMS=[
    ("root_regularities", "checks.py", None),
    ("fisher_completion", "checks.py", "checks.json"),
    ("seam_response", "checks.py", "CHECKS.json"),
    ("wilson_high_modes", "check_high_modes.py", "CHECKS.json"),
]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def execute(item):
    name,script,resultfile=item
    directory=HERE/name
    source=directory/script
    before=digest(source)
    start=time.monotonic()
    env=os.environ.copy()
    env["OPENBLAS_NUM_THREADS"]="1"
    env["OMP_NUM_THREADS"]="1"
    process=subprocess.run([sys.executable,str(source)],cwd=directory,env=env,
                           capture_output=True,timeout=240)
    logs=HERE/"replay_logs"
    logs.mkdir(exist_ok=True)
    stdout=logs/(name+".stdout")
    stderr=logs/(name+".stderr")
    stdout.write_bytes(process.stdout)
    stderr.write_bytes(process.stderr)
    after=digest(source)
    valid=False
    result_digest=None
    output_error=None
    try:
        if resultfile is None:
            data=json.loads(process.stdout.decode())
            valid=data.get("status")=="PASS"
        else:
            result_path=directory/resultfile
            data=json.loads(result_path.read_text())
            result_digest=digest(result_path)
            if name=="fisher_completion":
                valid=data.get("passed") is True
            elif name=="seam_response":
                valid=b"ALL CHECKS PASS" in process.stdout and len(data)>=8
            else:
                valid=data.get("status")=="PASS"
    except Exception as error:
        output_error=repr(error)
    passed=process.returncode==0 and valid and not process.stderr and before==after
    return {"name":name,"script":str(source.relative_to(HERE)),
            "script_sha256":before,"script_unchanged":before==after,
            "exit_code":process.returncode,"declared_output_pass":valid,
            "stderr_empty":not process.stderr,"passed":passed,
            "seconds":round(time.monotonic()-start,6),
            "stdout":str(stdout.relative_to(HERE)),"stdout_sha256":digest(stdout),
            "stderr":str(stderr.relative_to(HERE)),"stderr_sha256":digest(stderr),
            "result_file":f"{name}/{resultfile}" if resultfile else None,
            "result_sha256":result_digest,"output_error":output_error}


def main():
    started=datetime.now(timezone.utc).isoformat()
    records=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(execute,item) for item in PROGRAMS]
        for future in as_completed(futures):
            record=future.result()
            records.append(record)
            print(record["name"],"PASS" if record["passed"] else "FAIL",
                  record["seconds"],"seconds",flush=True)
    report={"packet":"ETD33-ACTUAL-SOURCE-REGULARITY",
            "started_utc":started,"finished_utc":datetime.now(timezone.utc).isoformat(),
            "python":platform.python_version(),"programs":sorted(records,key=lambda x:x["name"]),
            "program_count":len(records),"passed":all(x["passed"] for x in records),
            "scope":"Root re-execution of same-team finite certificates and continuous diagnostics; not outside independent review, Lean, interval arithmetic, or interacting Wilson Gibbs simulation."}
    (HERE/"REPLAY.json").write_text(json.dumps(report,indent=2)+"\n")
    print("ALL FOUR PROGRAMS PASS" if report["passed"] else "REPLAY FAILED",flush=True)
    return 0 if report["passed"] else 1


if __name__=="__main__":
    raise SystemExit(main())
