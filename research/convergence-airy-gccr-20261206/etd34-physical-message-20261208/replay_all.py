#!/usr/bin/env python3
"""Fresh root replay of the five frozen author programs. Not a formal proof."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
TASKS=(("joint_response","joint_response/checks.py","checks.json"),
       ("message_capacity","message_capacity/checks.py","checks.json"),
       ("physical_transfer","physical_transfer/checks.py",None),
       ("physical_pins","physical_transfer/pin_checks.py",None),
       ("topological_source","topological_source/checks.py","checks.json"))
def now():return datetime.now(timezone.utc).isoformat()
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def run(task):
    name,script_path,result_name=task
    script=ROOT/script_path
    folder=script.parent
    before=digest(script)
    author_result=folder/result_name if result_name is not None else None
    original_result=author_result.read_bytes() if author_result is not None and author_result.exists() else None
    started=now()
    env=os.environ.copy()
    env["OPENBLAS_NUM_THREADS"]="1"
    env["OMP_NUM_THREADS"]="1"
    result=subprocess.run([sys.executable,str(script)],cwd=folder,
                          env=env,capture_output=True,text=True,timeout=180)
    ended=now()
    log=ROOT/"replay"
    log.mkdir(exist_ok=True)
    stdout=log/(name+".stdout")
    stderr=log/(name+".stderr")
    stdout.write_text(result.stdout)
    stderr.write_text(result.stderr)
    try:
        parsed=json.loads(result.stdout)
        status=parsed.get("status")
    except (ValueError,AttributeError):
        status="STDOUT_NOT_JSON"
    result_file=log/(name+".checks.json")
    if author_result is None:
        # This author program emits the full report to stdout.
        result_file.write_text(result.stdout)
    else:
        result_file.write_bytes(author_result.read_bytes())
    # Keep the author's immutable timing/hash report, and preserve our fresh
    # result separately. Scripts are never edited by this runner.
    if original_result is not None:
        author_result.write_bytes(original_result)
    elif author_result is not None and author_result.exists():
        author_result.unlink()
    entry=dict(name=name,script=str(script.relative_to(ROOT)),started_utc=started,
               ended_utc=ended,exit_code=result.returncode,
               stdout_json_status=status,stderr_empty=not result.stderr,
               script_sha256_before=before,script_sha256_after=digest(script),
               stdout=str(stdout.relative_to(ROOT)),stdout_sha256=digest(stdout),
               stderr=str(stderr.relative_to(ROOT)),stderr_sha256=digest(stderr),
               result=str(result_file.relative_to(ROOT)),result_sha256=digest(result_file))
    entry["passed"]=(result.returncode==0 and status=="PASS" and not result.stderr
                     and entry["script_sha256_before"]==entry["script_sha256_after"])
    return entry

if __name__=="__main__":
    started=now()
    with ThreadPoolExecutor(max_workers=5) as pool:
        results=list(pool.map(run,TASKS))
    record=dict(packet="ETD34-PHYSICAL-MESSAGE",started_utc=started,ended_utc=now(),
                runner_sha256=digest(Path(__file__)),python=sys.version,
                status="PASS" if all(r["passed"] for r in results) else "FAIL",
                scope="Root execution of unchanged author programs; exact finite checks and numerical diagnostics retain their individual scopes. No full Wilson Gibbs, Lean, interval or independent external-model verification.",
                programs=results)
    (ROOT/"REPLAY.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps({"status":record["status"],"programs":[
        {"name":r["name"],"exit_code":r["exit_code"],"passed":r["passed"]}
        for r in results]},indent=2))
    sys.exit(0 if record["status"]=="PASS" else 1)
