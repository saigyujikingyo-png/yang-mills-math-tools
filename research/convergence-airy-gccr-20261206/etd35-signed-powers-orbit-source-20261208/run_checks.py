#!/usr/bin/env python3
"""Fresh deterministic-input replays; no external source fetching or Gibbs sampling."""
from pathlib import Path
import concurrent.futures, hashlib, json, os, platform, subprocess, sys, time
ROOT=Path(__file__).resolve().parent
CASES=[
 ("cycle_dynamics/checks.py","cycle_dynamics/CHECKS.json","cycle_dynamics/CHECKS.log","cycle_dynamics/CHECKS.stderr"),
 ("signed_transport/checks.py","signed_transport/CHECKS.json","signed_transport/RUN.log","signed_transport/RUN.stderr"),
 ("physical_sources/checks.py","physical_sources/CHECKS.json","physical_sources/checks.run.log","physical_sources/checks.stderr"),
 ("root/check_adjoint.py","root/ADJOINT-CHECKS.json","root/ADJOINT-CHECKS.log","root/ADJOINT-CHECKS.stderr"),
 ("root/check_center.py","root/CENTER-CHECKS.json","root/CENTER-CHECKS.log","root/CENTER-CHECKS.stderr"),
]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def run_case(case):
 script,result,log,err=case
 before=sha(ROOT/script); started=time.monotonic()
 env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
 proc=subprocess.run([sys.executable,str(ROOT/script)],cwd=ROOT,env=env,capture_output=True)
 (ROOT/log).write_bytes(proc.stdout); (ROOT/err).write_bytes(proc.stderr)
 record={"script":script,"command":[sys.executable,script],"exit_code":proc.returncode,
         "elapsed_seconds":time.monotonic()-started,"script_sha256_before":before,
         "script_sha256_after":sha(ROOT/script),"stdout":log,"stderr":err,
         "stderr_bytes":len(proc.stderr),"result":result}
 try:
  stdout=json.loads(proc.stdout)
  obj=json.loads((ROOT/result).read_text())
  record.update(json_complete=True,stdout_equals_result=stdout==obj,
                reported_pass=obj.get("status")=="PASS" or obj.get("all_checks_passed") is True,
                result_sha256=sha(ROOT/result),stdout_sha256=sha(ROOT/log),
                stderr_sha256=sha(ROOT/err))
  record["passed"]=(proc.returncode==0 and not proc.stderr and
                    record["script_sha256_after"]==before and
                    record["stdout_equals_result"] and record["reported_pass"])
 except Exception as exc:
  record.update(passed=False,json_complete=False,error=repr(exc))
 return record
def main():
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
  results=list(pool.map(run_case,CASES))
 import numpy,scipy,mpmath
 payload={"date":"2026-12-08","round":"ETD35","status":"PASS" if all(r["passed"] for r in results) else "FAIL",
          "programs":len(results),"python":sys.version.split()[0],"platform":platform.platform(),
          "numpy":numpy.__version__,"scipy":scipy.__version__,"mpmath":mpmath.__version__,
          "scope":"Exact finite Fraction/GF2 checks and floating/high-precision diagnostics; no interval arithmetic, Lean, or interacting 4D Wilson Gibbs.",
          "checks":results,"events_added":0}
 (ROOT/"REPLAY.json").write_text(json.dumps(payload,indent=2)+"\n")
 print(json.dumps({"status":payload["status"],"programs":len(results),
                   "checks":[{k:r[k] for k in ["script","exit_code","stderr_bytes","passed","elapsed_seconds"]} for r in results]}))
 return 0 if payload["status"]=="PASS" else 1
if __name__=="__main__": raise SystemExit(main())

