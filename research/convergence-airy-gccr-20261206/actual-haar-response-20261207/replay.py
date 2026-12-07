#!/usr/bin/env python3
"""Recompute the exact finite logs in disposable copies, never overwriting evidence."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib, json, os, shutil, subprocess, sys, tempfile, time

HERE=Path(__file__).resolve().parent
JOBS=[
 ('AM', 'haar', 'am_checks.py', [], 'AM-CHECKS.json', 'stdout'),
 ('OM1','moments','om_checks.py',['--cycle','OM1','--output','out.json'],'OM1-CHECKS.json','out.json'),
 ('OM2','moments','om_checks.py',['--cycle','OM2','--cells','256','--output','out.json'],'OM2-CHECKS.json','out.json'),
 ('OM2-ENV','moments','om_checks.py',['--cycle','OM2-ENV','--cells','1024','--output','out.json'],'OM2-ENV-CHECKS.json','out.json'),
 ('OM3','moments','om_checks.py',['--cycle','OM3','--output','out.json'],'OM3-CHECKS.json','out.json'),
 ('SE1','strip','strip_interval.py',[],'SE1-CHECKS.json','SE1-CHECKS.json'),
 ('SE2','strip','surface_obstruction.py',[],'SE2-CHECKS.json','SE2-CHECKS.json'),
 ('SE3','strip','pinning_counterexample.py',[],'SE3-CHECKS.json','SE3-CHECKS.json'),
 ('R10-STAR','stein','stein_certificate.py',[],'STEIN-CERTIFICATE.json','stdout'),
 ('R10-ENV','stein','stein_environment.py',[],'STEIN-ENVIRONMENT.json','stdout'),
]

def digest(b):return hashlib.sha256(b).hexdigest()

def run(job):
 label,folder,script,args,expected,generated=job
 begin=time.monotonic()
 with tempfile.TemporaryDirectory(prefix='ym_actual_replay_') as tmp:
  wd=Path(tmp)/folder;shutil.copytree(HERE/folder,wd)
  env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONHASHSEED='0')
  p=subprocess.run([sys.executable,script,*args],cwd=wd,env=env,capture_output=True,timeout=600)
  if p.returncode:
   raise RuntimeError(label+' failed: '+p.stderr.decode(errors='replace'))
  actual=p.stdout if generated=='stdout' else (wd/generated).read_bytes()
  wanted=(HERE/folder/expected).read_bytes()
  equal=actual==wanted
  if not equal:
   raise AssertionError(label+' replay mismatch '+digest(actual)+' != '+digest(wanted))
  return {'id':label,'command':['python',folder+'/'+script,*args],
          'expected':folder+'/'+expected,'script_sha256':digest((wd/script).read_bytes()),
          'output_sha256':digest(actual),'bytes':len(actual),
          'byte_identical':equal,'exit_code':p.returncode,
          'elapsed_seconds':round(time.monotonic()-begin,3)}

def main():
 with ThreadPoolExecutor(max_workers=3) as pool:
  results=list(pool.map(run,JOBS))
 record={'date':'2026-12-07','status':'PASS','jobs':results,
         'distinct_checker_programs':7,'exact_output_logs':10,
         'new_etd_cycles_from_replay':0,
         'python':sys.version.split()[0],
         'scope':'finite rational/integer certificates and hostile controls only; no Monte Carlo, Lean, physical RG or continuum proof'}
 text=json.dumps(record,indent=2,ensure_ascii=False)+'\n'
 print(text)

if __name__=='__main__':main()
