#!/usr/bin/env python3
"""Replay the eight frozen ETD38 programs in independent temporary directories."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse, datetime, hashlib, json, os, platform, shutil, subprocess, sys, tempfile, time
import numpy, scipy, mpmath, sympy

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'replay'
OUT.mkdir(exist_ok=True)
JOBS=[('GI1-GI5','root/checks.py','checks.json'),
      ('GI6','root/checks_gi6.py','checks_gi6.json'),
      ('SK1-SK6','spatial_kinetic/checks.py','checks.json'),
      ('OP1-OP6','orbit_physical/checks.py','CHECKS.json'),
      ('NR1-NR2','neutral_replica/checks.py','checks.json'),
      ('GI7','root/checks_gi7.py','checks_gi7.json'),
      ('SK7-review','spatial_kinetic/REVIEW-SK7-OP-CHECKS.py','REVIEW-SK7-OP-CHECKS.json'),
      ('NR3-D','neutral_replica/check_depth.py','depth_checks.json')]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(job):
    name,rel,result=job
    source=ROOT/rel; before=sha(source)
    env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONHASHSEED='0')
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='etd38-check-') as d:
        target=Path(d)/source.name;shutil.copyfile(source,target)
        proc=subprocess.run([sys.executable,str(target)],cwd=d,env=env,capture_output=True,timeout=300)
        (OUT/(name+'.stdout')).write_bytes(proc.stdout)
        (OUT/(name+'.stderr')).write_bytes(proc.stderr)
        p=Path(d)/result
        assert proc.returncode==0,(name,proc.stderr.decode())
        assert p.exists(),name
        obj=json.loads(p.read_text())
        expected='ALL_CHECKS_PASSED' if name=='OP1-OP6' else 'PASS'
        assert obj.get('status')==expected,(name,obj.get('status'))
        dest=OUT/(name+'.json');shutil.copyfile(p,dest)
    after=sha(source)
    assert before==after,name
    assert not proc.stderr,(name,'nonempty stderr')
    author=source.parent/result
    rec={'id':name,'script':rel,'command':['python',rel],
         'execution':'byte-identical isolated copy, independent temporary working directory',
         'exit_code':proc.returncode,'status':obj['status'],'stderr_bytes':len(proc.stderr),
         'elapsed_seconds':round(time.monotonic()-start,6),
         'script_sha256_before':before,'script_sha256_after':after,
         'result':'replay/'+name+'.json','result_sha256':sha(dest),
         'author_result_sha256':sha(author),'author_result_bytes_match':sha(author)==sha(dest),
         'stdout':'replay/'+name+'.stdout','stderr':'replay/'+name+'.stderr'}
    print(name+': PASS, exit0, stderr0, unchanged script, author-output-match='+str(rec['author_result_bytes_match']),flush=True)
    return rec

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--only-new',action='store_true',help='Keep the verified five-program record and run only the three added scripts')
    args=parser.parse_args()
    prior=json.loads((ROOT/'REPLAY.json').read_text()) if args.only_new else None
    if prior:
        records=prior['runs'][:5]
        for rec in records:
            assert sha(ROOT/rec['script'])==rec['script_sha256_after']
            assert sha(ROOT/rec['result'])==rec['result_sha256']
    else: records=[]
    started=datetime.datetime.now(datetime.timezone.utc).isoformat()
    with ThreadPoolExecutor(max_workers=3) as pool: records+=list(pool.map(run,JOBS[5:] if args.only_new else JOBS))
    out={'round':'ETD38-PHYSICAL-GRAM-QUARTIC-SPECTRUM','date':'2026-12-09',
         'started_utc':started,'completed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
         'status':'PASS','programs':len(records),'runs':records,
         'prior_five_program_run':{'started_utc':prior['started_utc'],'completed_utc':prior['completed_utc']} if prior else None,
         'execution_note':'The first five programs were already replayed and byte-verified; only the three new programs were added in this invocation.' if prior else 'All eight programs replayed in this invocation.',
         'runner_repair':'Initial wrapper expected PASS for every program; OP intentionally emits ALL_CHECKS_PASSED. The wrapper now accepts that explicit per-program success value. Mathematical programs and tolerances were unchanged.',
         'versions':{'python':platform.python_version(),'numpy':numpy.__version__,'scipy':scipy.__version__,'mpmath':mpmath.__version__,'sympy':sympy.__version__},
         'environment':{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','MKL_NUM_THREADS':'1','PYTHONHASHSEED':'0'},
         'scope':'Exact finite identities and ordinary numerical/high-precision diagnostics; no interval or formal proof, external model review, full interacting4D Gibbs or target physical spectrum',
         'physical_mass_gap':'OPEN'}
    (ROOT/'REPLAY.json').write_text(json.dumps(out,indent=2)+'\n')
    print('ALL EIGHT FROZEN PROGRAMS PASS',flush=True)

if __name__=='__main__':main()
