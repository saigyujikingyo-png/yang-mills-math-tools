"""Zero-cycle replay of frozen checks in temporary copies; no author edits."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,os,platform,shutil,subprocess,sys,tempfile,time

ROOT=Path(__file__).resolve().parent
JOBS=[('survival','check_survival.py','CHECKS.json',True),
      ('collars','checks.py','CHECKS.json',False),
      *[('transverse',f'check_tw{i}.py',f'TW{i}-CHECKS.json',False) for i in range(1,6)],
      ('scalar','ds_checks.py','DS-CHECKS.json',True)]

def digest(b):return hashlib.sha256(b).hexdigest()
def run(job):
    folder,script,output,writes=job
    original=ROOT/folder
    expected=(original/output).read_bytes()
    with tempfile.TemporaryDirectory(prefix='ym-twenty-replay-') as td:
        work=Path(td)/folder
        shutil.copytree(original,work,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
        start=time.monotonic()
        p=subprocess.run([sys.executable,script],cwd=work,env=env,capture_output=True,text=False,timeout=240)
        if p.returncode:raise RuntimeError((folder,script,p.returncode,p.stderr.decode()))
        actual=(work/output).read_bytes() if writes else p.stdout
        assert actual==expected,(folder,script,'output is not byte-identical')
        data=json.loads(actual)
        n=next((data[k] for k in ['total_assertions','assertions_exact','exact_assertions',
                                 'exact_rational_assertions','assertions'] if k in data),None)
        if isinstance(n,dict):n=sum(n.values())
        assert isinstance(n,int) and n>0,(folder,script,'missing assertion count')
        return {'directory':folder,'script':script,'exit_code':0,'output':output,
                'byte_identical':True,'json_equivalent':json.loads(expected)==data,
                'exact_assertions':n,'script_sha256':digest((original/script).read_bytes()),
                'output_sha256':digest(actual),'elapsed_seconds':round(time.monotonic()-start,3)}

if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(run,JOBS))
    import sympy
    out={'status':'PASS','new_etd_cycles':0,'main_programs':len(results),
         'python':platform.python_version(),'sympy':sympy.__version__,'runs':results,
         'exact_assertions_total':sum(r['exact_assertions'] for r in results),
         'note':'Exact output bytes compared in temporary copies. Assertion totals count code checks, not mathematical cycles. TW5 floating quadrature is not run or certified here.'}
    print(json.dumps(out,indent=2))
