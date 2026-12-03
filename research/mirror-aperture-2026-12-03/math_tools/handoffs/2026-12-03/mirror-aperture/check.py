"""Rebuild every new table, optionally replay the complete independent upstream package."""
import argparse, hashlib, json, os, re, subprocess as sp, sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
ENV=dict(os.environ,OPENBLAS_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
UP=HERE.parent/"mirror-prefix"


def run():
    if not __debug__:raise RuntimeError('Do not disable assertions')
    parser=argparse.ArgumentParser()
    for arg in ('lean','full','replay'):
        parser.add_argument('--'+arg,action='store_true')
    parser.add_argument('--jobs',type=int,default=2)
    args=parser.parse_args()
    files=(HERE/'inputs.sha256').read_text().splitlines()
    assert len(files)==156
    for row in files:
        h,path=row.split('  ',1)
        assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    print('Original 156 files match',flush=True)
    for name in ('rows','contrast','width'):
        output=sp.check_output([sys.executable,'-B',HERE/(name+'.py')],cwd=ROOT,env=ENV)
        assert json.loads(output)==json.loads((HERE/(name+'.json')).read_text()),name
        print(name,'replayed',flush=True)
    if args.lean:
        s=(HERE/'MirrorAperture.lean').read_text()
        names=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(names)==24
        s+='\n'+''.join('#print axioms MirrorAperture.'+n+'\n' for n in names)
        out=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,
                   env=ENV,cwd=ROOT/'math_tools/lean')
        if out.returncode:raise RuntimeError(out.stdout+out.stderr)
        assert 'sorryAx' not in out.stdout and all('MirrorAperture.'+n in out.stdout for n in names)
        print('24 Lean scalar checks without sorryAx',flush=True)
    if args.full:
        sp.run([sys.executable,'-B',UP/'check.py','--full']+(['--lean'] if args.lean else []),
               cwd=ROOT,env=ENV,check=True)
    if args.replay:
        assert 1<=args.jobs<=32
        sp.run([sys.executable,'-B',UP/'generate.py',str(args.jobs)],cwd=ROOT,env=ENV,check=True)
        print('All original 8448 frames replayed',flush=True)
    print('Mirror aperture checks completed',flush=True)


if __name__=='__main__':run()
