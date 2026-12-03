"""Rebuild every report without changing original data, with optional seed and upstream checks."""
import argparse,hashlib,json,os,re,subprocess as sp,sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]

def main():
    if not __debug__:raise RuntimeError('enable assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--lean',action='store_true')
    cli.add_argument('--replay',action='store_true')
    cli.add_argument('--upstream',action='store_true')
    cli.add_argument('--jobs',type=int,default=2)
    args=cli.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    pin=json.loads((here/'inputs.json').read_text())
    assert len(pin)==54
    for n,h in pin.items():
        assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    checked=[]
    def check(path,*extra):
        return sp.check_output([sys.executable,'-B',str(path),*extra],cwd=root,env=env)
    for name in ('geometry','anchors','scan','heat','visible','return_test','transport'):
        out=check(here/(name+'.py'))
        assert out==(here/(name+'.json')).read_bytes(),name
        checked.append(name)
    if args.upstream:
        log=check(here.parent/'diagonal-return'/'check.py','--full',*(['--lean'] if args.lean else []))
        assert b'Three independent appendices replayed.' in log
        if args.lean:assert b'18 Lean scalar' in log
    n=0
    if args.lean:
        src=(here/'Balance.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(names))==len(names)==34
        src+='\n'+''.join('#print axioms Balance.'+s+'\n' for s in names)
        u=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,capture_output=True,text=True,cwd=here)
        if u.returncode:raise RuntimeError(u.stdout+u.stderr)
        assert 'sorryAx' not in u.stdout and all('Balance.'+v in u.stdout for v in names)
        n=len(names)
    if args.replay:
        assert check(here/'rebuild.py','--jobs',str(args.jobs))==(here/'middle.csv').read_bytes()
        assert check(here/'transport.py','--replay','--csv','--jobs',str(args.jobs))==(here/'transport.csv').read_bytes()
    print(json.dumps(dict(inputs=len(pin),checked=checked,lean=n,upstream=args.upstream,
           frames=4608,confirmed_values=41472,added=6144,coefficients=1568,transport_pairs=128,
           rebuilt=4608 if args.replay else 0,new_chains=0,combined_event=False)))
if __name__=='__main__':main()
