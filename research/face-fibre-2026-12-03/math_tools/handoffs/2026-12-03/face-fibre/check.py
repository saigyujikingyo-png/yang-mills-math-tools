"""Cold checks on the published archive. Replay is optional and reads original seeds."""
import argparse,hashlib,json,os,re,subprocess as sp,sys,tempfile
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]
def main():
    if not __debug__:raise ValueError('enable Python assertions')
    parser=argparse.ArgumentParser()
    for name in ('lean','fixture','upstream','spot','replay'):parser.add_argument('--'+name,action='store_true')
    parser.add_argument('--jobs',type=int,default=4)
    a=parser.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    def run(*args,cwd=here):
        return sp.check_output([sys.executable,'-B',*args],cwd=cwd,env=env)
    inputs=json.loads((here/'inputs.json').read_text())
    for f,h in inputs.items():assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h,f
    for f in ('DESIGN.md','FIBRE_RUN.md','INNER.md'):
        line=next(x for x in (here/'design.sha256').read_text().splitlines() if x.endswith('  '+f))
        assert hashlib.sha256((here/f).read_bytes()).hexdigest()==line.split()[0]
    names=['fibre','audit','measure','nonlinear','local_arms','bins']
    for n in names:assert run(n+'.py')==(here/(n+'.json')).read_bytes(),n
    lean=0
    if a.lean:
        src=(here/'FaceFibre.lean').read_text()
        thms=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(thms)==len(set(thms))==16
        src+='\n'+''.join('#print axioms FaceFibre.'+n+'\n' for n in thms)
        r=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,capture_output=True,cwd=here,env=env)
        if r.returncode:raise ValueError(r.stdout+r.stderr)
        assert all('FaceFibre.'+n in r.stdout for n in thms) and 'sorryAx' not in r.stdout
        lean=len(thms)
    if a.fixture:assert b'228 complex rows' in run('fixture.py')
    if a.upstream:
        l=['--lean'] if a.lean else []
        assert b'scaled_condition' in run('check.py','--full',*l,cwd=here.parent/'edge-dual')
        assert json.loads(run('check.py',*l,cwd=here.parent/'net-time'))['inputs']==285
    replayed=0
    if a.spot or a.replay:
        import collect,numpy as np
        with tempfile.TemporaryDirectory() as s:
            exe=collect.build(Path(s))
            for name,(_,n,*_) in collect.pools.items():
                qty=n if a.replay else 1
                v=collect.collect(exe,name,qty,a.jobs)
                assert v.tobytes()==np.load(here/(name+'.npz'),allow_pickle=False)['x'][:qty].tobytes()
                replayed+=qty
        opts=[] if a.replay else ['--spot']
        for m in ['nonlinear','local_arms']:run(m+'.py',str(a.jobs),*opts)
    print(json.dumps(dict(inputs=len(inputs),checked=names,lean=lean,fixture=a.fixture,upstream=a.upstream,
                           replayed_chains=replayed,new_chains=0,physical_wilson=False)))
if __name__=='__main__':main()
