"""Read-only reports. Regenerate the original streams in temporary directories on request."""
from pathlib import Path
import sys,subprocess as sp,hashlib,os,re,json,argparse
here=Path(__file__).resolve().parent
root=here.parents[3]
def main():
    if not __debug__:raise RuntimeError('enable assertions')
    ap=argparse.ArgumentParser()
    for k in ('lean','fixture','replay'):ap.add_argument('--'+k,action='store_true')
    ap.add_argument('--jobs',type=int,default=2)
    a=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def call(n,*args):
        return sp.check_output([sys.executable,'-B',here/(n+'.py'),*args],cwd=root,env=env)
    pins=json.loads((here/'inputs.json').read_text())
    assert len(pins)==23
    for name,d in pins.items():assert hashlib.sha256((root/name).read_bytes()).hexdigest()==d,name
    plans=(here/'frozen.sha256').read_text().splitlines()
    assert len(plans)==9
    for row in plans:
        d,name=row.split('  ',1)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==d,name
    checked=[]
    for name in ('audit','tables'):
        assert call(name)==(here/(name+'.json')).read_bytes(),name
        checked.append(name)
    n=0
    if a.lean:
        s=(here/'Residual.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==28
        s+='\n'+''.join('#print axioms RankResidual.'+i+'\n' for i in ids)
        x=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=here)
        if x.returncode:raise RuntimeError(x.stdout+x.stderr)
        assert 'sorryAx' not in x.stdout and all('RankResidual.'+i in x.stdout for i in ids)
        n=len(ids)
    if a.fixture:
        quick=call('produce','--quick','--jobs',str(a.jobs)).splitlines()
        rows=(here/'pairs.csv').read_bytes().splitlines()
        assert len(quick)==2 and all(u.split(b',')[:25]==v.split(b',')[:25] for u,v in zip(quick,rows))
    if a.replay:
        for gen,file in [('produce','pairs'),('source','source'),('holdout','hold'),('odd','odd')]:
            assert call(gen,'--jobs',str(a.jobs))==(here/(file+'.csv')).read_bytes(),file
    print(json.dumps(dict(inputs=len(pins),frozen=len(plans),checked=checked,lean=n,
        original_pairs=32,branches=64,new_chains=96,new_frames=8192,
        fixture=a.fixture,rebuilt=a.replay,physical_bound=False,events_pooled=False)))
if __name__=='__main__':main()
