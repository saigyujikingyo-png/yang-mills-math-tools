"""Verify reports read-only. Optional Wilson reproductions use a temporary build."""
from pathlib import Path
from hashlib import sha256
import argparse,json,subprocess as sp,sys,os,re
p=Path(__file__).resolve().parent
root=p.parents[3]
def main():
    if not __debug__:raise ValueError('Do not disable assertions')
    a=argparse.ArgumentParser()
    for opt in ['fixture','lean','replay']:a.add_argument('--'+opt,action='store_true')
    a.add_argument('--jobs',type=int,default=2)
    o=a.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def run(name,*args):
        return sp.check_output([sys.executable,'-B',p/(name+'.py'),*args],env=env,cwd=root)
    pins=json.loads((p/'inputs.json').read_text())
    assert len(pins)==15
    for f,h in pins.items():assert sha256((root/f).read_bytes()).hexdigest()==h,f
    frozen=(p/'frozen.sha256').read_text().splitlines()
    assert len(frozen)==7
    for z in frozen:
        h,f=z.split('  ',1)
        assert sha256((p/f).read_bytes()).hexdigest()==h,f
    assert sha256((p/'lines.npz').read_bytes()).hexdigest()=='073f56b7839d8c17b6f8a007d32b656d52e266457a3251103016d28c8b45e96e'
    checked=[]
    for name in ['controls','sharp','sample']:
        assert run(name)==(p/(name+'.json')).read_bytes(),name
        checked.append(name)
    l=0
    if o.lean:
        s=(p/'Difference.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==24
        s+='\n'+''.join('#print axioms PhaseDifference.'+i+'\n' for i in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=p)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('PhaseDifference.'+i in q.stdout for i in ids)
        l=len(ids)
    if o.fixture:
        out=run('fixture')
        assert b'275 entries' in out
        print(out.decode().strip(),file=sys.stderr)
    if o.replay:
        assert run('produce','--jobs',str(o.jobs))==(p/'circle.csv').read_bytes()
        import numpy as np,io
        result=run('lines','--jobs',str(o.jobs))
        assert np.array_equal(np.load(io.BytesIO(result),allow_pickle=False)['rows'],np.load(p/'lines.npz',allow_pickle=False)['rows'])
    sample=json.loads((p/'sample.json').read_text())
    assert sample['joint_lower']>2.85691e-7 and sample['same_event_all_10'] and not sample['pooled']
    print(json.dumps(dict(inputs=len(pins),frozen=len(frozen),checked=checked,lean=l,
        new_chains=80,new_frames=sample['frames'],fixture=o.fixture,rebuilt=o.replay,
        physical_bound=False,events_pooled=False)))
if __name__=='__main__':main()
