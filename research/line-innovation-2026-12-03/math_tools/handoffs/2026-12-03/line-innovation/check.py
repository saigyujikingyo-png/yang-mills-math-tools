"""Read-only verification of the seven reports and the original and new inputs."""
from pathlib import Path
import argparse,hashlib,io,json,os,re,subprocess as sp,sys
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[3]
src=here.parent/'line-transfer'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    if not __debug__:raise ValueError('Keep assertions enabled')
    ap=argparse.ArgumentParser()
    for k in ('lean','fixture','sample','replay'):ap.add_argument('--'+k,action='store_true')
    ap.add_argument('--jobs',type=int,default=3)
    a=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    def run(*args,cwd=here):
        return sp.check_output([sys.executable,'-B',*args],env=env,cwd=cwd)
    inputs=json.loads((here/'inputs.json').read_text())
    assert len(inputs)==27
    for f,h in inputs.items():assert digest(root/f)==h,f
    assert digest(here/'frozen.sha256')=='ae15c5e41c99da9d514152c31c258f23bd380425af8a0662699d4e851e6a9c51'
    assert digest(here/'fresh6.npz')=='d490789435767018aacc44d81355aff5b4ca1365f2e41c1c14ea8952d6001e40'
    for d,number in ((src,6),(here,7)):
        frozen=(d/'frozen.sha256').read_text().splitlines()
        assert len(frozen)==number
        for line in frozen:
            h,f=line.split(maxsplit=1)
            assert digest(d/f)==h,f
    checked=[]
    for n in ('orbit','contact','strip','pairs','measure','independent','escape'):
        assert run(n+'.py')==(here/(n+'.json')).read_bytes(),n
        checked.append(n)
    # Compare the independently compiled rational rows before touching any data.
    test="""import numpy as np,independent,measure
x=np.eye(20,dtype=int).reshape(20,5,4).astype(object)
assert np.array_equal(measure.rows().T,np.array([independent.translate(z) for z in x],dtype=object))
"""
    run('-c',test)
    lean=0
    if a.lean:
        s=(here/'LineInnovation.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==30
        s+='\n'+''.join('#print axioms LineInnovation.'+x+'\n' for x in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=here)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('LineInnovation.'+x in q.stdout for x in ids)
        lean=len(ids)
    if a.fixture:
        data=json.loads(run('fixture.py',cwd=src))
        assert len(data)==2 and sum(x['entries'] for x in data)==320
        assert all(x['passed'] and x['max_abs_error']<2e-14 for x in data)
        print('Original Wilson matrix controls: 320',file=sys.stderr)
    n=0
    if a.replay or a.sample:
        assert a.jobs>0
        old=run('-c','import replay; replay.corners('+str(a.jobs)+')',cwd=src)
        assert old.count(b'bitwise OK')==8
        n=8
        if a.replay:
            z=np.load(io.BytesIO(run('fresh.py',str(a.jobs))),allow_pickle=False)['x']
            assert z.tobytes()==np.load(here/'fresh6.npz',allow_pickle=False)['x'].tobytes()
            n+=32
        else:
            cmd="""from fresh import *
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'new'
    build(exe,6)
    z=np.load('fresh6.npz',allow_pickle=False)['x']
    for i in (0,31):assert z[i].tobytes()==run(exe,16000+i,1)
"""
            run('-c',cmd)
            n+=2
    print(json.dumps(dict(inputs=len(inputs),frozen=len(frozen),checked=checked,lean=lean,
          fixture=a.fixture,seeded_replay=n,original_frames=7168,new_chains=32,
          new_frames=1792,physical_bound=False)))
if __name__=='__main__':main()
