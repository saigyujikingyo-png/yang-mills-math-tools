"""Check the original and new measurements, deterministic reports and optional seed replays."""
import argparse,hashlib,json,os,re,subprocess as sp,sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[3]
src=here.parent/'casimir-plane'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def seeds(all_new,jobs):
    import fresh,tempfile
    from concurrent.futures import ThreadPoolExecutor
    sys.path.insert(0,str(src))
    import generate
    z=np.load(here/'fresh6.npz',allow_pickle=False)['x']
    ids=list(range(32)) if all_new else [0,31]
    assert fresh.replay(jobs,[27000+i for i in ids]).tobytes()==z[ids].tobytes()
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(jobs) as pool:
        for L in (4,6):
            exe=Path(tmp)/str(L)
            generate.build(exe,L)
            for name,samples,numbers in [('box',[0,63],[0,63]),('new',[0,15],[2048,2063])]:
                x=np.load(src/(name+str(L)+'.npz'),allow_pickle=False)['x']
                for i,raw in zip(samples,pool.map(lambda j:generate.run(exe,j,1),numbers)):
                    assert raw==x[i].tobytes(),(L,name,i)
                    print(L,name,i,'bitwise',file=sys.stderr,flush=True)
    return len(ids)+8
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
    assert len(inputs)==37
    for f,h in inputs.items():assert digest(root/f)==h,f
    assert digest(here/'frozen.sha256')=='0b0ebe7a03e7abbd4ce82056cc1cd54a29e44d9cfd75491d6d108ed78072cf5e'
    assert digest(here/'fresh6.npz')=='05e6c68c184ddd28225d8eedbb9565759ec898b8179ca2657b90d85c870f54b9'
    for d,file,number in ((src,'hold',4),(src,'frozen',6),(here,'frozen',8)):
        frozen=(d/(file+'.sha256')).read_text().splitlines()
        assert len(frozen)==number
        for line in frozen:
            h,f=line.split(maxsplit=1)
            assert digest(d/f)==h,f
    checked=[]
    for n in ('algebra','dual','previous','measure','position'):
        assert run(n+'.py')==(here/(n+'.json')).read_bytes(),n
        checked.append(n)
    lean=0
    if a.lean:
        s=(here/'BufferResidual.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==30
        s+='\n'+''.join('#print axioms BufferResidual.'+x+'\n' for x in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=here)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('BufferResidual.'+x in q.stdout for x in ids)
        lean=len(ids)
    if a.fixture:
        data=json.loads(run('fixture.py',cwd=src))
        assert len(data)==2 and sum(x['entries'] for x in data)==800
        assert all(x['passed'] and x['max_abs_error']<2e-14 for x in data)
        new=json.loads(run('position.py','--fixture'))
        assert new['entries']==560 and new['maximum']<2e-14
        print('Explicit Wilson matrix controls: 800 + 560',file=sys.stderr)
    n=0
    if a.replay or a.sample:
        assert a.jobs>0
        n=seeds(a.replay,a.jobs)
    print(json.dumps(dict(inputs=len(inputs),frozen=len(frozen),checked=checked,lean=lean,
          fixture=a.fixture,seeded_replay=n,original_frames=8960,new_chains=32,
          new_frames=1792,physical_bound=False)))
if __name__=='__main__':main()
