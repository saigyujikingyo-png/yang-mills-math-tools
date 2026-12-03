"""Read-only verification. Rebuilds use temporary directories."""
from pathlib import Path
import argparse,os,subprocess as sp,json,sys,hashlib,re,io
p=Path(__file__).resolve().parent
root=p.parents[3]
def digest(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def main():
    if not __debug__:raise ValueError('Keep assertions enabled')
    ap=argparse.ArgumentParser()
    for k in ['lean','fixture','replay']:ap.add_argument('--'+k,action='store_true')
    ap.add_argument('--jobs',type=int,default=2)
    a=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def run(name,*args):
        return sp.check_output([sys.executable,'-B',str(p/(name+'.py')),*args],env=env,cwd=root)
    src=json.loads((p/'inputs.json').read_text())
    assert len(src)==19
    for f,h in src.items():assert digest(root/f)==h,f
    hashes=['cd6f888076af0a3a18b6f9de489232c659beba490613cd734c1a81af027a1498',
            'a6628972eb05dfce6787d85f37f3c2e86aff32f71268fa60c7f6615a9fb7db93']
    frozen=0
    for key,h in zip(['frozen','strata'],hashes):
        path=p/(key+'.sha256')
        assert digest(path)==h
        for line in path.read_text().splitlines():
            sh,f=line.split(maxsplit=1)
            assert digest(p/f)==sh,f
            frozen+=1
    assert frozen==13
    assert digest(p/'strata.npz')=='c27e689b939cdfbe50ce05d63d9ded69037d95baf25fbcddaac5a8f25fa50c77'
    checked=[]
    for n in ['project','seams','blind','sample','groups']:
        assert run(n)==(p/(n+'.json')).read_bytes(),n
        checked.append(n)
    samp=json.loads((p/'sample.json').read_text())
    ext=json.loads((p/'groups.json').read_text())
    assert len(samp['simultaneous'])==3 and all(q['lower']>0 for q in samp['simultaneous'].values())
    for g in ['hot','cold']:
        rows=ext['simultaneous'][g]
        assert len(rows)==4 and all(q['lower']>0 for q in rows.values())
        assert rows['benefit']['lower']>1.82069e-7
    assert samp['simultaneous']['cross']['hot_minus_cold_se']>3.26
    assert not samp['physical_bound'] and not ext['physical_bound']
    lean=0
    if a.lean:
        s=(p/'SeamPair.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==26
        s+='\n'+''.join('#print axioms SeamPair.'+x+'\n' for x in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=p)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('SeamPair.'+x in q.stdout for x in ids)
        lean=len(ids)
    if a.fixture:
        msg=run('fixture').decode().strip()
        assert "'entries': 384" in msg
        print(msg,file=sys.stderr)
    if a.replay:
        import numpy as np
        for name,out in [('generate','rows'),('strata','strata')]:
            rebuilt=np.load(io.BytesIO(run(name,'--jobs',str(a.jobs))),allow_pickle=False)['rows']
            stored=np.load(p/(out+'.npz'),allow_pickle=False)['rows']
            assert rebuilt.tobytes()==stored.tobytes()
    print(json.dumps(dict(inputs=len(src),frozen=frozen,checked=checked,lean=lean,
        fixture=a.fixture,replay=a.replay,new_chains=64,new_frames=4096,events_pooled=False,physical_bound=False)))
if __name__=='__main__':main()
