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
    assert len(src)==16
    for f,h in src.items():assert digest(root/f)==h,f
    hashes=['6c0068f36361e8e9bb39a203bc65ba3a719f8376ce5b8217d0c2e6fb43c437a2',
            'f2909982f0a9f0b6cca744b2506607053e931b4f33cb5bd12a1f27f53aebe4b0']
    frozen=0
    for key,h in zip(['frozen','starts'],hashes):
        path=p/(key+'.sha256')
        assert digest(path)==h
        for line in path.read_text().splitlines():
            sh,f=line.split(maxsplit=1)
            assert digest(p/f)==sh,f
            frozen+=1
    assert frozen==14
    assert digest(p/'starts.npz')=='e81e835c373947931e79d133854764b24fbe738e19caf38d360b3bc961cfa784'
    checked=[]
    for n in ['table','four','window','well','measure','starts','audit']:
        assert run(n)==(p/(n+'.json')).read_bytes(),n
        checked.append(n)
    samp=json.loads((p/'measure.json').read_text())
    ext=json.loads((p/'starts.json').read_text())
    rows=samp['primary']['rows']
    assert len(rows)==9 and all(q['lower']>0 for q in rows)
    assert all(abs(rows[i]['diff_se'])>2.86 for i in [3,6,7])
    assert len(ext['results'])==3
    for item in ext['results'].values():
        assert abs(item['diff_se'])<1.56 and all(item[g]['lower']>0 for g in ['cold','hot'])
    assert not samp['physical_bound'] and not ext['physical_bound']
    lean=0
    if a.lean:
        s=(p/'MirrorCone.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==30
        s+='\n'+''.join('#print axioms MirrorCone.'+x+'\n' for x in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=p)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('MirrorCone.'+x in q.stdout for x in ids)
        lean=len(ids)
    if a.fixture:
        msg=run('fixture').decode().strip()
        assert "'entries': 544" in msg
        print(msg,file=sys.stderr)
    if a.replay:
        import numpy as np
        for name,out in [('generate','rows'),('starts','starts')]:
            rebuilt=np.load(io.BytesIO(run(name,'--jobs',str(a.jobs))),allow_pickle=False)['rows']
            stored=np.load(p/(out+'.npz'),allow_pickle=False)['rows']
            assert rebuilt.tobytes()==stored.tobytes()
    print(json.dumps(dict(inputs=len(src),frozen=frozen,checked=checked,lean=lean,
        fixture=a.fixture,replay=a.replay,new_chains=128,new_frames=8192,events_pooled=False,physical_bound=False)))
if __name__=='__main__':main()
