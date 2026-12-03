"""Read-only verification. Builds and replays use private temporary directories."""
import argparse, hashlib, io, json, os, re, subprocess as sp, sys
from pathlib import Path
p=Path(__file__).resolve().parent
root=p.parents[3]
def digest(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def main():
    if not __debug__:raise ValueError("Keep assertions enabled")
    ap=argparse.ArgumentParser()
    for key in ('lean','fixture','replay'):ap.add_argument('--'+key,action='store_true')
    ap.add_argument('--jobs',type=int,default=4)
    a=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def run(name,*args):
        return sp.check_output([sys.executable,'-B',str(p/(name+'.py')),*args],env=env,cwd=root)
    src=json.loads((p/'inputs.json').read_text())
    assert len(src)==19
    for f,h in src.items():assert digest(root/f)==h,f
    path=p/'frozen.sha256'
    assert digest(path)=='031b81b73f918067682628881eeb17d6b26cc59ce0e2d8f3397ae24ef8e54d00'
    frozen=path.read_text().splitlines()
    assert len(frozen)==9
    for line in frozen:
        h,f=line.split(maxsplit=1)
        assert digest(p/f)==h,f
    for n,h in [(8,'84516512fc8aef3f603b3c4e28ab0462ebd7ac4488b8e8bb5a23a5f3cb9dd41a'),
                (12,'aa9ce203994fecba697fe7ac414dd43ad032a475c26a51d6e56f1139af6080b5')]:
        assert digest(p/('fresh%d.npz'%n))==h
    checked=[]
    for n in ('angle','width','volume','packet','measure','audit'):
        assert run(n)==(p/(n+'.json')).read_bytes(),n
        checked.append(n)
    audit=json.loads((p/'audit.json').read_text())
    assert [s['planned_eighth_positive'] for s in audit['sides']]==[False,True]
    assert audit['transformed']==196608 and audit['frame_entries']==245760
    assert not audit['physical_bound']
    lean=0
    if a.lean:
        s=(p/'AngularResidual.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==31
        s+='\n'+''.join('#print axioms AngularResidual.'+x+'\n' for x in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=p)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('AngularResidual.'+x in q.stdout for x in ids)
        lean=len(ids)
    if a.fixture:
        msg=run('fixture').decode().strip()
        assert "'entries': 320" in msg and "'direct': 128" in msg
        print(msg,file=sys.stderr)
    if a.replay:
        import numpy as np
        for n in (8,12):
            data=run('generate',str(n),'--jobs',str(a.jobs))
            rebuilt=np.load(io.BytesIO(data),allow_pickle=False)['raw']
            stored=np.load(p/('fresh%d.npz'%n),allow_pickle=False)['raw']
            assert rebuilt.shape==stored.shape==(64,48,2,5,4)
            assert rebuilt.tobytes()==stored.tobytes()
    print(json.dumps(dict(inputs=len(src),frozen=len(frozen),checked=checked,lean=lean,
             fixture=a.fixture,replay=a.replay,new_chains=128,new_frames=6144,
             planned_positive=15,planned_total=16,physical_bound=False)))
if __name__=='__main__':main()
