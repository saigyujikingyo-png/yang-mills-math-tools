"""Read-only fixed-input and result check. Optional temporary C++ rebuilds."""
from pathlib import Path
import sys,os,argparse,subprocess as sp,hashlib,json,re

p=Path(__file__).resolve().parent
root=p.parents[3]
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def main():
    if not __debug__:raise ValueError('Keep assertions enabled')
    parser=argparse.ArgumentParser()
    for k in ('lean','replay','fixture'):parser.add_argument('--'+k,action='store_true')
    parser.add_argument('--jobs',type=int,default=2)
    a=parser.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def run(name,*args):
        return sp.check_output([sys.executable,'-B',str(p/(name+'.py')),*args],env=env,cwd=root)
    source=json.loads((p/'inputs.json').read_text())
    assert len(source)==10
    for f,h in source.items():assert digest(root/f)==h,f
    frozen=0
    for n in ['frozen.sha256','confirm.sha256']:
        for line in (p/n).read_text().splitlines():
            h,nm=line.split('  ',1)
            assert digest(p/nm)==h,nm
            frozen+=1
    assert frozen==9
    assert digest(p/'frozen.sha256')=='7049c419831641bf201a56509d44bd46c9ff596c4dcc8ff0de3cf65cb0816c87'
    assert digest(p/'confirm.sha256')=='4e4fea7018a7e4ac98653fd82550e29570781a4c1c292c2286bd05f2b9c80e5e'
    assert digest(p/'block.npz')=='351bdbc98ca9ecad3bf2960e8950539caf37d0e4dc4636e3b16e7f6895dd3f00'
    checked=[]
    for n in ('area','blind','visible','sample'):
        assert run(n)==(p/(n+'.json')).read_bytes(),n
        checked.append(n)
    report=json.loads((p/'sample.json').read_text())
    assert report['first']['predeclared']['lower']>9.9671e-6
    assert report['second']['predeclared']['lower']>7.31897e-7
    assert not report['pooled'] and not report['physical_bound']
    lean=0
    if a.lean:
        src=(p/'EventArea.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(ids)==len(set(ids))==23
        src+='\n'+''.join('#print axioms EventArea.'+x+'\n' for x in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,capture_output=True,cwd=p)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('EventArea.'+x in q.stdout for x in ids)
        lean=len(ids)
    if a.fixture:
        msg=run('fixture')
        assert b'384 entries' in msg
        print(msg.decode().strip(),file=sys.stderr)
    if a.replay:
        import io,numpy as np
        for name,out in [('generate','rows'),('independent','block')]:
            rebuilt=np.load(io.BytesIO(run(name,'--jobs',str(a.jobs))),allow_pickle=False)['rows']
            stored=np.load(p/(out+'.npz'),allow_pickle=False)['rows']
            assert rebuilt.tobytes()==stored.tobytes()
    print(json.dumps(dict(inputs=len(source),frozen=frozen,checked=checked,lean=lean,
      fixture=a.fixture,replay=a.replay,new_chains=64,new_frames=report['frames'],
      events_pooled=False,physical_bound=False)))
if __name__=='__main__':main()
