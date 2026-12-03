"""Verify the fixed upstream inputs and every regenerated report. No changes on disk."""
import argparse, hashlib, json, os, re, subprocess as sp, sys
from pathlib import Path
p=Path(__file__).resolve().parent
root=p.parents[3]
src=p.parent/'forward-rank'
def digest(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def main():
    if not __debug__:raise ValueError("Keep assertions enabled")
    ap=argparse.ArgumentParser()
    for key in ('lean','fixture','replay'):ap.add_argument('--'+key,action='store_true')
    ap.add_argument('--jobs',type=int,default=3)
    a=ap.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def run(file,*args):
        return sp.check_output([sys.executable,'-B',str(file),*args],env=env,cwd=root)
    inputs=json.loads((p/'inputs.json').read_text())
    assert len(inputs)==28
    for f,h in inputs.items():assert digest(root/f)==h,f
    frozen=(src/'frozen.sha256').read_text().splitlines()
    assert len(frozen)==5
    for line in frozen:
        h,f=line.split(maxsplit=1)
        assert digest(src/f)==h,f
    checked=[]
    for n in ('cut','band','fold','physical','measure','joint','extend'):
        assert run(p/(n+'.py'))==(p/(n+'.json')).read_bytes(),n
        checked.append(n)
    assert sum(s['vertices'] for s in json.loads((p/'joint.json').read_text()))==4680
    lean=0
    if a.lean:
        s=(p/'PastLoss.lean').read_text()
        ids=re.findall(r'^theorem (\w+)',s,re.M)
        assert len(ids)==len(set(ids))==32
        s+='\n'+''.join('#print axioms PastLoss.'+x+'\n' for x in ids)
        q=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,capture_output=True,cwd=p)
        if q.returncode:raise ValueError(q.stdout+q.stderr)
        assert 'sorryAx' not in q.stdout and all('PastLoss.'+x in q.stdout for x in ids)
        lean=len(ids)
    if a.fixture:
        data=json.loads(run(src/'fixture.py'))
        assert len(data)==4 and sum(i['entries'] for i in data)==480
        assert all(i['passed'] and i['max_abs_error']<2e-14 for i in data)
        print('Wilson matrix controls',sum(i['entries'] for i in data),file=sys.stderr)
    if a.replay:
        assert a.jobs>=1
        cmd="import replay; replay.corners("+str(a.jobs)+")"
        fields=sp.check_output([sys.executable,'-B','-c',cmd],env=env,cwd=src)
        assert fields.count(b'bitwise OK')==16
    print(json.dumps(dict(inputs=len(inputs),frozen=len(frozen),checked=checked,lean=lean,
             fixture=a.fixture,seeded_replay=16 if a.replay else 0,original_frames=9216,
             new_chains=0,physical_bound=False)))
if __name__=='__main__':main()
