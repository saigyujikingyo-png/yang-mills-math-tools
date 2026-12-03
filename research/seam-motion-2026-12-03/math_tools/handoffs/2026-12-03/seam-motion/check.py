"""Verify the recorded handoff from a clean release. All builds are temporary."""
import argparse, hashlib, json, os, re, subprocess as sp, sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]

def main():
    if not __debug__:raise RuntimeError('run with assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lean',action='store_true')
    p.add_argument('--replay',action='store_true',help='rebuild all 736 arm results on the 16 archived fields')
    p.add_argument('--jobs',type=int,default=2)
    a=p.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    pin=json.loads((here/'inputs.json').read_text())
    assert len(pin)==27
    for name,h in pin.items():
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
    checked=[]
    for name in ('colour','transport','endpoint','reading'):
        s=sp.check_output([sys.executable,'-B',str(here/(name+'.py'))],cwd=root,env=env)
        assert s==(here/(name+'.json')).read_bytes(),name
        checked.append(name)
    n=0
    if a.lean:
        src=(here/'SeamMotion.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(set(names))==len(names)==22
        src+='\n'+''.join('#print axioms SeamMotion.'+j+'\n' for j in names)
        u=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,capture_output=True,text=True,cwd=here)
        if u.returncode:raise RuntimeError(u.stdout+u.stderr)
        assert 'sorryAx' not in u.stdout and all('SeamMotion.'+j in u.stdout for j in names)
        n=len(names)
    if a.replay:
        for name,opts in [('work',[]),('mixed',['--mixed']),('long',['--long'])]:
            s=sp.check_output([sys.executable,'-B',str(here/'replay.py'),'--jobs',str(a.jobs),*opts],cwd=root,env=env)
            assert s==(here/(name+'.csv')).read_bytes(),name
    print(json.dumps(dict(inputs=len(pin),checked=checked,lean=n,archived_fields=16,
                          physical_arm_rows=736,rebuilt=736 if a.replay else 0,
                          new_chains=0,thermal_only=True,combined_event=False)))
if __name__=='__main__':main()
