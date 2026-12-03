"""Portable replay for the observed shifts and the conditional large-volume bounds."""
import argparse,hashlib,json,os,re,subprocess as sp,sys,tempfile
from pathlib import Path
from scipy.stats import t
import numpy as np
base=Path(__file__).resolve().parent
root=base.parents[3]
def verify():
    if not __debug__:raise RuntimeError
    p=argparse.ArgumentParser()
    for opt in ('lean','replay','old'):p.add_argument('--'+opt,action='store_true')
    p.add_argument('--jobs',type=int,default=8)
    a=p.parse_args()
    for line in (base/'frozen.sha256').read_text().splitlines():
        h,f=line.split()
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h
    assert hashlib.sha256((base/'chains.csv').read_bytes()).hexdigest()=='6794bc15666086e9d4e74fd54e28b8f4f8fd14941c6b02c0108c6f145dab24cb'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1')
    sp.run([sys.executable,'-B',base.parent/'adaptive-seed/check.py'],cwd=root,env=env,check=True)
    assert json.loads(sp.check_output([sys.executable,'-B',base/'bounds.py'],cwd=root,env=env))==json.loads((base/'report.json').read_text())
    print('32 new chains, projection controls and 1500 additional axis inequalities OK')
    for m in (6,12):
        data=json.loads((base/f'm{m}.json').read_text())
        values=np.array([x['orbit'] for x in data['results']])
        assert abs(values.mean()-t.ppf(.95,15)*values.std(ddof=1)/4-data['stats']['lower95'])<1e-14
    if a.old:sp.run([sys.executable,'-B',base/'orbit.py'],cwd=root,env=env,check=True)
    if a.lean:
        src=(base/'Orbit.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        src+=''.join('\n#print axioms OrbitBudget.'+n for n in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert len(names)==12 and 'sorryAx' not in p.stdout and all('OrbitBudget.'+n in p.stdout for n in names)
        print(len(names),'Lean scalar statements OK')
    if a.replay:
        with tempfile.TemporaryDirectory() as tmp:
            sp.run([sys.executable,'-B',base/'run.py',tmp,str(a.jobs)],cwd=root,env=env,check=True)
            for name in ('chains.csv','raw.sha256'):
                assert (Path(tmp)/name).read_bytes()==(base/name).read_bytes()
            print('12,288 frames matched output and source fingerprints')
if __name__=='__main__':verify()
