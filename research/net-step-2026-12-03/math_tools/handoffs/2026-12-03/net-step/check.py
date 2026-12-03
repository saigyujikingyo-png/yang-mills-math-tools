"""Pinned, read-only coarse step check."""
import hashlib,json,re,subprocess as sp,sys
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]
if not __debug__:raise ValueError('assertions are required')
d=json.loads((here/'inputs.json').read_text())
assert len(d)==5
for f,h in d.items():
    assert hashlib.sha256((root/f).read_bytes()).hexdigest()==h
names=['step','alternate']
for q,n in [(here,'step'),(here.parent/'net-time','alternate')]:
    assert sp.check_output([sys.executable,'-B',n+'.py'],cwd=q)==(q/(n+'.json')).read_bytes()
data=dict(A=[[1]],E=[[1]],K=[[1]],J=[[4]],b=4,X=[[1]],eta=1,alpha=1)
out=sp.check_output([sys.executable,'-B','step.py','row'],cwd=here,input=json.dumps(data).encode())
assert json.loads(out)['floor']=='1/2'
lean=0
if '--lean' in sys.argv:
    source=(here/'NetStep.lean').read_text()
    thms=re.findall(r'^theorem (\w+)',source,re.M)
    assert len(thms)==len(set(thms))==10
    source+='\n'+''.join('#print axioms NetStep.'+n+'\n' for n in thms)
    r=sp.run(['lean','-DwarningAsError=true','--stdin'],input=source,capture_output=True,
             text=True,cwd=here)
    if r.returncode:raise ValueError(r.stdout+r.stderr)
    assert 'sorryAx' not in r.stdout and all('NetStep.'+n in r.stdout for n in thms)
    lean=len(thms)
print(json.dumps(dict(lean=lean,inputs=len(d),checked=names,rows=1,new_chains=0,physical_wilson=False)))
