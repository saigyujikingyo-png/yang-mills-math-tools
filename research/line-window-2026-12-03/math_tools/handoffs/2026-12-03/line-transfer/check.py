"""Rebuild the numerical report and optionally run the independent appendices."""
from pathlib import Path
import hashlib,json,math,re,sys,subprocess as sp
from control import HERE as base,ROOT as root,data

def equal(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for key in a:equal(a[key],b[key])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):equal(x,y)
    elif isinstance(a,float):
        assert math.isclose(a,b,rel_tol=2e-14,abs_tol=0)
    else:assert a==b,(a,b)

if not __debug__:raise ValueError('Do not disable assertions')
for row in (base/'inputs.sha256').read_text().splitlines():
    h,name=row.split()
    assert hashlib.sha256((root/name).read_bytes()).hexdigest()==h,name
obj=data()
equal(obj,json.loads((base/'report.json').read_text()))
assert obj["rational_controls"]==1764 and obj["end_filters"]==864
import measure,fixture,contact,runpy
runpy.run_path(base.parent/'forward-rank'/'control.py')['seams']()
equal(contact.data(),json.loads((base/'contact.json').read_bytes()))
m={str(k):measure.data(k) for k in (4,6)}
equal(m,json.loads((base/'sample.json').read_bytes()))
for side in ("4","6"):
    z=m[side]
    assert all(q["passed"] for q in z["arms"]["endpoints"])
    assert not any(q["passed"] for q in z["raw_diagnostic"]["endpoints"])
    for q in z["arms"]["endpoints"]:
        a,b,c=q['lower']
        t=3*q['floor_Aover3_minus_H']
        assert t>0 and min(a,c)>t and (a-t)*(c-t)>=max(abs(b),abs(q['upper_cross']))**2
print('Two boxes, all seven frequencies, inverse moments, six characters and controls passed',flush=True)
if "--full" in sys.argv:
    for side in (4,6):
        test=fixture.test(side)
        assert test['entries']==160
        print('Matrix fixture passed',side,test['max_abs_error'])
    for who in ('proof','explore','sources'):
        sp.run([sys.executable,'-B',base.parent/'corner-team'/('seed16-'+who+'.py')],cwd=root,check=True)
    sp.run([sys.executable,'-B',base.parent/'corner-team'/'seed5-sources.py','--check-265'],cwd=root,check=True)
    print('Three independent appendices replayed.')
if '--lean' in sys.argv:
    s=(base/'LineTransfer.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==21
    s+='\n'+''.join('#print axioms LineTransfer.'+x+'\n' for x in names)
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('LineTransfer.'+x in p.stdout for x in names)
    print('21 Lean rational declarations checked without sorryAx.')
