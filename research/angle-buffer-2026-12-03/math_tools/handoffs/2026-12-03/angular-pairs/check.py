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
assert obj["bare"]==1680 and obj["geometry"]==648 and obj["angle_nodes"]==6240
import measure,fixture
m=measure.reduce(measure.report())
equal(m,json.loads((base/'sample.json').read_bytes()))
for side in ("8","12"):
    assert m[side]["arms"]["test"]["passed"]
    assert not m[side]["arms"]["direct_diagnostic"]["passed"] and not m[side]["raw"]["test"]["passed"]
print('Geometry, thermal, sparse-angle and same-source tests passed.',flush=True)
if "--full" in sys.argv:
    for side in (8,12):
        test=fixture.test(side)
        assert test['entries']==120
        print('Matrix fixture passed',side,test['max_abs_error'])
    for who in ('proof','explore','sources'):
        sp.run([sys.executable,'-B',base.parent/'corner-team'/('seed14-'+who+'.py')],cwd=root,check=True)
    sp.run([sys.executable,'-B',base.parent/'corner-team'/'seed5-sources.py','--check-265'],cwd=root,check=True)
    print('Three independent appendices replayed.')
if '--lean' in sys.argv:
    s=(base/'AngularPairs.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==16
    s+='\n'+''.join('#print axioms AngularPairs.'+x+'\n' for x in names)
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('AngularPairs.'+x in p.stdout for x in names)
    print('16 Lean rational declarations checked without sorryAx.')
