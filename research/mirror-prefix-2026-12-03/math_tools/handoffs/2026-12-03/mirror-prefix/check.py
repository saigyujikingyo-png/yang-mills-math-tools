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
assert obj["scalar_cases"]==1782 and len(obj["laguerre"])==9
import measure,fixture
equal(measure.reduced(measure.data()),json.loads((base/'sample.json').read_bytes()))
print('Mirror, heat, Laguerre, coefficient and sample tests passed.',flush=True)
if "--full" in sys.argv:
    test=fixture.test()
    assert test['entries']==240
    print('Matrix fixture passed',test['max_abs_error'])
    for who in ('proof','explore','sources'):
        sp.run([sys.executable,'-B',base.parent/'corner-team'/('seed13-'+who+'.py')],cwd=root,check=True)
    sp.run([sys.executable,'-B',base.parent/'corner-team'/'seed5-sources.py','--check-265'],cwd=root,check=True)
    print('Three independent appendices replayed.')
if '--lean' in sys.argv:
    s=(base/'MirrorPrefix.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==17
    s+='\n'+''.join('#print axioms MirrorPrefix.'+x+'\n' for x in names)
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('MirrorPrefix.'+x in p.stdout for x in names)
    print('17 Lean rational declarations checked without sorryAx.')
