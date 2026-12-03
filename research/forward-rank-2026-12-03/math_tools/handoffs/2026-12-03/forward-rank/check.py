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
assert obj["time_tests"]==480 and obj["cross_tables"]==144
import measure,fixture,tables
assert tables.check()==288
m=measure.report((4,6,8,12))
equal(m,json.loads((base/'sample.json').read_bytes()))
for side in ("4","6","8","12"):
    for key in (("initial","direct","via") if side in ("4","6") else ("J",)):
        assert m[side]["arms"]["full_values"][key]["display"]>0
print('Character, moment, four samples passed',flush=True)
if "--full" in sys.argv:
    for side in (4,6,8,12):
        test=fixture.test(side)
        assert test['entries']==120
        print('Matrix fixture passed',side,test['max_abs_error'])
    for who in ('proof','explore','sources'):
        sp.run([sys.executable,'-B',base.parent/'corner-team'/('seed15-'+who+'.py')],cwd=root,check=True)
    sp.run([sys.executable,'-B',base.parent/'corner-team'/'seed5-sources.py','--check-265'],cwd=root,check=True)
    print('Three independent appendices replayed.')
if '--lean' in sys.argv:
    s=(base/'ForwardRank.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==21
    s+='\n'+''.join('#print axioms ForwardRank.'+x+'\n' for x in names)
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('ForwardRank.'+x in p.stdout for x in names)
    print('21 Lean rational declarations checked without sorryAx.')
