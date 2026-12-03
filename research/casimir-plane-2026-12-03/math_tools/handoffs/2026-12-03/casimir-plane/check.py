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
assert obj["nodes"]==1659 and obj["wick"]==242 and obj["score"]==755
import measure,fixture,innovation_checked as inn,runpy
runpy.run_path(base.parent/'forward-rank'/'control.py')['seams']()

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
for manifest in ('frozen.sha256','hold.sha256'):
    for line in (base/manifest).read_text().splitlines():
        h,k=line.split()
        assert hashlib.sha256((base/k).read_bytes()).hexdigest()==h
assert (base/'innovation_checked.py').read_text()==(base/'innovation.py').read_text().replace('np.array_equal(a[:,:,3,0],a[:,:,4,0])','np.max(abs(a[:,:,3,0]-a[:,:,4,0])) <= 2e-15')
z={str(k):inn.data(k) for k in (4,6)}
equal(z,json.loads((base/'innovation.json').read_bytes()))
for L in z.values():
    for row in L['report']:
        a,x,y,p0=row['low']
        u,v,g,t=row['high']
        den=a*p0-max(abs(x),abs(u))*max(abs(y),abs(v))
        assert p0>0 and den>0 and g>0 and t>0
        assert 10**9*den**2//(p0*p0*g*t)==row['floor_1e9']>=13648447
print('Two separate samples, seven modes each, first-stage and innovation endpoints verified',flush=True)
if "--full" in sys.argv:
    for side in (4,6):
        test=fixture.test(side)
        assert test['entries']==400
        print('Matrix fixture passed',side,test['max_abs_error'])
    for who in ('proof','explore','sources'):
        sp.run([sys.executable,'-B',base.parent/'corner-team'/('seed17-'+who+'.py')],cwd=root,check=True)
    sp.run([sys.executable,'-B',base.parent/'corner-team'/'seed5-sources.py','--check-265'],cwd=root,check=True)
    print('Three independent appendices replayed.')
if '--lean' in sys.argv:
    s=(base/'CasimirPlane.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==21
    s+='\n'+''.join('#print axioms CasimirPlane.'+x+'\n' for x in names)
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('CasimirPlane.'+x in p.stdout for x in names)
    print('21 Lean rational declarations checked without sorryAx.')
