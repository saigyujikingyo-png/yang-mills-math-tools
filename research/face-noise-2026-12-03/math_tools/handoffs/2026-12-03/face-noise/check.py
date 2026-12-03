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
assert obj["four_cycle"]=="1/131072" and len(obj["middle"])==len(obj["radial"])==10 and obj["linked_cycles"][0]==[4,480,96]
print('Passed radial, middle, gauge and cycle tests.',flush=True)
if "--full" in sys.argv:
    for who in ('proof','explore','sources'):
        sp.run([sys.executable,'-B',base.parent/'corner-team'/('seed10-'+who+'.py')],cwd=root,check=True)
    sp.run([sys.executable,'-B',base.parent/'corner-team'/'seed5-sources.py','--check-265'],cwd=root,check=True)
    print('Three independent appendices replayed.')
if '--lean' in sys.argv:
    s=(base/'FaceNoise.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==18
    s+='\n'+''.join('#print axioms FaceNoise.'+x+'\n' for x in names)
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('FaceNoise.'+x in p.stdout for x in names)
    print('18 Lean scalar declarations checked without sorryAx.')
