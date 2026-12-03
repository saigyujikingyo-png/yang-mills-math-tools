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
assert obj["paths"]==97650 and obj["cycles"]==18016 and obj["polar"]==96
print('Finite path, cyclic event, Gaussian and polar tests passed.',flush=True)
if "--full" in sys.argv:
    for who in ('proof','explore','sources'):
        flags=[]
        if who=='proof' and not (root/'scalar/mixed_paired_cover_probe_data/chain0_draw16.f32').is_file():
            flags=['--model-only']
        sp.run([sys.executable,'-B',base.parent/'corner-team'/('seed11-'+who+'.py'),*flags],cwd=root,check=True)
    sp.run([sys.executable,'-B',base.parent/'corner-team'/'seed5-sources.py','--check-265'],cwd=root,check=True)
    print('Three independent appendices replayed.')
if '--lean' in sys.argv:
    s=(base/'StripGram.lean').read_text()
    names=re.findall(r'^theorem (\w+)',s,re.M)
    assert len(names)==25
    s+='\n'+''.join('#print axioms StripGram.'+x+'\n' for x in names)
    p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=s,text=True,cwd=root/'math_tools/lean',capture_output=True)
    if p.returncode:raise RuntimeError(p.stdout+p.stderr)
    assert 'sorryAx' not in p.stdout and all('StripGram.'+x in p.stdout for x in names)
    print('25 Lean rational declarations including finite paths checked without sorryAx.')
