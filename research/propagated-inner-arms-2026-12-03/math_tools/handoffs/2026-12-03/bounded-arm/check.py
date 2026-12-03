"""Check persisted certificates and model outputs. Optionally audit Lean arithmetic."""
from pathlib import Path
import subprocess,sys,re,os,json,math
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def same(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:same(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):same(x,y)
    elif isinstance(a,float):assert math.isclose(a,b,rel_tol=1e-11,abs_tol=1e-15)
    else:assert a==b

if __name__=='__main__':
    assert __debug__
    for module,file in [('shear_bounded_arm','report.json'),('shear_pin_ratio','pins.json')]:
        result=subprocess.check_output([sys.executable,'-B','-m','scalar.'+module],cwd=ROOT,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        same(json.loads(result),json.loads((HERE/file).read_text()))
        print(module,'OK')
    if '--lean' in sys.argv:
        src=(HERE/'Bounded.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==10
        src+=''.join('\n#print axioms BoundedArm.'+s for s in names)+'\n'
        wd=ROOT/'math_tools/lean'
        out=subprocess.check_output(['lean','--stdin'],input=src,text=True,cwd=wd if wd.is_dir() else ROOT)
        assert 'sorryAx' not in out and all('BoundedArm.'+name in out for name in names)
        print('10 Lean arithmetic checks OK')
