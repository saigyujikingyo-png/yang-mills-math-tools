"""Read only. Invoke in the project or cold bundle. Optional Lean scalar audit."""
import os,subprocess as sp,sys,re,json
from pathlib import Path
from math import isclose
base=Path(__file__).resolve().parent
root=base.parents[3]
def run(*args):
    return sp.check_output([sys.executable,'-B',*args],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
def near(x,y):
    if isinstance(x,dict):return set(x)==set(y) and all(near(x[k],y[k]) for k in x)
    if isinstance(x,list):return len(x)==len(y) and all(near(a,b) for a,b in zip(x,y))
    if isinstance(x,float):return isclose(x,y,rel_tol=2e-10,abs_tol=2e-11)
    return x==y
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    assert run(base/'flux.py')==(base/'flux.json').read_bytes()
    print('Exact rank, walk, determinant and amplitude intervals OK')
    assert near(json.loads(run(base/'audit.py')),json.loads((base/'audit.json').read_bytes()))
    print('Periodic Fourier, Bessel and even/odd trace checks OK')
    out=run('-m','scalar.equilibrium_energy').decode()
    assert '136, 215' in out and '1376, 1919' in out and '4: 3456' in out
    print('Free and pinned boxes and mixed faces OK')
    if '--lean' in sys.argv:
        src=(base/'Stability.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==12
        src+=''.join('\n#print axioms CutStability.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('CutStability.'+x in p.stdout for x in names)
        print('12 Lean scalar checks OK')
