"""Read only. Invoke in the project or cold bundle. Optional Lean scalar audit."""
import os,subprocess as sp,sys,re
from pathlib import Path
base=Path(__file__).resolve().parent
root=base.parents[3]
def run(*args):
    return sp.check_output([sys.executable,'-B',*args],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    assert run(base/'audit.py')==(base/'audit.json').read_bytes()
    print('Bessel, oriented box, rational trace and slow-window tests OK')
    out=run('-m','scalar.equilibrium_energy').decode()
    assert '136, 215' in out and '1376, 1919' in out and '4: 3456' in out
    print('Free and pinned boxes and mixed faces OK')
    if '--lean' in sys.argv:
        src=(base/'Collective.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==10
        src+=''.join('\n#print axioms Collective.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Collective.'+x in p.stdout for x in names)
        print('10 Lean scalar checks OK')
