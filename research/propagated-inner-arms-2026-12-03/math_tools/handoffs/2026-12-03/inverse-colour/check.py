"""Read-only checks, plus optional raw frames and Lean 4.32.0."""
import subprocess as sp,sys,re,os
from pathlib import Path
base=Path(__file__).resolve().parent
root=base.parents[3]
def run(*args):
    return sp.check_output([sys.executable,'-B',*args],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    assert run('-m','scalar.shear_inverse_colour')==(base/'report.json').read_bytes()
    assert run(str(base/'jets.py'))==(base/'jets.json').read_bytes()
    assert run(str(base/'faces.py'))==(base/'faces.json').read_bytes()
    assert run(str(base/'gate.py'))==(base/'gate.json').read_bytes()
    print('inverse comparison, radial derivatives, electric and gapless controls OK')
    if '--archive' in sys.argv:
        assert run('-m','scalar.shear_inverse_frames')==(base/'frames.json').read_bytes()
        print('8 chains, 16 fields, 96 centres, gauge tests OK')
    if '--lean' in sys.argv:
        src=(base/'Inverse.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==15
        src+=''.join('\n#print axioms InverseColour.'+x for x in names)+'\n'
        audit=sp.check_output(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean')
        assert 'sorryAx' not in audit and all('InverseColour.'+x in audit for x in names)
        print('15 Lean scalar identities OK')
