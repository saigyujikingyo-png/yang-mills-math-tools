"""Cold replay. The scalar Lean checks do not formalize any continuum limit."""
from pathlib import Path
from fractions import Fraction as Q
import subprocess as sp,os,sys,re,json
from row import test
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for name in ('calibrate','planes','fields'):
        results=sp.check_output([sys.executable,'-B',base/(name+'.py')],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        assert json.loads(results)==json.loads((base/(name+'.json')).read_bytes()),name
        print(name,'OK',flush=True)
    for M in range(2,80):
        for s in (1,-1):
            a,b=sorted([s*Q(2,3),s*Q(3,4)])
            z=test(a,b,Q(1),M)
            assert z['certified'] and Q(z['score_lower'])==Q(2,45)
            assert not test(a,b,Q(2),M)['certified']
            assert not test(-abs(a),abs(a),Q(1),M)['certified']
            q=Q(2,3)
            assert 2*q*Q(z['finite_loss_if_certified'])+(1-q)**2==(1-q*q)*(1-q**M)/(1+q**M)*Q(2,5)
    print('signed and crossing intervals, 78 periods OK',flush=True)
    if '--lean' in sys.argv:
        src=(base/'Aperture.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==10
        src+=''.join('\n#print axioms Aperture.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('Aperture.'+x in p.stdout for x in names)
        print('10 Lean scalar checks OK')
