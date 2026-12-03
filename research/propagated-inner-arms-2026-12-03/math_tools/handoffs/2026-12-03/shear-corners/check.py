import json,os,subprocess as sp,sys,re
from pathlib import Path
from fractions import Fraction as Q
from corners import factor,qs
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for item in ('corners','frames3'):
        data=sp.check_output([sys.executable,'-B',base/(item+'.py')],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        assert json.loads(data)==json.loads((base/(item+'.json')).read_bytes()),item
        print(item,'OK',flush=True)
    a,b=factor(qs[0])
    c,d=factor(qs[1])
    assert (a-b*Q(2,3))*(c-d*Q(2,3))*c>Q(2,5)
    assert (a-b)*(c-d)**2<Q(2,5)
    if '--lean' in sys.argv:
        src=(base/'Corners.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==9
        src+=''.join('\n#print axioms ShearCorners.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('ShearCorners.'+x in p.stdout for x in names)
        print('9 Lean scalar checks OK')
