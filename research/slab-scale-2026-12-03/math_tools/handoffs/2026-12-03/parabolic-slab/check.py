"""Run from inside the project or the unpacked archive."""
import subprocess as sp,os,sys,json,re
from pathlib import Path
from fractions import Fraction as Q
from row import row,bound
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for item in ['proof','shell','fields']:
        result=sp.check_output([sys.executable,'-B',base/(item+'.py')],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        data=json.loads(result)
        assert data==json.loads((base/(item+'.json')).read_bytes()),item
        print(item,'OK',flush=True)
    c=data['chains']
    t=round(4096*sum(v[3] for v in c[:4])/sum(v[4] for v in c[:4]))/4096
    assert t==89/4096
    vals=[2*t*v[3]-t*t*v[4] for v in c[4:]]
    u=sum(vals)/4
    assert abs(u-.00019061294)<1e-11 and abs((sum((v-u)**2 for v in vals)/12)**.5-.00005058)<1e-9
    for j in range(2,34,2):
        for eta in (Q(1,10),Q(1,4),Q(1,2)):
            n=j*j
            q=1-Q(1,j)
            r=row(n,eta,q,2*j)
            for h,c,s in [(Q(1),Q(3,4),Q(1,3)),(Q(1,3),Q(-1,5),Q(-1,3))]:
                val=[Q(bound(v,[(x,x) for x in args])[0]) for v,args in zip(r.values(),[(h,c),(h,c,s),(s,h)])]
                assert val[1]+val[2]==2*q*val[0]/n
    print('split diagnostic and 96 rational row checks OK',flush=True)
    if '--lean' in sys.argv:
        src=(base/'Slab.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==11
        src+=''.join('\n#print axioms SpatialSlab.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('SpatialSlab.'+x in p.stdout for x in names)
        print('11 Lean scalar checks OK')
