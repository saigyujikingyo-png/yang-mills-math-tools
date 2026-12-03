"""Recompute the exact reports and the explicitly labelled numerical controls."""
from pathlib import Path
from fractions import Fraction as Q
import json,os,subprocess as sp,sys,re
from row import rows,evaluate
from audit import coeff
base=Path(__file__).resolve().parent
root=base.parents[3]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for item in ['audit','free','shell','plane','frames']+(['controls'] if '--slow' in sys.argv else []):
        data=sp.check_output([sys.executable,'-B',base/(item+'.py')],cwd=root,env=dict(os.environ,OPENBLAS_NUM_THREADS='1'))
        assert json.loads(data)==json.loads((base/(item+'.json')).read_bytes()),item
        print(item,'OK',flush=True)
    for n in (1,2,3,7,14,32,64):
        r=rows(n)
        assert Q(r['error_per_K'])==Q(2,sum(coeff(n)))
        test=[[n,2*k,'1','1'] for k in range(-n,n+1)]
        if n>1:test+=[[1,0,'1','1']]
        val=evaluate(r,test)
        assert Q(val['absolute'][0])==Q(1,5**n)-Q((-1)**n,sum(coeff(n)))
        assert Q(val['ratio'][1])==Q((-1)**n,sum(coeff(n)))-Q(1,4**n)
        assert (Q(r['A_l1'])-1)**2<=2*n*n
    print('two signed rows, seven degrees OK',flush=True)
    if '--lean' in sys.argv:
        src=(base/'Odd.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        assert len(names)==14
        src+=''.join('\n#print axioms OddCurl.'+x for x in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert 'sorryAx' not in p.stdout and all('OddCurl.'+x in p.stdout for x in names)
        print('14 Lean scalar checks OK')
