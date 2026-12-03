"""Exact scalar controls, compact reanalysis and optional raw replay."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
import json,os,re,subprocess as sp,sys
from pathlib import Path
import numpy as np
import net,seam
base=Path(__file__).resolve().parent
root=base.parents[3]
def poly(k):
    a=Q(1,2)
    w=[]
    for j in range(1,k):
        w.append(a)
        a*=Q(2*j-1,2*j+2)
    return w+[1-sum(w)]
def fork(x,j):
    return sum(a*x**(2*k+2) for k,a in enumerate(poly(j)))
def replay():
    # All sibling sign products by the number of minus labels.
    for b in range(2,13):
        for n in range(b+1):
            x=1-2*Q(n,b)
            for j in range(1,b//2+1):
                def observed(r):
                    def kernel(l):
                        return sum((-1)**i*comb(r,i)*comb(b-r,l-i) for i in range(l+1))/Q(comb(b,l))
                    return sum(w*kernel(2*(l+1)) for l,w in enumerate(poly(j)))
                mean=sum(comb(b,r)*((1-x)/2)**r*((1+x)/2)**(b-r)*observed(r) for r in range(b+1))
                assert mean==fork(x,j) and 0<=mean<=1 and (1-mean)**2<=1-x*x
    # A nonreversible chain and an exactly stationary hidden state.
    pi=[Q(1,4),Q(1,2),Q(1,4)]
    hidden=[Q(1),Q(1),Q(-1)]
    for i in range(20):
        assert sum(a*x for a,x in zip(pi,hidden))==Q(1,2)
        nxt=[(hidden[0]+hidden[1])/2,(3*hidden[1]+hidden[2])/4,(hidden[2]+hidden[0])/2]
        for j in range(1,10):
            means=[sum(w*fork(x,j) for w,x in zip(pi,v)) for v in (hidden,nxt)]
            assert means[0]>=means[1]>=fork(Q(1,2),j)>=fork(Q(1,2),j+1)
        hidden=nxt
    for a,c in [(Q('.329'),Q('.03158')),(Q('.17'),Q('.032217'))]:
        b=c/(1-a)
        l=2-7*b/6-2*(1-a)*(1-c)
        assert 0<l<Q('.7') and (1-l)/2>2*c*(1-c) and 2-l-Q(7,6)>0
        assert 2*b-7*b*b/6-l*b==2*c*(1-c)
        assert 2*a*(1-2*c)+2*c-(2*a*a-2*a+Q(7,6))*b==l
        print('coefficient',l,'threshold',2*c*(1-c))
    bounds=seam.run()
    assert bounds['574797/250000'][12]==dict(raw_one=104,raw_two=208,marginal_one=7,marginal_two=14)
    assert bounds['2510363/1000000'][24]==dict(raw_one=969,raw_two=1938,marginal_one=71,marginal_two=143)
    print('Seam ratios at 4096 rational intervals and finite-branch controls OK')
def compare(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k in a:compare(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):compare(x,y)
    else:np.testing.assert_allclose(a,b,rtol=1e-10,atol=3e-13)
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    if '--original' in sys.argv:sp.run([sys.executable,'-B',base/'extract.py'],check=True)
    compare(net.calc(),json.loads((base/'report.json').read_text()))
    print('24 paired roots, 48 shift orbits and 210 covariance pairings OK')
    replay()
    if '--lean' in sys.argv:
        src=(base/'Net.lean').read_text()
        names=re.findall(r'^theorem (\w+)',src,re.M)
        src+=''.join('\n#print axioms NetOrbit.'+n for n in names)+'\n'
        p=sp.run(['lean','-DwarningAsError=true','--stdin'],input=src,text=True,cwd=root/'math_tools/lean',capture_output=True)
        if p.returncode:raise RuntimeError(p.stdout+p.stderr)
        assert len(names)==12 and 'sorryAx' not in p.stdout and all('NetOrbit.'+n in p.stdout for n in names)
        print(len(names),'Lean scalar statements OK')
