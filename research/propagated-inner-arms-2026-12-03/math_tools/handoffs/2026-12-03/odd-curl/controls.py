"""1+1 derivative scalar. Positive time pairing, negative spatial-axis pairing.
Diagnostic numbers only. mpmath is needed to see the cancellation at late times.
"""
from audit import row,coeff,calc
from functools import lru_cache
import json
import mpmath as mp
mp.mp.dps=110
def scalar(t,x,m):
    r=mp.sqrt(t*t+x*x)
    if m==0:return (t*t-x*x)/r**4
    v=m*mp.besselk(1,m*r)
    return v/r-(m*m*mp.besselk(0,m*r)+2*v/r)*x*x/r**2
def projected(t,m):
    # Sum over k3=(2j+1)*pi/2. At t>=4 the omitted j>=32 tail is below 1e-160.
    return mp.pi*sum(p**2/mp.sqrt(p*p+m*m)*mp.exp(-t*mp.sqrt(p*p+m*m))
                     for p in (mp.pi*(2*j+1)/2 for j in range(32)))
def decimal(x):return mp.nstr(x,12)
def run():
    cases=[]
    for n in (4,8,16,32,64,128):
        w=row(n);w=[mp.mpf(x.numerator)/x.denominator for x in w]
        head=[]
        for m in (0,1):
            H=scalar(n,0,m);K=-scalar(0,2,m)
            A=calc(w,[scalar(n,2*i,m) for i in range(n+1)])
            G=projected(n,m)
            bound=2*K/sum(coeff(n))
            assert abs(G-A)<bound
            head.append((H,A,G,bound,scalar(1,0,m)))
        for name,epsilon in [('massless',1),('massive',0),('mixed',mp.mpf('1e-10'))]:
            H,A,G,bound,H1=[epsilon*y+(1-epsilon)*z for y,z in zip(*head)]
            cases.append(dict(n=n,name=name,scaledA=decimal(5**n*A/H1),scaledRatio=decimal(4**n*A/H),
                              absolute_test=bool(5**n*A<=H1),ratio_test=bool(4**n*A>=H),
                              truncation=decimal(abs(G-A)),cap=decimal(bound),exactG=decimal(G)))
    mixed=[s for s in cases if s['name']=='mixed']
    assert any(t['absolute_test'] for t in mixed)
    assert any(t['ratio_test'] for t in mixed)
    assert not mixed[-1]['ratio_test']
    return dict(absolute_gap_h=decimal(mp.sqrt(mp.log(5)**2-(mp.pi/2)**2)/2),
                ratio_gap_h=decimal(((mp.pi/2)**2-mp.log(4)**2)/(4*mp.log(4))),cases=cases)
if __name__=='__main__':print(json.dumps(run(),indent=2))
