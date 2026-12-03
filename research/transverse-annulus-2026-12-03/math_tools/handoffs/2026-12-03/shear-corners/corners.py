"""Rational lower-rate certificates and signed raw stencil for the three reflections."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import argparse,json
qs=(Q(12,25),Q(7,20),Q(7,20))
def factor(q):return (1+q*q)/(1-q*q),2*q/(1-q*q)
def expand():
    terms=[]
    for shift in product((-1,0,1),repeat=3):
        c=Q(1)
        for a,q in zip(shift,qs):
            A,B=factor(q)
            c*=A if a==0 else -B/2
        terms.append((shift,c))
    return terms
def compact():
    d={}
    for pos,c in expand():
        i,j,k=map(abs,pos)
        d[i,j+k]=d.get((i,j+k),0)+c
    return d
def mult(x,y):
    A,B=factor(qs[0])
    a,b=factor(qs[1])
    return (A-B*y)*(a-b*y)*(a-b*y+2*x*b*y)
def wrap(periods):
    w=Q(1)
    for q,m in zip(qs,periods,strict=True):
        if m<2:raise ValueError('each period must allow two widths')
        w*=(1+q**m)/(1-q**m)
    return w
def run():
    x=Q(1,4)
    lo=sum((-x)**n/factorial(n) for n in range(8))
    assert lo>Q(3894,5000)
    a=mult(x,Q(3894,5000))
    assert a<Q(2,5)
    d=compact()
    assert sum(d.values())==mult(0,1)
    for i in range(65):
        for j in range(17):
            u=Q(i,64)
            y=Q(j,16)
            assert sum(c*y**(l+k)*(1-k*u) for (l,k),c in d.items())==mult(u,y)
    for i in range(1,51):
        u=Q(i,50)
        q=1-u
        A,B=factor(q)
        assert A-B*(1-u*u/2)==u
        assert u+u*u*B<=2*u
    period=next(i for i in range(2,100) if a*wrap((i,)*3)<Q(2,5))
    return dict(q=list(map(str,qs)),exp_lower=str(lo),upper=str(a),margin=str(Q(2,5)-a),
                equal_periods_for_wrap_budget=period,raw=[[*p,str(c)] for p,c in expand()],
                grouped=[[i,j,str(c)] for (i,j),c in sorted(d.items())],
                l1=str(sum(abs(c) for _,c in expand())),rational_checks=65*17)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--periods',nargs=3,type=int)
    a=p.parse_args()
    r=run()
    if a.periods:r['finite_slack_multiplier']=str(1/wrap(a.periods))
    print(json.dumps(r,indent=2))
