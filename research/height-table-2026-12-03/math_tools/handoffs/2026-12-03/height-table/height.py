"""Exact actual-height and physical Gram pencils. Supports rational null directions."""
from fractions import Fraction as Q
from math import factorial as fac, prod
from itertools import combinations, product
import json
import sys
from rational import add, matrix, mul, psd, require, sc, solve, tr


def pencil(a,b,bits=44):
    if not any(any(row) for row in a):
        raise ValueError('zero denominator table')
    if not psd(b):
        raise ValueError('negative propagated Gram')
    require(a,b)
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        m=(lo+hi)/2
        if psd(add(sc(m,a),b,-1)):
            hi=m
        else:
            lo=m
    return 1-hi,1-lo


def C(r,alpha,t):
    return [[Q(fac(alpha-1))/(x+y+t)**alpha for y in r] for x in r]


def height(r,h,alpha,bits=44):
    if alpha<2 or not isinstance(alpha,int) or min(r)<=0 or h<=0:
        raise ValueError('positive heights, step and integral alpha >=2 required')
    r=sorted(set(map(Q,r)))
    k=len(r)
    a,b=C(r,alpha,0),C(r,alpha,h)
    d=add(a,b,-1)
    integ=add(C(r,alpha-1,0),C(r,alpha-1,h),-1)
    lhs=[[v*(x+y) for v,y in zip(row,r)] for row,x in zip(d,r)]
    assert lhs==add(sc(alpha-1,integ),sc(h,b))
    require(integ,sc(h,b))
    def tracecomp(z):
        m=solve(d,z)
        return sum(m[i][i] for i in range(k))
    t=tracecomp(b)
    assert (alpha-1)*tracecomp(integ)+h*t==2*sum(r)
    lower=alpha*h/(2*sum(r)+alpha*h)
    exact=1/(1+t)
    lo,hi=pencil(a,b,bits)
    assert hi>=exact>=lower and (1-hi)**k<=(2*sum(r)/(2*sum(r)+k*h))**alpha
    return dict(count=k,total=str(sum(r)),sum_bound=str(lower),
                trace_bound=str(exact),min_loss=list(map(str,(max(lo,exact),hi))))


def run(row):
    if 'A' in row:
        return dict(min_loss=list(map(str,pencil(matrix(row['A']),matrix(row['B'])))))
    return height(list(map(Q,row['r'])),Q(row['h']),row.get('alpha',2))


def test():
    cases=0
    for k in range(1,5):
        for r in combinations([Q(1,9),Q(1,3),Q(2,3),Q(9,10),Q(999,1000),Q(1)],k):
            for alpha,h in product((2,4,8),(Q(1),Q(2,9))):
                height(r,h,alpha,10)
                cases+=1
    examples={name:height(r,Q(1),2) for name,r in [
        ('1/3 2/3 1',[Q(1,3),Q(2,3),1]),
        ('0.98 0.99 1',[Q(98,100),Q(99,100),1]),
        ('0.99998 0.99999 1',[Q(99998,100000),Q(99999,100000),1]),
        ('dyadic_8',[Q(1,2**j) for j in range(8)])]}
    assert Q(examples['dyadic_8']['sum_bound'])>Q(1,3)
    # Repeated heights and the two derivative charges from independently mixed labels.
    r=[Q(1,3),Q(2,3),Q(1)]
    mix=matrix([[1,0,2,0],[0,1,0,0],[0,0,0,1]])
    def gram(t):
        return mul(tr(mix),mul(C(r,2,t),mix))
    assert pencil(gram(0),gram(1))==pencil(C(r,2,0),C(r,2,1))
    assert height(r+[r[0]],Q(1),2)==examples['1/3 2/3 1']
    # Independent check of the disk bound on the standard target e^{-uE}.
    disk=0
    for k in range(1,7):
        for alpha,u in product((2,4,8),(Q(5,4),Q(2),Q(4))):
            r=[Q(i,k) for i in range(1,k+1)]
            m=C(r+[u],alpha,0)
            v=[a[-1:] for a in m[:-1]]
            z=mul(tr(v),solve([a[:-1] for a in m[:-1]],v))[0][0]
            rel=1-z/m[-1][-1]
            assert 0<=rel<=4**alpha*prod((1-i/u)**2 for i in r)
            disk+=1
    return dict(height_checks=cases,disk_checks=disk,examples=examples)


if __name__=='__main__':
    print(json.dumps(run(json.load(sys.stdin)) if sys.argv[1:]==['row'] else test(),
                     indent=2,sort_keys=True))
