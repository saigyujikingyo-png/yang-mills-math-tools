"""Rational Q8 Wilson checks on one spatial vertex with three loops.
All holonomies and all gauge orbits are kept. No eigenvalue truncation.
"""
from fractions import Fraction as F
from itertools import product
from math import prod
import numpy as np


def mul(x,y):
    a,b=x%4,y%4
    sign=(a and b and (a==b or (a,b) in ((2,1),(3,2),(1,3))))
    return x^y^(4 if sign else 0)


def inv(x):
    return x if x%4==0 else x^4


def action(x):
    return 2 if x==0 else 0 if x==4 else 1


def conj(g,x):
    return mul(mul(g,x),inv(g))


def orbit(x):
    return tuple(sorted(set(tuple(conj(g,i) for i in x) for g in range(8))))


def half(x):
    return 2**sum(action(mul(mul(a,b),mul(inv(a),inv(b))))
                  for j,a in enumerate(x) for b in x[:j])


def step(x,y):
    return half(x)*half(y)*sum(4**sum(action(mul(inv(a),conj(g,b)))
                        for a,b in zip(x,y)) for g in range(8))


def cond(m):
    # Exact average Gram success for sample sizes 1 and 2. Factors
    # sqrt(M_ii) cancel when using the unnormalized two-column Gram.
    l=m.shape[0]
    d=list(map(int,m.diagonal()))
    h=sum(d)
    t=m@m
    r1=F(sum(t.diagonal()),h*h)
    r2=F()
    singular=0
    for i,j in product(range(l),repeat=2):
        det=d[i]*d[j]-m[i,j]**2
        assert det>=0
        if det==0:
            singular+=1
            val=F(t[i,i],d[i]*h)
        else:
            val=F(d[j]*t[i,i]+d[i]*t[j,j]-2*m[i,j]*t[i,j],det*h)
        assert 0<=val<=1
        r2+=d[i]*d[j]*val/(h*h)
    assert 0<r1<=r2<=1
    return h,r1,r2,singular


def two_sides(t,idx,elems,total):
    # Double-end reports fix the first one or two loops. For each
    # score (39b), use integer lower/upper intervals of width 10^-12.
    ii=[idx[x] for x in elems]
    raw=t[np.ix_(ii,ii)]**2
    assert sum(raw.ravel())==total
    result=[]
    scale=10**12
    for k in (1,2):
        a=8**k
        b=512//a
        arr=raw.reshape(a,b,a,b)
        ab=arr.sum(axis=(1,3))
        aY=arr.sum(axis=1)
        xB=arr.sum(axis=3)
        vote=tail=coverage=0
        for i,j,u,v in product(range(a),range(b),range(a),range(b)):
            w=arr[i,j,u,v]
            x=w*ab[i,u]
            y=xB[i,j,u]*aY[i,u,v]
            vote+=w*(scale*y//(x+y))
            tail+=w*int(x<=y)
            coverage+=w*(scale*min(x,y)//x)
        assert 0<vote<=coverage<=total*scale and tail*scale<=coverage
        assert vote*2+2*total>=coverage
        to_micro=lambda v:v*10**6//(scale*total)
        assert to_micro(vote)==to_micro(vote+total)
        assert to_micro(coverage)==to_micro(coverage+total)
        result.append([to_micro(vote),tail*10**6//total,to_micro(coverage)])
    return result


def run():
    elems=list(product(range(8),repeat=3))
    classes=sorted(set(orbit(x) for x in elems))
    idx={x:i for i,c in enumerate(classes) for x in c}
    sz=np.array([len(c) for c in classes],dtype=object)
    assert len(idx)==512 and len(classes)==176
    t=np.array([[step(x[0],y[0]) for y in classes] for x in classes],dtype=object)
    assert (t==t.T).all()
    for j in range(57):
        x,y=elems[7*j%512],elems[(13*j+111)%512]
        assert step(x,y)==t[idx[x],idx[y]]
    m=(t*sz)@t
    den=sum(sz*m.diagonal())
    p=F(sum(((m**2)*np.outer(sz,sz)).ravel()),den**2)
    total=0
    p1,p2=F(),F()
    sing=0
    verified={}
    for a in product(range(8),repeat=2):
        ix=[idx[(*a,j)] for j in range(8)]
        block=m[np.ix_(ix,ix)]
        h,r1,r2,nu=cond(block)
        sig=orbit(a)[0]
        prev=verified.setdefault(sig,(h,r1,r2))
        assert prev==(h,r1,r2)
        total+=h
        p1+=r1*h
        p2+=r2*h
        sing+=nu
    assert total==den and len(verified)==28
    p1/=den
    p2/=den
    assert 0<p<p1<p2<1
    # The physical heat purity uses all orbits, with one factor of the
    # size for each free orbit label under the trace.
    return dict(local_micro=two_sides(t,idx,elems,den),orbits=len(classes),report_orbits=len(verified),singular=sing,
                den=den,p_micro=int(p*10**6),r1_micro=int(p1*10**6),r2_micro=int(p2*10**6))


if __name__=='__main__':
    print(run())

