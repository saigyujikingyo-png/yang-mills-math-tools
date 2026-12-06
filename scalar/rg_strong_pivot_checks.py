"""Exact GF(2) strong-pivot contraction checks. No RG continuum certificate."""
from itertools import product,combinations
from fractions import Fraction as F
from math import prod
import random

def rank(rows):
    piv={}
    for x in rows:
        while x:
            b=x.bit_length()-1
            if b not in piv:piv[b]=x;break
            x^=piv[b]
    return len(piv)

def dot(a,b):return (a&b).bit_count()%2

def contract(rows,t,fill,S,I):
    # I represented by bit mask. Enumerate unique pivot coefficient lookup for small tests.
    p={}
    for c in range(1<<len(S)):
        v=0
        for j,s in enumerate(S):
            if c>>j&1:v^=rows[s]&I
        assert v not in p;p[v]=c
    assert len(p)==1<<I.bit_count()
    new={}
    for r in range(len(rows)):
        if r in S:continue
        c=p[rows[r]&I];d=rows[r];z=t[r];a=fill[r]
        for j,s in enumerate(S):
            if c>>j&1:d^=rows[s];z^=t[s];a^=fill[s]
        assert d&I==0
        new[r]=(c,d,z,a)
    return new

def detect(D,T,n):return rank([d|(t<<n) for d,t in zip(D,T)])>rank(D)

def random_checks():
    rng=random.Random(20261206);checks=0;direct=0
    n=5;R=7;S=[0,1];I=3
    for _ in range(128):
        # pivot block rows 01,10 (possibly other bits)
        rows=[(rng.randrange(8)<<2)|1,(rng.randrange(8)<<2)|2]+[rng.randrange(1<<n) for i in range(R-2)]
        t=[rng.randrange(2) for i in rows];fill=[1<<i for i in rows]
        new=contract(rows,t,fill,S,I)
        for B in range(1<<R):
            act=[i for i in range(R) if B>>i&1];r=[i for i in act if i not in S]
            a=detect([rows[i] for i in act],[t[i] for i in act],n)
            b=detect([new[i][1] for i in r],[new[i][2] for i in r],n)
            assert not a or b
            if all(i in act for i in S):assert a==b
            checks+=1
        # Positive binary factors (1+v_r(-1)^parity), rational v may be signed.
        v=[F(rng.randrange(-9,10),10) for i in rows]
        for xr in range(1<<n):
            if xr&I:continue
            for m in (0,1):
                full=sum(prod(1+v[i]*(-1)**(dot(rows[i],xr|y)^m*t[i]) for i in range(R)) for y in range(4))/4
                out=F(0);rs=sorted(new)
                for Y in range(1<<len(rs)):
                    c=d=z=0;w=F(1)
                    for j,r in enumerate(rs):
                        if Y>>j&1:
                            cr,dr,tr,fr=new[r];c^=cr;d^=dr;z^=tr;w*=v[r]
                    out+=w*(-1)**(dot(d,xr)^m*z)*prod(v[S[j]] for j in range(len(S)) if c>>j&1)
                assert full==out;direct+=1
    print('random exact active witness implications',checks,'conditional strong-pivot sums',direct)

def torus(N):
    sites=list(product(*(range(n) for n in N)));D=len(N)
    edges={(x,i):j for j,(x,i) in enumerate(product(sites,range(D)))}
    def plus(x,i):y=list(x);y[i]=(y[i]+1)%N[i];return tuple(y)
    faces=[];rows=[];t=[]
    for x in sites:
        for i,j in combinations(range(D),2):
            es=[(x,i),(plus(x,i),j),(x,j),(plus(x,j),i)]
            assert len(set(es))==4
            faces.append((x,i,j));rows.append(sum(1<<edges[e] for e in es));t.append(int((i,j)==(D-2,D-1) and x[i]==N[i]-1 and x[j]==N[j]-1))
    return edges,faces,rows,t

def actual_2d():
    edges,faces,rows,t=torus((2,2));n=len(edges)
    S=list(range(3));I=next(sum(1<<i for i in c) for c in combinations(range(n),3) if rank([rows[j]&sum(1<<i for i in c) for j in S])==3)
    new=contract(rows,t,[1<<i for i in range(4)],S,I)
    assert new[3][1]==0 and new[3][2]==1 and new[3][3]==15
    # Exact common-law imbalance = product tanh a. Strong amplitudes arbitrary, weak small.
    v=[F(999,1000),F(-99,100),F(98,100),F(1,10000)]
    Z=[sum(prod(1+v[i]*(-1)**(dot(rows[i],x)^m*t[i]) for i in range(4)) for x in range(1<<n))/F(1<<n) for m in (0,1)]
    b=(Z[0]-Z[1])/sum(Z);assert b==prod(v);assert abs(b)<=abs(v[-1])
    print('actual 2x2 binary torus: 3 strong pivots -> full-plane residual, b',b)

def actual_4d():
    edges,faces,rows,t=torus((2,2,2,2));n=len(edges);V=16
    assert rank(rows)==3*V-3
    # one pivot per selected erased edge, exactly one erased edge in every face
    def sel(x,mu):
        a,b,c,d=x
        return b==c==d if mu==0 else c!=a and d==a if mu==1 else b==a and d!=a if mu==2 else c==a and b!=a
    I=[idx for (x,mu),idx in edges.items() if sel(x,mu)];mask=sum(1<<i for i in I)
    by={i:[] for i in I}
    for j,r in enumerate(rows):
        z=r&mask;assert z.bit_count()==1;by[z.bit_length()-1].append(j)
    S=[by[i][0] for i in I];D=[];T=[]
    for j,r in enumerate(rows):
        if j in S:continue
        ix=(r&mask).bit_length()-1;s=by[ix][0];rr=r^rows[s];tt=t[j]^t[s];assert rr&mask==0;D.append(rr);T.append(tt)
    assert rank(D)==rank(rows)-len(S)
    assert detect(rows,t,n) and detect(D,T,n)
    print('actual 2^4 torus: rank delta1',rank(rows),'strong pivots',len(S),'remaining pair fillings',len(D),'rank',rank(D),'winding retained')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    random_checks();actual_2d();actual_4d()
