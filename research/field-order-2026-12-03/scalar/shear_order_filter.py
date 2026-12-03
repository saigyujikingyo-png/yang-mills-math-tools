"""Positive product-space contrasts and exact conditional-order moment bounds."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
import json


def stencil(masks,draw,wave,second=None):
    """Each call draw(edge) must draw the conditional law independently at fixed wall.
    Masks are integers, one per edge. A bit means that the edge belongs to that group.
    A noisy wave needs an independent second conditional realization at the same corners.
    """
    m=0
    for tag in masks:
        m|=tag
    if m==0 or (m&(m+1)):
        return 0
    copies={}
    z=y=0
    for b in range(m+1):
        point=[]
        for edge,tag in enumerate(masks):
            key=(edge,tag&b)
            if key not in copies:
                copies[key]=draw(edge)
            point.append(copies[key])
        sign=(-1)**b.bit_count()
        z+=sign*wave(tuple(point))
        if second is not None:
            y+=sign*second(tuple(point))
    if second is None:
        y=z
    return (z.conjugate()*y).real*Q(1,m+1)


def fixed_stencil(groups,draw,wave,second=None):
    """Like stencil, with an explicit number of groups, including empty masks."""
    groups=tuple(tuple(row) for row in groups)
    assert len(groups)>0 and len(set(map(len,groups)))==1
    if any(not any(row) for row in groups):
        return Q(0)
    masks=[sum((1<<j) for j,t in enumerate(col) if t) for col in zip(*groups)]
    return stencil(masks,draw,wave,second)


def law_moments(weights,nodes):
    return tuple(sum(w*x**j for w,x in zip(weights,nodes)) for j in range(3))


def pol(a,b,scale):
    return a*b/scale,-(a+b)/scale,Q(1)/scale


def majorants(nodes,K):
    """One-based threshold. All quadratics dominate 1_{index>=K} at the given nodes."""
    x=nodes
    if K>len(x):
        yield (Q(0),)*3
        return
    yield Q(1),Q(0),Q(0)
    if K<=1:return
    z=x[K-1]
    yield -x[0]/(z-x[0]),Q(1)/(z-x[0]),Q(0)
    for i in range(K-2):
        yield pol(x[i],x[i+1],(z-x[i])*(z-x[i+1]))
    if K<len(x):
        a,b,c=pol(z,x[-1],(x[0]-z)*(x[0]-x[-1]))
        yield 1-a,-b,-c


def evaluate(poly,moments):
    return sum(a*b for a,b in zip(poly,moments))


def threshold(nodes,K,moments):
    """Exact input, sharp interval for sum_{k>=K} mass_k, with a fixed finite support."""
    x=tuple(map(Q,nodes))
    assert x and all(a<b for a,b in zip(x,x[1:]))
    M,T,S=map(Q,moments)
    assert M>=0 and x[0]*M<=T<=x[-1]*M
    assert S<=(x[0]+x[-1])*T-x[0]*x[-1]*M
    if len(x)==1:assert S==x[0]**2*M
    for a,b in zip(x,x[1:]):
        assert S>=(a+b)*T-a*b*M
    H=min((evaluate(p,(M,T,S)),p) for p in majorants(x,K))
    G=min((evaluate(p,(M,-T,S)),p) for p in majorants(tuple(-y for y in reversed(x)),len(x)-K+2))
    low=(1-G[1][0],G[1][1],-G[1][2])
    assert 0<=M-G[0]<=H[0]<=M and evaluate(low,(M,T,S))==M-G[0]
    return (M-G[0],H[0]),(low,H[1])


def validate():
    # Independent enumeration of vertex laws on at most three support points.
    count=0
    for n in range(3,9):
        p=Q(1,n)
        x=[1-(1-p)**j for j in range(1,n+1)]
        for weights in [[Q(1,n)]*n,[Q((i+1)**2,100) for i in range(n)],
                        [Q(int(j==0 or j==n-1),2) for j in range(n)]]:
            m=law_moments(weights,x)
            laws=[]
            for triple in combinations(range(n),3):
                v=[Q(0)]*n
                for pos,i in enumerate(triple):
                    a,b=(x[triple[(pos+t)%3]] for t in (1,2))
                    v[i]=evaluate(pol(a,b,(x[i]-a)*(x[i]-b)),m)
                if min(v)>=0:
                    assert law_moments(v,x)==m
                    laws.append(v)
            for K in range(1,n+2):
                bounds,(lower,upper)=threshold(x,K,m)
                candidates=[sum(v[K-1:]) for v in laws]
                assert bounds==(min(candidates),max(candidates))
                for i,t in enumerate(x):
                    test=(1,t,t*t)
                    assert evaluate(lower,test)<=int(i+1>=K)<=evaluate(upper,test)
                count+=1
    return count


def contrasts():
    # At three fixed coordinates the expected Walsh monomial product is either zero or one.
    count=0
    for masks in product(range(8),repeat=3):
        for I in range(1,8):
            total=0
            for b,c in product(range(8),repeat=2):
                if all(not (I>>i&1) or not ((b^c)&a) for i,a in enumerate(masks)):
                    total+=(-1)**(b.bit_count()+c.bit_count())
            hits=all(any((I>>i&1) and (a>>j&1) for i,a in enumerate(masks)) for j in range(3))
            assert total==8*int(hits)
            count+=1
    # The callback itself is tested on a biased product measure with a single overlap.
    # Edges are assigned A+B and C respectively. Eight corners share 4+2 random signs.
    avg=Q(0)
    for values in product((-1,1),repeat=6):
        w=prod(Q(1,3) if x==1 else Q(2,3) for x in values)
        stream=iter(values)
        wave=lambda x:Q(3)+x[0]-x[1]+2*x[0]*x[1]
        val=fixed_stencil([[1,0],[1,0],[0,1]],lambda e:next(stream),wave,wave)
        avg+=w*val
    assert avg==4*Q(8,9)**2
    assert fixed_stencil([[1,0],[0,0]],None,None)==0
    return dict(walsh_checks=count,biased_overlap_mean=str(avg))


def ambiguity(n):
    # The two laws agree through degree two in w_k, even when the tail probabilities differ.
    p=Q(1,n)
    K=n
    x=tuple(1-(1-p)**k for k in range(1,n+1))
    idx=(0,n//2-1,n-2,n-1)
    a=[Q(1)/prod(x[i]-x[j] for j in idx if j!=i) for i in idx]
    den=sum(v for v in a if v>0)
    vec=[]
    for sign in (-1,1):
        w=[Q(0)]*n
        for j,v in zip(idx,a):w[j]=max(Q(0),sign*v/den)
        vec.append(w)
    m=law_moments(vec[0],x)
    assert m==law_moments(vec[1],x)
    bounds,_=threshold(x,K,m)
    assert vec[0][-1]==0 and vec[1][-1]==bounds[1] and bounds[0]==0
    return dict(n=n,m1=float(m[1]),m2=float(m[2]),tail_interval=list(map(float,bounds)))


def gain_example():
    p=Q(1,8)
    x=tuple(1-(1-p)**i for i in range(1,17))
    w=[Q(0)]*16
    w[1],w[2],w[7]=Q(2,5),Q(59,100),Q(1,100)
    m=law_moments(w,x)
    (l,u),_=threshold(x,8,m)
    old=m[2]/x[7]**2
    assert u==Q(1,100) and old>20*u and l<=u
    return dict(K=8,old=float(old),sharp=[float(l),float(u)])


if __name__=='__main__':
    print(json.dumps(dict(contrasts=contrasts(),sharp_checks=validate(),gain=gain_example(),
                          ambiguity=[ambiguity(n) for n in (8,32,128)]),indent=2))
