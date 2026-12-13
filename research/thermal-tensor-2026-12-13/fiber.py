"""Finite exact tests for the common truncation and the character in FIBER."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def average(a):
    return sum(a)/len(a)


def gm(a,b):
    # Complex numbers with rational real and imaginary parts.
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def ga(values):
    a,b=zip(*values)
    return sum(a),sum(b)


def conj(x):
    return x[0],-x[1]


def character():
    I=[(1,0),(0,1),(-1,0),(0,-1)]
    signs=list(product((-1,1),repeat=4))
    def proj(v,k):
        return [gm(I[(k*j)%4],gm((F(1,4),0),
             ga(gm(I[(-k*t)%4],v[t]) for t in range(4)))) for j in range(4)]
    count=0
    for k in (1,2,3):
        for f in signs:
            p=proj([(x,0) for x in f],k)
            assert proj(p,k)==p
            assert all(dot(x,x)<=1 for x in p)
            for g in signs:
                q=proj([(x,0) for x in g],k)
                for j,h in product(range(4),repeat=2):
                    both=gm(conj(p[j]),q[h])
                    direct=gm((F(1,16),0),ga(
                        gm((f[(j+u)%4]*g[(h+v)%4],0),I[(k*(u-v))%4])
                        for u,v in product(range(4),repeat=2)))
                    assert both==direct
                    count+=1
    assert proj(I,1)==I
    assert proj(I,3)==[(0,0)]*4
    return count


def common():
    # Site = (r,u), with u in Z/4. All rows below are multiplied by i^u.
    # The transfer is q*identity+(1-q)*uniform. It commutes with the action.
    tests=0
    for n in (4,16):
        U=range(n)
        H=[tuple(F((-1)**bin(i&j).count("1"),isqrt(n)) for j in U) for i in U]
        assert all(dot(H[i],H[j])==(i==j) for i,j in product(U,repeat=2))
        lengths=[F(3 if i==0 else (2 if i%2 else 1)) for i in U]
        K=F(2)
        Z=[tuple(lengths[i]*x for x in H[i]) for i in U]
        V=[tuple(x/max(K,lengths[i]) for x in Z[i]) for i in U]
        residual=average([dot([z-K*v for z,v in zip(a,b)],
                              [z-K*v for z,v in zip(a,b)]) for a,b in zip(Z,V)])
        assert residual<=average([l**4 for l in lengths])/K**2
        for r,q in product(range(1,n),[F(1,8),F(3,4),F(1)]):
            # Signed low rank comparator. Left row is rotated, right row is not.
            # Projection onto its right kernel deletes exactly the first r Walsh rows.
            J=[[F(i==j)-sum(H[a][i]*H[a][j] for a in range(r))
                for j in U] for i in U]
            W=[[dot(row,col) for col in zip(*J)] for row in V]
            assert all(dot(w,w)<=1 for w in W)
            loss=average([dot(w,w) for w in V])-average([dot(w,w) for w in W])
            assert 0<=loss<=F(r,n)
            # The comparator is deliberately nonsymmetric.
            contrast=sum((-1)**i*dot(W[(i+1)%n],W[i]) for i in range(r))
            assert contrast==0
            trace=q*average([dot(w,w) for w in W])-contrast
            assert trace>=q*(average([dot(w,w) for w in V])-F(r,n))
            assert all(not any(W[i]) for i in range(r))
            # One bounded character witness, obtained by taking the last n-r rows.
            direct=q*F(n-r,n)
            assert trace<=direct
            tests+=1
    return tests


if __name__=="__main__":
    print(json.dumps(dict(two_sided_character_products=character(),
                          common_truncations=common()),indent=2))
