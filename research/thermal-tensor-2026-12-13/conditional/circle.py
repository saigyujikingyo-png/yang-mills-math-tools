"""Five-endpoint test with exact integer enclosures on the Q8 rotor.
No Gibbs chain is generated. All time kernels are actual matrix powers.
"""
from functools import lru_cache
from math import isqrt
from fractions import Fraction as F
from quaternion import Rotor
import json

G=10**32
D=10**20
OUT=10**12


def up(n,d):
    return -((-n)//d)


def model(weight,s=4,m=16):
    L=m*s
    X=Rotor()
    X.initialize(weight)
    n=X.n
    X.s=s
    X.Z=X.trace(X.power(s))
    ids=X.ids

    @lru_cache(None)
    def amplitude(t):
        mat=X.power(t)
        return max(max(row) for row in mat)

    @lru_cache(None)
    def scaled(t):
        A=amplitude(t)
        return [[G*a//A for a in row] for row in X.power(t)]

    @lru_cache(None)
    def roots(t,x,z,reverse):
        H=X.power(t)
        cap=amplitude(t)
        if not reverse:
            a,b=H[x],H[z]
        else:
            a=[row[x] for row in H]
            b=[row[z] for row in H]
        return [isqrt(i*j*G**2)//cap for i,j in zip(a,b)]

    @lru_cache(None)
    def H(t,a,b):
        if a>b:
            return H(t,b,a)
        assert 0<a<=b and t>=a+b
        mid=t-a-b
        den=G**3*X.trace(X.power(t))
        factor=amplitude(a)*amplitude(mid)*amplitude(b)*D
        Q=scaled(mid)
        ans=[]
        for x,z,mul in X.pairs:
            left=roots(a,x,z,False)
            right=roots(b,x,z,True)
            v=sum(q*sum(w*j for w,j in zip(row,right)) for q,row in zip(left,Q))
            err=n*n*((G+1)**3-G**3)
            lo=v*factor//den
            hi=up((v+err)*factor,den)
            if x==z:
                diag=D*X.power(t)[x][x]
                Z=X.trace(X.power(t))
                assert lo*Z<=diag<=hi*Z
            if 2*a==2*b==t:
                T=X.power(t)
                exact=T[x][z]*T[z][x]*D*D
                Z=X.trace(T)
                assert (lo*Z)**2<=exact<=(hi*Z)**2
            ans.append((lo,hi))
        assert sum(mul*v[0] for v,(x,z,mul) in zip(ans,X.pairs) if x==z)<=D
        assert sum(mul*v[1] for v,(x,z,mul) in zip(ans,X.pairs) if x==z)>=D
        return ans

    @lru_cache(None)
    def inner(a,b,c,d):
        A,B=H(s,a,b),H(L,c,d)
        left=sum(m*v[0]*w[0] for v,w,(_,_,m) in zip(A,B,X.pairs))
        right=sum(m*v[1]*w[1] for v,w,(_,_,m) in zip(A,B,X.pairs))
        return left,right

    def box(v,scale=1):
        lo,hi=v
        result=[lo*OUT//(D*D*scale),up(hi*OUT,D*D*scale)]
        assert result[1]-result[0]<=2
        return result

    def sym(a,b):
        return box(inner(a,a,b,b))

    # Projecting onto each normalised sum gives (1+aff)/2 per leg.
    # Reflecting through that sum gives one, i.e. exact local transport.
    R=[(1,1,1),(1,2,2),(2,2,1)]
    mid=box([sum(k*h*inner(a,b,c,d)[i]
                 for a,b,k in R for c,d,h in R) for i in range(2)],16)
    raw=sym(1,1)
    short=sym(2,1)
    long=sym(1,2)
    released=sym(2,2)
    assert raw[1]<mid[0] and mid[1]<released[0]
    assert raw[1]<min(short[0],long[0]) and max(short[1],long[1])<released[0]
    exact=[dict(k=k,A=sym(2,k*s)) for k in (1,2,4,7,8)]
    seq=[released]+[r["A"] for r in exact]
    assert all(x[0]<=y[1] for x,y in zip(seq,seq[1:]))
    # Exact full-circle value, including all multiplicities.
    top=F(X.trace(X.power(L+s)),X.trace(X.power(s))*X.trace(X.power(L)))
    assert seq[-1][0]<=top*OUT<=seq[-1][1]
    _,tr=X.perron()
    assert top*tr[0]<=10**15
    assert released[0]*128>OUT
    return dict(weight=weight,s=s,m=m,perron_Ks_grid_1e15=tr,
                frozen=raw,short_only=short,long_only=long,
                four_positive_projections=mid,four_reflections=released,
                pair_coin_entropy_lower=released[0]**2//OUT,
                no_threshold_inference=True,larger_releases=exact)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(dict(scale=OUT,orbits=176,ordered_classes=228,
                          test=model(12)),indent=2))
