"""Cauchy--Binet check on the 162 upstream laws plus 162 exact Ritz laws."""
import json
from fractions import Fraction as Q
from itertools import combinations,product
from math import prod
from random import Random
from rational import solve


def poly(roots):
    q=[Q(1)]
    for z in roots:
        q=[x-z*y for x,y in zip([0]+q,q+[0])]
    return q


def ev(q,x):
    y=Q(0)
    for z in reversed(q):
        y=y*x+z
    return y


def norm2(q):
    return sum(v*v for v in q)


def weight(s,t,j):
    return t**(j-1)*j if s==t else (s**j-t**j)/(s-t)


def volume(x,w,n):
    # Evaluate a determinant using subsets instead of pivoting a moment matrix.
    return sum(prod(w[i] for i in u)*prod((x[j]-x[i])**2 for i,j in combinations(u,2))
               for u in combinations(range(len(x)),n))


def bounds(x,w,n):
    v=volume(x,w,n)
    d=volume(x,[s*p for s,p in zip(x,w)],n)
    e=volume(x,[s*s*p for s,p in zip(x,w)],n)
    f=volume(x,w,n+1)
    return d/v,e/v,f/(v*sum(w))


def monic(x,w,n):
    m=[sum(p*s**i for p,s in zip(w,x)) for i in range(2*n)]
    sol=solve([m[i:i+n] for i in range(n)],[[-m[n+i]] for i in range(n)])
    return [v[0] for v in sol]+[Q(1)]


def check(n,a,b,t,s,mu,known=None):
    x=[v**a for v in s]
    w0=[p/weight(v,t,a) for p,v in zip(mu,s)]
    wt=[p*weight(v,t,b) for p,v in zip(w0,s)]
    d,e,f=bounds(x,w0,n)
    de,_,_=bounds(x,wt,n)
    z=volume(x,mu,n+1)/(volume(x,mu,n)*sum(mu))
    assert 1>de>=d>=e>=f>=t**(a-1)*z/a>0
    assert a!=1 or f==z
    assert b!=1 or de==d
    p=monic(x,w0,n)
    pe=monic(x,wt,n)
    assert abs(p[0])==d and abs(pe[0])==de
    assert 4*norm2(p)>=3*(ev(p,Q(-2))/2**n)**2>=3*abs(ev(p,-1))
    assert de**2*norm2(p)>=d**2*norm2(pe)
    J=sum(w/v for w,v in zip(w0,s))
    mass=sum(w*ev(p,y)**2 for w,y in zip(w0,x))
    assert mass==f*sum(w0)
    if a==1:
        assert mass<=p[0]**2*J
    # Raise to 2a to avoid fractional powers of the normalized constant term.
    assert mass**(2*a)<=(3*J)**(2*a)*p[0]**(2*a+2)*norm2(p)**(a-1)
    if known is not None:
        q=known
        assert pe==[r-t**a*v for r,v in zip([0]+q,q+[0])]
        for i in range(n):
            assert sum(y**i*(v**b-t**b)*ev(q,y)*w for y,v,w in zip(x,s,mu))==0
        assert de==t**a*abs(q[0])
        assert t**(2*a)*q[0]**2*norm2(p)>=d**2*norm2(q)
        assert (abs(q[0])*abs(ev(p,-1))*t**a>=
                abs(ev(q,-1))*(1+t**a)*d)
    return int(de==d)


def designed(n,a,b,t,k):
    # A strictly interlacing numerator gives positive original masses by residues.
    def knot(i):
        return t*i/(2*k) if i<=2*k else t+(1-t)*(i-2*k)/(2*(n+1-k))
    s=[knot(2*i+1) for i in range(n+1)]
    x=[v**a for v in s]
    q=poly([knot(2*i)**a for i in range(1,n+1) if i!=k])
    mu=[1/(prod(y-z for z in x if z!=y)*(v**b-t**b)*ev(q,y)) for y,v in zip(x,s)]
    assert min(mu)>0
    return s,mu,q


def test():
    rng=Random(2803)
    count=ties=actual=0
    for n,a,b,t in product(range(1,7),(1,2,4),(1,2,5),(Q(1,19),Q(4,5),Q(1,2))):
        s=[Q(i,25) for i in sorted(rng.sample(range(1,25),n+3))]
        mu=[Q(rng.randint(1,9),11) for _ in s]
        ties+=check(n,a,b,t,s,mu)
        count+=1
        k=1+(a+2*b+count)%n
        check(n,a,b,t,*designed(n,a,b,t,k))
        actual+=1
    assert count==actual==162 and ties==54
    assert not volume([Q(1,2)],[Q(1)],2)
    assert not volume([Q(1,3)]*2,[Q(2),Q(1)],2)
    return dict(upstream=count,interlaced_ritz=actual,equal_tilts=ties,rank_edges=2,
                original_seed=2803,source='exact finite spectral controls',wilson_data=False)


if __name__=='__main__':
    print(json.dumps(test(),sort_keys=True,indent=2))
