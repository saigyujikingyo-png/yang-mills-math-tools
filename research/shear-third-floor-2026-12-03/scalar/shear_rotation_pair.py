"""Zero-centre diagonal twists. All capacities are exact. The seam check uses synthetic SU(2) fields."""
from fractions import Fraction as Q
from itertools import product
from math import log, exp, sqrt
import json, random


def capacity(mass, cap):
    if cap==0:
        return Q(0)
    k=mass//cap
    return k*cap**2+(mass-k*cap)**2

def exclude(p,r,r2,u=Q(4,5)):
    """Exact inputs only. Reject a standard doublet >=u. Simple test takes p lower, r upper and r2 lower."""
    a=(1+2*r)/3
    a2=p*(1+2*r2)/3
    t=p*(1-r2)/3
    if not (0<p<=1 and 0<=r<=1 and 0<=r2<=1 and 0<u<=1):
        raise ValueError
    if t==0 or a2*a2*u*u>t*a*a:
        return True
    m2=min(t,((1-r)/3)**2)/(u*u)
    if m2==0:
        return True
    from math import isqrt
    k=isqrt((a*a)//m2)
    # a2 > a^2 + k(k+1)m^2 - 2ka*m
    v=a*a+k*(k+1)*m2-a2
    return v<0 or v*v<4*k*k*a*a*m2

def double_exclude(p_lower,r2_lower,u=Q(4,5)):
    """Sharp exclusion using p and the double-circle rotation alone, by squaring after sign checks."""
    p=p_lower
    if not (0<p<=1 and 0<=r2_lower<=1 and 0<u<=1):
        raise ValueError
    if r2_lower==1:
        return True
    # At least one vacuum. If chi*u^2<1 use the ordinary vacuum+doublet cap, proved for u>=1/2.
    if u<Q(1,2):
        raise ValueError("u below 1/2 needs another breakpoint check")
    x=max(Q(1),u*u*(1+2*r2_lower)/(1-r2_lower))
    k=int(x)
    r=x-k
    j=k+1
    v=x+2*u*u-p*((k+2*u)**2+r)
    return (v<0 or v*v<4*p*p*(k+2*u)**2*r) and p*(j+2*u)**2>j+2*u*u

def packed(s):
    a,b=s
    z=sum(a)+2*sum(b)
    z2=sum(x*x for x in a)+2*sum(x*x for x in b)
    r=(sum(a)-sum(b))/z
    r2=(sum(x*x for x in a)-sum(x*x for x in b))/z2
    return z2/z**2,r,r2

def mul(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return (a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g-b*h+c*e+d*f,a*h+b*g-c*f+d*e)
def adj(x):
    return (x[0],-x[1],-x[2],-x[3])
def rotate(x,k):
    return tuple(x[(i-k)%3] for i in range(3))
def step(x,i,L):
    return tuple((v+(i==j))%L for j,v in enumerate(x))
def terms(L,B,T,V,k):
    """B,T are bottom (initial) and top (last) spatial links. V maps last sites to rotated initial sites."""
    total=0.
    cut=[0.]*3
    for x in product(range(L),repeat=3):
        for i in range(3):
            end=step(x,i,L)
            y=rotate(x,k)
            j=(i+k)%3
            assert rotate(end,k)==step(y,j,L)
            b=B[y,j]
            d=mul(mul(T[x,i],V[end]),adj(b))
            a=mul(d,adj(V[x]))[0]
            if x[i]==L-1:
                cut[i]+=a
            else:
                total+=a
    return total,cut
def logweight(t,beta):
    w,c=t
    return beta*w+sum(abs(beta*a)+log(1+exp(-2*abs(beta*a)))-log(2) for a in c)
def probabilities(ts,beta):
    l=[logweight(t,beta) for t in ts]
    w=[exp(x-max(l)) for x in l]
    return [x/sum(w) for x in w]
def check_seams():
    rng=random.Random(3560009)
    def rand():
        v=[rng.gauss(0,1) for _ in range(4)]
        r=sqrt(sum(x*x for x in v))
        return tuple(x/r for x in v)
    G=list(product((-1,1),repeat=3))
    def value(t,e):
        return t[0]+sum(a*b for a,b in zip(t[1],e))
    def flip(U,z,L):
        return {(x,i):tuple(a*z[i] for a in u) if x[i]==L-1 else u for (x,i),u in U.items()}
    n=0
    for L in [3,4,6]:
        sites=list(product(range(L),repeat=3))
        B,T=[{(x,i):rand() for x in sites for i in range(3)} for _ in range(2)]
        V={x:rand() for x in sites}
        ts=[terms(L,B,T,V,k) for k in range(3)]
        assert abs(sum(probabilities(ts,2.299188))-1)<1e-12
        for k,t in enumerate(ts):
            for beta in [0.1,2.299188,2.510363]:
                assert abs(log(sum(exp(beta*value(t,e)) for e in G)/8)-logweight(t,beta))<1e-11
            H,D=[{x:rand() for x in sites} for _ in range(2)]
            def gauge(U,J):
                return {(x,i):mul(mul(J[x],u),adj(J[step(x,i,L)])) for (x,i),u in U.items()}
            tg=terms(L,gauge(B,D),gauge(T,H),{x:mul(mul(H[x],u),adj(D[rotate(x,k)])) for x,u in V.items()},k)
            assert abs(logweight(tg,2.3)-logweight(t,2.3))<1e-11
            orbit=set()
            for z in G:
                t1=terms(L,flip(B,z,L),flip(T,z,L),V,k)
                s=tuple(z[i]*z[(i+k)%3] for i in range(3))
                orbit.add(s)
                for e in G:
                    assert abs(value(t1,e)-value(t,[a*b for a,b in zip(s,e)]))<1e-11
                    n+=1
            assert len(orbit)==(1 if k==0 else 4)
    return n
def main():
    n=0
    for v in product(range(1,11), repeat=4):
        a,b,c,d=[Q(i,10) for i in v]
        data=packed(([Q(1),a,b],[c,d]))
        if min(data[1:])<0:
            continue
        if max(c,d)>=Q(4,5):
            assert not exclude(*data) and not double_exclude(data[0],data[2])
            n+=1
    t=packed(([Q(1),Q(1,2)],[Q(2,5),Q(1,5)]))
    assert t[1]==Q(1,3) and t[0]<Q(41,162) and exclude(*t) and double_exclude(t[0],t[2])
    assert not exclude(*packed(([Q(1)],[Q(4,5)])))
    for r,b in [(Q(7,50),Q(7,32)),(Q(1,4),Q(1,3))]:
        assert 2*r/(1+2*r)==b
    print(json.dumps(dict(target_spectra=n,center_checks=check_seams(),two_circle_fixture=list(map(str,t)),excluded=True),indent=2))
if __name__=='__main__':
    main()
