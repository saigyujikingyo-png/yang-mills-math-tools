"""Four-dimensional anisotropic Wilson controls. Bounds are rational."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from collections import Counter
import json
from replay import PI

U=10**28
G=10**12


def up(x):
    return F(-((-x.numerator*U)//x.denominator),U)


def high(x):
    return -((-x.numerator*G)//x.denominator)


def low(x):
    return x.numerator*G//x.denominator


def exponential(x,n=58):
    x=F(x)
    assert 0<=x<=10
    z=t=F(1)
    for j in range(1,n+1):
        t=t*x/j
        z+=t
    return up(z+t*x/(n+1)/(1-x/(n+2)))


def cosh_upper(x,n=32):
    x=F(x)
    assert 0<=x<20
    z=t=F(1)
    for j in range(1,n+1):
        t=t*x*x/(2*j*(2*j-1))
        z+=t
    ratio=x*x/((2*n+1)*(2*n+2))
    return up(z+t*ratio/(1-ratio))


def sech(v):
    e=exponential(v)
    return 2*e/(e*e+1)


@lru_cache(None)
def bessel(j,x,n=32):
    assert 0<x<=6 and j>=1
    z=F(1)
    for i in range(1,j+1):
        z=z*x/(2*i)
    total=z
    for k in range(1,n+1):
        z=z*x*x/(4*k*(k+j))
        total+=z
    ratio=x*x/(4*(n+1)*(n+j+1))
    return total,total+z*ratio/(1-ratio)


@lru_cache(None)
def r(j,x):
    return up(bessel(j,x)[1]/bessel(1,x)[0])


@lru_cache(None)
def delta(t,x,J=18):
    ans=sum(j*j*r(j,x)**t for j in range(2,J+1))
    ratio=F((J+1)**2,J**2)*(x/(2*(J+1)))**t
    assert 0<ratio<1
    return up(ans+J*J*r(J,x)**t*ratio/(1-ratio))


def spread(t,x):
    v=delta(t,x)
    assert v<1
    return up(2*v/(1-v*v))


@lru_cache(None)
def Gbound(w,x):
    d=delta(w,x)
    g=F(0)
    for j in range(w):
        t=min(j,w-j)
        g+=((r(2,x)**t+delta(w-t,x))/(1-d))**2
    return up(g)


def row(x,lam,w=12,y=12,z=12,s=6):
    P=y*z
    g=Gbound(w,x)
    D0=up(P*spread(w,x))
    # log(1+u) <= u. This choice is deliberately conservative.
    C=up(F(P,2)*g/(4*w)*(cosh_upper(4*w*lam)-1))
    D=D0+C
    e=exponential(D)
    q=(e-1)/(e+1)
    ex=(e-1)**2/(4*e)*q**(s-2)
    return dict(lambda_value=str(lam),C_high=high(C),D_high=high(D),
                spectral_radius_high=high(q),pure_low=low(1/(1+ex)**2),
                endpoint_low=low(sech(2*D)),witness_low=low(sech(2*D0)/exponential(4*C)))


def table_counts(s,d,w,y,z):
    # Assign each mixed face to its earliest movable vertex.
    assigned=Counter()
    movable=set()
    number=0
    for mode,nt in ((0,s),(1,2*d)):
        for t,i,j,k in product(range(nt),range(w),range(y),range(z)):
            a=(mode,t,i,j,k)
            if not mode or t:
                movable.add(a)
            for dim in (1,2):
                if dim==2 and mode and not t:
                    continue
                for transverse in (3,4):
                    vertices=[]
                    for du,dv in product(range(2),repeat=2):
                        v=list(a)
                        v[dim]+=du
                        v[transverse]+=dv
                        if not mode:
                            v[1]%=nt
                        v[2]%=w
                        v[3]%=y
                        v[4]%=z
                        if not mode or v[1] not in (0,nt):
                            vertices.append(tuple(v))
                    assigned[min(vertices)]+=1
                    number+=1
    assert all(v in movable for v in assigned)
    cost=sum(dv*dv for dv in assigned.values())
    assert cost==(4*s*w+2*(s+w)+(8*d+1)*w+4*d-2)*(4*y*z+2*(y+z))
    assert number==w*y*z*(4*s+8*d-2)
    return [number,cost]


def cases(x,s=6,d=6,w=12,y=12,z=12):
    P=y*z
    D0=up(P*spread(w,x))
    lam=F(9,10000)
    E=F(582816,8)*lam**2
    h=s//2
    width=spread(w*h,x)+spread(w*d,x)
    A=sech(width)**P/exponential(E)
    bh=up(x*PI[1]**2/(2*w*h))
    bd=up(x*PI[1]**2/(2*w*d))
    # Four h and four d probabilities per plane, each dlog/(4*n).
    def logcost(j):
        v=delta(w*j,x)
        assert v<1
        return up(x*(PI[1]**2/3-F(1,2))/(2*w*j)+v/(1-v))
    dh,dd=logcost(h),logcost(d)
    assert 0<dh<2*bh and 0<dd<2*bd
    g=P*(dh+dd)
    n=int(g*20)+1
    assert g/n<F(1,20)
    measured=A/exponential(g/n)
    assert A>F(94,100)
    samples=4*P*n*(exponential(dh)+exponential(dd))
    # Only the 4P real proposals are needed for the midpoint score.
    u=P*width
    direct=A/exponential(2*u)
    direct_trials=2*P*(exponential(dh)+exponential(dd))
    # Four copies per arm length for the two orientations in I6.
    assert 4*P*(dh+dd)/(4*n)==g/n
    assert direct>measured and direct_trials<samples
    vals=[row(x,F(t,1000)) for t in (0,5,10,12,14,15,16,17,18)]
    assert all(a["pure_low"]>b["pure_low"] for a,b in zip(vals,vals[1:]))
    assert vals[3]["pure_low"]>937240000000
    return dict(beta=str(x),r_upper=high(r(2,x)),delta_12_upper=high(delta(w,x)),
                delta_36_upper=high(delta(w*h,x)),delta_72_upper=high(delta(w*d,x)),
                G_upper=high(Gbound(w,x)),D0_upper=high(D0),rows=vals,
                full_arms=dict(lambda_value=str(lam),C_upper=high(E),H_lower=low(A),
                    logcost_h_high=high(dh),logcost_d_high=high(dd),
                    repetitions_per_rate=n,expected_cylinder_trials_upper=int(samples)+1,
                    score_lower=low(measured),direct_log_half_width_high=high(u),
                    direct_score_lower=low(direct),direct_expected_trials_upper=int(direct_trials)+1))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(dict(scale=G,counts=[table_counts(*args) for args in
                        [(4,2,4,6,4),(6,6,12,12,12),(8,5,6,4,8)]],
                        conditions="anisotropic only, two weak electric orientations",
                        results=[cases(F(t)) for t in ("2.299188","2.510363")]),indent=2))
