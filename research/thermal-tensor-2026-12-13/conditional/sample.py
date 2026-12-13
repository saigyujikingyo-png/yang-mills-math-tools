"""Floating-point SU(2) Wilson cylinder demonstration. No production data.

All angles use unit quaternions. This checks frames and path orientation. It
does not replace exact root sampling or directed rounding in a proof.
"""
import argparse
import json
import math
import random
from coins import ratio_root,bounded
from transverse import bessel,r,high,low
from fractions import Fraction as F
from functools import lru_cache

I=(1.,0.,0.,0.)


def mult(q,r):
    a,b,c,d=q
    w,x,y,z=r
    return (a*w-b*x-c*y-d*z,a*x+b*w+c*z-d*y,a*y-b*z+c*w+d*x,a*z+b*y-c*x+d*w)


def inv(q):
    a,b,c,d=q
    return (a,-b,-c,-d)


def dot(q,r):
    return sum(x*y for x,y in zip(q,r))


def unit(q):
    n=math.sqrt(dot(q,q))
    assert n>0
    return tuple(x/n for x in q)


def close(a,b):
    return max(abs(x-y) for x,y in zip(a,b))<1e-9


def sphere(rng,d):
    return unit(tuple(rng.gauss(0,1) for _ in range(d)))


def face(rng,beta):
    if beta<1:
        while True:
            v=sphere(rng,4)
            if rng.random()<math.exp(beta*(v[0]-1)):
                return v
    while True:
        y=sum(rng.gauss(0,1)**2 for _ in range(3))/(2*beta)
        if y>=2 or rng.random()**2>1-y/2:
            continue
        norm=math.sqrt(y*(2-y))
        return (1-y,)+tuple(norm*t for t in sphere(rng,3))


def conj(x,y):
    return mult(mult(x,y),inv(x))


def verify_inverse(rng,w,D,x,y,H):
    """Reconstruct the temporal links in spatial-tree gauge, then all faces."""
    ell=(len(D)-1)//w
    frames=[I]+[sphere(rng,4) for _ in range(ell-1)]+[H]
    XX=[x]
    for t in range(1,ell+1):
        B=mult(inv(D[w*t]),x)
        XX.append(conj(inv(frames[t]),B))
    assert close(XX[-1],y)
    for t in range(ell):
        # Prefix products are ordered a_(w-1),...,a_0, left to right.
        a=[]
        for j in range(w):
            k=w*t+w-j
            a.append(conj(inv(frames[t]),mult(inv(D[k-1]),D[k])))
        G=[mult(inv(frames[t]),frames[t+1])]
        for j in range(w-1):
            G.append(mult(a[j],G[-1]))
        observed=mult(mult(mult(XX[t],G[0]),inv(XX[t+1])),inv(G[-1]))
        assert close(observed,a[w-1])
    return XX


def trial(rng,w,ell,beta,x,y):
    """One fresh trial including a fresh relative frame. None is rejection."""
    n=w*ell
    H=sphere(rng,4)
    target=mult(x,conj(H,inv(y)))
    C=[I]
    for _ in range(n):
        C.append(unit(mult(C[-1],face(rng,beta))))
    shift=unit(mult(C[-1],inv(target)))
    norm=math.sqrt(sum(z*z for z in shift[1:]))
    angle=math.atan2(norm,shift[0])/n
    co=math.cos(angle)
    axis=tuple(z/norm for z in shift[1:]) if norm>0 else (1.,0.,0.)
    up=(co,)+tuple(t*math.sin(angle) for t in axis)
    down=inv(up)
    D=[I]
    t=I
    total=plus=minus=0.
    for j in range(1,n+1):
        t=mult(down,t)
        a=D[-1]
        b=unit(mult(t,C[j]))
        total+=dot(a,b)
        plus+=dot(a,mult(up,b))
        minus+=dot(a,mult(down,b))
        D.append(b)
    assert close(D[-1],target)
    assert abs((plus+minus)/2-total*co)<1e-9
    assert abs(plus-sum(dot(C[j],C[j-1]) for j in range(1,n+1)))<1e-9
    z=abs(beta*(plus-minus)/2)
    log_cosh=z+math.log1p(math.exp(-2*z))-math.log(2)
    # Sign-symmetric improvement, independent of the endpoint after averaging.
    log_accept=beta*(1-co)*(total-n)-log_cosh
    assert log_accept<=1e-9
    if rng.random()>=math.exp(log_accept):
        return None
    return D,H


def closed(rng,w,n,beta):
    attempts=0
    while True:
        attempts+=1
        x=sphere(rng,4)
        out=trial(rng,w,n,beta,x,x)
        if out is not None:
            D,H=out
            return verify_inverse(rng,w,D,x,x,H),attempts


def fail_count(rng,w,l,beta,x,y):
    k=0
    while trial(rng,w,l,beta,x,y) is None:
        k+=1
    return k


@lru_cache(None)
def spectral_weights(beta):
    return [1.]+[float(r(i,F(beta))) for i in range(2,19)]


def cylinder(x,y,n,beta):
    def chi(a):
        v=[1.,2*a[0]]
        for _ in range(16):
            v.append(2*a[0]*v[-1]-v[-2])
        return v
    return sum(u*v*r0**n for u,v,r0 in zip(chi(x),chi(y),spectral_weights(beta)))


def trace(t,beta):
    b=F(beta)
    lo=1+sum((bessel(j,b)[0]/bessel(1,b)[1])**t for j in range(2,19))
    end=(b/38)**t
    hi=1+sum(r(j,b)**t for j in range(2,19))+r(18,b)**t*end/(1-end)
    assert lo<=hi and hi-lo<F(1,10**20)
    return lo,hi


def run(seed,roots,rep,w,s,L,d,beta):
    assert w>=2 and s>=4 and not s%2 and s<=d<=L//2 and beta>0
    assert roots>=1 and rep>=1
    rng=random.Random(seed)
    h=s//2
    total=cycles=0
    acc=[]
    raw=[]
    direct=[]
    for _ in range(roots):
        short,q=closed(rng,w,s,beta)
        long,r=closed(rng,w,L,beta)
        cycles+=q+r
        x,y,z,u,v=short[0],short[h],long[0],long[d],long[-d-1]
        if 2*d==L:
            assert close(u,v)
        def Z(a,b):
            return (cylinder(a,y,h*w,beta)**2*
                    cylinder(b,u,d*w,beta)*cylinder(v,b,d*w,beta))
        d0=math.sqrt(Z(z,x)/Z(x,z))
        direct.append(2*d0/(1+d0))
        def count_arms(a,b):
            return [[fail_count(rng,w,t,beta,c,e) for _ in range(rep)]
                    for t,c,e in ((h,a,y),(h,y,a),(d,b,u),(d,v,b))]
        # Z(Q layout | fixed centres) divided by Z(P layout | fixed centres).
        p=count_arms(x,z)
        q=count_arms(z,x)
        total+=sum(sum(row)+rep for row in p+q)
        ratio=ratio_root(1,q,p)
        acc.append(float(bounded(ratio)))
        raw.append(float(ratio))
    scale=10**8
    k=trace(w*s,beta)
    v=trace(w*L,beta)
    z=trace(w*(L+s),beta)
    full=[low(z[0]/(k[1]*v[1])),high(z[1]/(k[0]*v[0]))]
    return dict(w=w,s=s,L=L,d=d,beta=beta,seed=seed,independent_starts=roots,
                repeats=rep,whole_circle_attempts=cycles,arm_attempts=total,
                full_diameter_affinity_grid_1e12=full,
                mean_direct_bounded_grid=round(scale*sum(direct)/roots),
                sample_mean_raw_grid=round(scale*sum(raw)/roots),
                sample_mean_bounded_grid=round(scale*sum(acc)/roots),grid=scale)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    opt=argparse.ArgumentParser()
    opt.add_argument("--roots",type=int,default=384)
    opt.add_argument("--repeats",type=int,default=4)
    opt.add_argument("--seed",type=int,default=9621)
    a=opt.parse_args()
    r=[run(a.seed+i,a.roots,a.repeats,2,4,t,4,b) for i,(t,b)
       in enumerate(((8,6),(16,3)))]
    print(json.dumps(dict(float_diagnostic_only=True,results=r),indent=2))
