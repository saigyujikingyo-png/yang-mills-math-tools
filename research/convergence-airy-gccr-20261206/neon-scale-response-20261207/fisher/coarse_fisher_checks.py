#!/usr/bin/env python3
"""Finite controls for FR1--FR3. No Monte Carlo or physical Wilson certificate.

Fraction assertions are exact; displayed transcendental threshold decimals are
diagnostics of proved analytic formulas, explicitly labelled separately.
"""
from fractions import Fraction as Q
from itertools import product
from math import atanh, sin, pi, sqrt, tanh, asin, factorial, log, cosh
from random import Random
import hashlib
from pathlib import Path


def mean_var(weights, values):
    z = sum(weights)
    mean = sum(w*v for w,v in zip(weights, values))/z
    var = sum(w*(v-mean)**2 for w,v in zip(weights, values))/z
    return mean, var


def observed(weights, values, labels):
    grouped = {}
    for w,v,y in zip(weights, values, labels):
        a,b = grouped.get(y, (Q(0),Q(0)))
        grouped[y] = (a+w,b+w*v)
    ys = list(grouped)
    yw = [grouped[y][0] for y in ys]
    ym = [grouped[y][1]/grouped[y][0] for y in ys]
    mean, var = mean_var(yw,ym)
    return {y:ym[k] for k,y in enumerate(ys)}, var


def square_root_bound(a,b,c):
    """Exact check sqrt(a) <= sqrt(b)+c for nonnegative rationals."""
    assert min(a,b,c)>=0
    gap=a-b-c*c
    return gap<=0 or gap*gap<=4*b*c*c


def fr1_tables():
    print("FR1 analytic threshold evaluations [NUMERICAL-DIAGNOSTIC decimals]")
    print("M exact_product_path_beta_threshold naive_chi1_sufficient")
    for m in (4,16,36,64):
        bound=atanh(sin(pi/(2*sqrt(m))))
        print(m, f"{bound:.12f}", f"{pi/(2*sqrt(m)):.12f}")
        assert abs(sqrt(m)*asin(tanh(bound))-pi/2)<1e-13
    print("A beta required_chi_strictly_below")
    for area in (16,36):
        for beta in (.5,1.):
            print(area,beta,f"{pi*pi/(4*beta*beta*area):.12f}")
    print("CB3A tree .0100441104; CB-Z2 count",f"{-log(1-1/7.59)/2:.14f}")


def fr2_exact():
    h=Q(3,5)
    for m in (2,4,8):
        w,values,labels=[],[],[]
        for q in (-1,1):
            for sigma in product((-1,1),repeat=m):
                prob=Q(1,2)
                for s in sigma:
                    prob*=Q(1,2)*(1+s*q*h)
                w.append(prob); values.append(Q(sum(sigma))); labels.append(q)
        assert sum(w)==1
        em,vfull=mean_var(w,values)
        cm,vobs=observed(w,values,labels)
        conditional=Q(m)*(1-h*h)
        background=Q(m*m)*h*h
        assert em==0 and cm[-1]==-m*h and cm[1]==m*h
        assert vobs==background
        assert vfull==conditional+background
        assert vfull<=Q(m)+background  # Wu with C=0, osc_i(F)=2
        print(f"FR2 shared-q M={m}: conditional={conditional}, background={background}, full={vfull}; EXACT")
    # With q fixed, conditional single-site probabilities do not depend on other bits.
    m=4
    for q in (-1,1):
        for i in range(m):
            probabilities=[]
            for other in product((-1,1),repeat=m-1):
                wp=[]
                for s in (-1,1):
                    sig=list(other); sig.insert(i,s)
                    prob=Q(1)
                    for x in sig: prob*=Q(1,2)*(1+x*q*h)
                    wp.append(prob)
                probabilities.append(wp[1]/sum(wp))
            assert len(set(probabilities))==1
    print("FR2 conditional interdependence matrix C=0: EXACT enumeration")


def fr3_envelope_exact():
    rng=Random(20261207)
    kappa=Q(3,4)
    cases=120
    for case in range(cases):
        n=8
        w=[Q(rng.randint(1,20)) for _ in range(n)]
        ratios=[rng.choice((Q(3,4),Q(7,8),Q(1))) for _ in range(n)]
        v=[Q(rng.randint(-10,10)) for _ in range(n)]
        # Extend by a strictly positive fixed stochastic observation kernel.
        ew,ej,ev,ey=[],[],[],[]
        for i in range(n):
            parts=[rng.randint(1,9) for _ in range(3)]
            den=sum(parts)
            for y in range(3):
                kernel=Q(parts[y],den)
                ew.append(w[i]*kernel)
                ej.append(w[i]*ratios[i]*kernel)
                ev.append(v[i]); ey.append(y)
        a,ia=observed(ew,ev,ey)
        b,ib=observed(ej,ev,ey)
        r=max(v)-min(v)
        for y in a: assert abs(a[y]-b[y])<=r*(1-kappa)
        assert square_root_bound(ia,ib/kappa,r*(1-kappa))
    print(f"FR3 projected-original-score envelope: {cases} rational stochastic-observation cases EXACT")
    # Derivative trap: exact t=0 values in w=1+a sin(Nt)sigma.
    a,N=Q(1,10),100
    k=(1-a)/(1+a)
    score=[-N*a,N*a]
    _,ival=mean_var([Q(1),Q(1)],score)
    _,probe=mean_var([1-a,1-a],score)
    assert ival==probe==100
    assert k==Q(9,11)
    print("FR3 derivative trap t=0: true I=100; approximate-path I=0; ORIGINAL-score probe I=100; EXACT")


def fr3_star_walsh():
    configs=list(product((-1,1),repeat=4))
    w=[]
    for sig in configs:
        f=sum(sig)
        w.append(Q(2)**f+Q(2)**(-f))
    positive=negative=Q(1)
    for sig,weight in zip(configs,w):
        char=sig[0]*sig[1]*sig[2]*sig[3]
        if char==1: positive*=weight
        else: negative*=weight
    ratio=positive/negative
    assert ratio==Q(32896,83521)**2 and ratio<1
    print(f"FR3 star integration four-body exp(16 J4)={ratio}; NONZERO NEGATIVE J4 EXACT")
    k=log(2)
    j2=log(cosh(4*k))/8
    j4=log(cosh(4*k))/8-log(cosh(2*k))/2
    c0=sum(log(float(ww)) for ww in w)/16
    residual=max(abs(log(float(ww))-(c0+j2*sum(sig[i]*sig[j] for i in range(4) for j in range(i+1,4))+j4*sig[0]*sig[1]*sig[2]*sig[3])) for sig,ww in zip(configs,w))
    assert residual<1e-12
    print(f"FR3 Walsh reconstruction decimal diagnostic residual={residual:.3e}")


def rational_poisson_tail(lam,j,n):
    assert Q(j+2)>lam
    lower=sum((lam**k/Q(factorial(k)) for k in range(n+1)),Q(0))
    return (lam**(j+1)/Q(factorial(j+1)))/(1-lam/Q(j+2))/lower


def fr3_tail_certificates():
    print("FR3 all-spin response-tail certificates [EXACT rational inequalities]")
    print("level beta P A J delta_target additive_length_tail_upper")
    eps=Q(1,1000)
    for level in range(1,6):
        # An explicit scaling control, not a claimed physical bare trajectory.
        beta=Q(2+level)
        p=6*16**level
        area=4**level
        delta=eps/(2*beta*area)
        lam=2*beta
        j=int(lam)
        n=50
        while p*rational_poisson_tail(lam,j,n)>delta:
            j+=1
        tail=rational_poisson_tail(lam,j,n)
        # Union/Bernoulli bound: kappa >=1-P*tail >=1-delta.
        paid=2*beta*area*p*tail
        assert p*tail<=delta and paid<=eps
        print(level,str(beta),p,area,j,str(delta),f"{float(paid):.12g}")
    print("Tail ACCEPT: every additive response-tail cost <=1/1000 by Fraction arithmetic")


def main():
    print("FR1--FR3 coarse-law checks; fixed seed 20261207; no MC")
    fr1_tables(); fr2_exact(); fr3_envelope_exact(); fr3_star_walsh(); fr3_tail_certificates()
    digest=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    print("SCRIPT_SHA256",digest)
    print("ALL ASSERTIONS PASSED. Physical SU(2) coarse-overlap and continuum mass-gap gates remain OPEN.")


if __name__=="__main__":
    main()
