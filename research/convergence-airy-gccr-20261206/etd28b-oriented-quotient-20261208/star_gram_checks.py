#!/usr/bin/env python3
"""ETD28: exact quaternion controls and floating integrated-star diagnostics.

No Wilson Gibbs draws, no interval certificate. The exact tests use Fraction;
the continuous integrals use SciPy QUADPACK and exponentially scaled Bessel I.
"""
from fractions import Fraction as F
from itertools import permutations
import json
import math
import random
import numpy as np
from scipy.integrate import quad
from scipy.special import ive


def qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0*b0-a1*b1-a2*b2-a3*b3,
            a0*b1+a1*b0+a2*b3-a3*b2,
            a0*b2-a1*b3+a2*b0+a3*b1,
            a0*b3+a1*b2-a2*b1+a3*b0)


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def det4(cols):
    total = F(0)
    for p in permutations(range(4)):
        inversions = sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4))
        term = F((-1)**inversions)
        for row in range(4):
            term *= cols[p[row]][row]
        total += term
    return total


def rational_unit(rng):
    t = [F(rng.randrange(-7, 8), rng.randrange(1, 8)) for _ in range(3)]
    n = sum(x*x for x in t)
    return ((1-n)/(1+n), *(2*x/(1+n) for x in t))


def loop_word(v):
    a, b, c, d = v
    return qmul(qmul(qmul(a, conj(b)), c), conj(d))[0]


def log_f0(h):
    if h < 1e-5:
        return math.log1p(h*h/8+h**4/192+h**6/9216)
    return math.log(2*ive(1, h)/h) + h


def f0_scaled(h):
    return 1.0 if h == 0 else 2*ive(1, h)/h


def exact_orientation():
    rng = random.Random(20261208)
    n = 240
    for _ in range(n):
        v = [rational_unit(rng) for _ in range(4)]
        a, b, c, d = v
        rhs = dot(a,b)*dot(c,d)-dot(a,c)*dot(b,d)+dot(a,d)*dot(b,c)-det4(v)
        assert loop_word(v) == rhs
        reflected = [conj(x) for x in v]
        assert det4(reflected) == -det4(v)
        for i in range(4):
            for j in range(4):
                assert dot(v[i],v[j]) == dot(reflected[i],reflected[j])
        left, right = rational_unit(rng), rational_unit(rng)
        moved = [qmul(qmul(left, x), conj(right)) for x in v]
        assert loop_word(moved) == loop_word(v)
        assert det4(moved) == det4(v)
    basis = [tuple(F(int(i==j)) for i in range(4)) for j in range(4)]
    assert loop_word(basis) == -1
    assert loop_word([conj(x) for x in basis]) == 1
    # The reflected representatives have identical Gram matrices but differ
    # on a gauge-invariant four-path Wilson word.
    return {"rational_quadruples": n, "basis_loop_values": [-1, 1],
            "status": "EXACT_FINITE_ALGEBRA"}


def flat_swap():
    rows=[]
    asymptotic=(6/5)**1.5/(2*math.sqrt(math.pi))
    for beta in [1,4,16,64,256,1024,4096]:
        den=log_f0(6*beta)
        def integrand(th):
            h=beta*math.sqrt(26+10*math.cos(th))
            return 2/math.pi * math.sin(th)**2 * math.exp(2*(log_f0(h)-den))
        val,err=quad(integrand,0,math.pi,epsabs=2e-13,epsrel=2e-11,limit=250)
        # Independent change of variable t=sqrt(beta)*theta prevents a narrow
        # peak near zero from being missed at the largest beta.
        val2,err2=quad(lambda t:integrand(t/math.sqrt(beta))/math.sqrt(beta),
                       0, min(math.pi*math.sqrt(beta), 24),
                       epsabs=2e-13,epsrel=2e-11,limit=250)
        assert abs(val-val2)<5e-12
        assert 0<val<1
        t=5*beta/36
        # Elementary finite-beta bound from A(h)>=1/12 for h>=1.
        bound=f0_scaled(t)
        assert val<=bound+2e-12
        rows.append({"beta":beta,"swap_ratio_haar_mean":val,
                     "scaled_by_beta_3_over_2":val*beta**1.5,
                     "quadrature_reported_error":max(err,err2),
                     "elementary_upper_bound":bound})
    assert abs(rows[-1]["scaled_by_beta_3_over_2"]/asymptotic-1)<0.001
    # U(1) control uses the exact circle one-link integral I0, not SU2 F0.
    circle=[]
    for beta in [1,16,256,4096]:
        logden=math.log(ive(0,6*beta))+6*beta
        def fun(th):
            h=beta*math.sqrt(26+10*math.cos(th))
            return math.exp(2*(math.log(ive(0,h))+h-logden))/math.pi
        val,err=quad(lambda t:fun(t/math.sqrt(beta))/math.sqrt(beta),
                     0,min(math.pi*math.sqrt(beta),24),epsabs=2e-12,limit=200)
        circle.append({"beta":beta,"swap_ratio_haar_mean":val,
                       "scaled_by_sqrt_beta":val*math.sqrt(beta)})
    return {"su2":rows,"su2_asymptotic_constant":asymptotic,
            "u1":circle,"u1_asymptotic_constant":math.sqrt(6/5)/(2*math.sqrt(math.pi)),
            "status":"NUMERICAL_DIAGNOSTIC"}


def relative_gram():
    rng=np.random.default_rng(20261208)
    tests=0
    for case in range(200):
        beta=10**rng.uniform(-2,3)
        lam=beta*rng.random()
        gamma=np.array([beta,beta,lam,lam,lam,lam])
        L=float(gamma.sum())
        v=rng.normal(size=(3,6,4))
        if case%2==0:
            v=v*0.05+np.array([1,0,0,0])
        v/=np.linalg.norm(v,axis=2)[:,:,None]
        h0=np.linalg.norm((v*gamma[None,:,None]).sum(axis=1),axis=1)
        Q0=(L*L-h0*h0)/2
        psi0=np.array([log_f0(L)-log_f0(float(h)) for h in h0])
        for _ in range(12):
            p=np.stack([rng.permutation(3) for _ in range(6)],axis=1)
            w=np.stack([v[p[:,j],j,:] for j in range(6)],axis=1)
            h1=np.linalg.norm((w*gamma[None,:,None]).sum(axis=1),axis=1)
            Q1=(L*L-h1*h1)/2
            psi1=np.array([log_f0(L)-log_f0(float(h)) for h in h1])
            hmin=np.minimum(h0,h1)
            coeff=np.minimum(.25,1/np.maximum(hmin,1e-300))
            budget=float(np.dot(coeff,np.abs(Q1-Q0)))
            observed=abs(float((psi1-psi0).sum()))
            assert observed<=budget+5e-9
            tests+=1
    return {"legal_path_color_permutations":tests,"status":"NUMERICAL_DIAGNOSTIC"}


def haar_integral_checks():
    # A separate continuous S3 integral checks the Bessel factor at points
    # used in the swap obstruction, after removing e^h to prevent overflow.
    errors=[]
    for h in [.01,.25,1,4,16,64,256,1024]:
        val,err=quad(lambda th:2/math.pi*math.sin(th)**2*math.exp(h*(math.cos(th)-1)),
                     0,math.pi,epsabs=2e-14,epsrel=2e-11,limit=200)
        exact=f0_scaled(h)
        assert abs(val-exact)<3e-13
        errors.append(abs(val-exact))
    return {"integrals":len(errors),"max_absolute_scaled_error":max(errors),
            "status":"NUMERICAL_DIAGNOSTIC"}


if __name__ == "__main__":
    report={"orientation":exact_orientation(),"integrated_star_swap":flat_swap(),
            "relative_gram":relative_gram(),"haar_integral":haar_integral_checks(),
            "wilson_sampling":False,"interval_arithmetic":False,"lean":False}
    print(json.dumps(report,indent=2))
    print("ALL STAR-GRAM CHECKS PASS")
