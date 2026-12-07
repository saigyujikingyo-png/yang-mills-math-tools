#!/usr/bin/env python3
"""TR1--TR3 exact rational certificates and separate quadrature diagnostics.

No MCMC, Lean replay, interval eigensolver, or Wilson-distribution certification.
"""
from fractions import Fraction as F
from math import isqrt, pi, sqrt, exp
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent

def exp_negative_bounds(x):
    x = F(x)
    assert x >= 0
    if x > 64:
        return F(0), exp_negative_bounds(F(64))[1]
    n = max(100, int(x) + 100)
    term = total = F(1)
    for k in range(1, n+1):
        term *= x / k
        total += term
    nxt = term * x / (n+1)
    tail = nxt / (1-x/F(n+2))
    return 1/(total+tail), 1/total

def bracket_sqrt(x, scale=10**10):
    assert x >= 0
    k = isqrt((x.numerator * scale * scale) // x.denominator)
    lo, hi = F(k,scale), F(k+1,scale)
    assert lo*lo <= x <= hi*hi
    return lo,hi

def correction(gaps):
    gaps = tuple(map(F,gaps))
    a = min(gaps)
    assert a > 0
    t1 = sum(1/x for x in gaps)
    t2 = sum(1/x**2 for x in gaps)
    e8 = exp_negative_bounds(a/8)[1]
    e4 = exp_negative_bounds(a/4)[1]
    lo = 1+t1/4-F(8,5)*(1+1/a)*e8
    hi = 1+t1/4+F(3,4)*(t1*t1+2*t2)+8*e4
    assert 0 < lo <= hi
    return lo,hi

def product(xs):
    out=F(1)
    for x in xs: out *= x
    return out

def ratio_certificate(gaps0,gaps1):
    l0,u0=correction(gaps0)
    l1,u1=correction(gaps1)
    detratio=product(gaps0)/product(gaps1)
    lower_sq=detratio*(l1/u0)**2
    upper_sq=detratio*(u1/l0)**2
    lower=bracket_sqrt(lower_sq)[0]
    upper=bracket_sqrt(upper_sq)[1]
    return dict(lower=str(lower),upper=str(upper),
                decimal_lower=float(lower),decimal_upper=float(upper),
                exact_acceptance="rational square inequalities",
                L0=str(l0),U0=str(u0),L1=str(l1),U1=str(u1))

def eigenvalues(diag):
    x,y,z=map(F,diag)
    return sorted((x+y+z,x-y-z,-x+y-z,-x-y+z))

def finite_wall_certificate(beta):
    beta=F(beta)
    reg=[beta,beta,2*beta]
    l,u=correction(reg)
    e=exp_negative_bounds(beta/2)[1]
    # r2/r3 leading factor sqrt(2*pi*beta/3), with rational pi enclosures.
    lower_sq=F(2,3)*F(333,106)*beta*((1-2*e)/u)**2
    upper_sq=F(2,3)*F(355,113)*beta/l**2
    lower=bracket_sqrt(lower_sq)[0]
    upper=bracket_sqrt(upper_sq)[1]
    return dict(beta=str(beta),lower=str(lower),upper=str(upper),
                decimal_lower=float(lower),decimal_upper=float(upper),
                exact_acceptance="rational squares; 333/106 < pi < 355/113")

def quaternion_check(diag, t):
    t=list(map(F,t)); r2=sum(x*x for x in t)
    q=[(1-r2)/(1+r2)]+[2*x/(1+r2) for x in t]
    assert sum(x*x for x in q)==1
    q0,q1,q2,q3=q
    rdiag=[q0*q0+q1*q1-q2*q2-q3*q3,
           q0*q0-q1*q1+q2*q2-q3*q3,
           q0*q0-q1*q1-q2*q2+q3*q3]
    x,y,z=map(F,diag)
    lam=[x+y+z,x-y-z,-x+y-z,-x-y+z]
    assert sum(a*b for a,b in zip(diag,rdiag))==sum(a*b*b for a,b in zip(lam,q))

def psi_quad(alphas):
    # Exact 1D representation, ordinary floating adaptive quadrature as DIAGNOSTIC.
    from scipy.integrate import quad
    from scipy.special import i0e
    a,b,c,d=map(float,alphas)
    def f(s):
        return exp(-s*min(a,b)-(1-s)*min(c,d))*i0e(s*abs(a-b)/2)*i0e((1-s)*abs(c-d)/2)
    ans,err=quad(f,0,1,epsabs=1e-13,epsrel=1e-12,limit=400)
    return ans,err

def main():
    tensors={"TR1_M0":[F(-1),F(-1,2),F(0)],
             "TR1_M1":[F(-1),F(-1),F(1,2)],
             "TR2_regular":[F(-1,2),F(-1,2),F(0)],
             "TR2_wall":[F(-1),F(-1,2),F(1,2)]}
    exact_count=0
    for diag in tensors.values():
        assert all(abs(x)<=1 for x in diag)
        assert sum(eigenvalues(diag))==0
        for t in [(0,0,0),(1,2,3),(2,-3,1),(F(1,3),F(-2,5),F(7,11))]:
            quaternion_check(diag,t); exact_count+=1
    same_min={str(b):ratio_certificate([F(b),F(2*b),F(3*b)],[F(b),F(b),F(4*b)]) for b in [64,256]}
    regular_filters=[]
    for a,epsilon in [(F(64),F(3,1000)),(F(256),F(1,5000))]:
        lower_error=F(8,5)*(1+1/a)*exp_negative_bounds(a/8)[1]
        upper_error=F(45,4)/(a*a)+8*exp_negative_bounds(a/4)[1]
        assert lower_error < epsilon and upper_error < epsilon
        regular_filters.append(dict(minimum_gap=str(a),epsilon=str(epsilon),
                                    lower_error_bound=str(lower_error),upper_error_bound=str(upper_error),
                                    status="EXACT_RATIONAL_CERTIFICATE"))
    wall=[finite_wall_certificate(b) for b in [64,256,65536]]
    rare=[]
    for entry in wall:
        beta=F(entry['beta']); k=round(float(beta)**F(1,4))
        if F(k)**4!=beta: continue
        p=1/F(k)
        lo,hi=F(entry['lower']),F(entry['upper'])
        postlo=p*lo/(1-p+p*lo)
        posthi=p*hi/(1-p+p*hi)
        rare.append(dict(beta=str(beta),reference_probability=str(p),
                         tilted_lower=str(postlo),tilted_upper=str(posthi),
                         tilted_decimal_lower=float(postlo),tilted_decimal_upper=float(posthi),
                         status="EXACT_REFERENCE_CONTROL_NOT_WILSON_OUTER_LAW"))
    diag=[]
    for beta in [8,64,256]:
        p0,e0=psi_quad([0,beta,2*beta,3*beta])
        p1,e1=psi_quad([0,beta,beta,4*beta])
        pr,er=psi_quad([0,beta,beta,2*beta])
        pw,ew=psi_quad([0,0,beta,3*beta])
        ratio=p1/p0
        if str(beta) in same_min:
            assert same_min[str(beta)]['decimal_lower'] < ratio < same_min[str(beta)]['decimal_upper']
        diag.append(dict(beta=beta,same_min_ratio=ratio,wall_regular_ratio=pw/pr,
                         quadrature_reported_errors=[e0,e1,er,ew],
                         status="FLOATING_QUADRATURE_DIAGNOSTIC_NOT_CERTIFICATE"))
    # Scalar accounting fixture: exact point masses, unequal class masses.
    z0,z1=F(2),F(3); h0,h1=F(5),F(7); r0,r1=F(9,10),F(11,10)
    a0,a1=z0*h0*r0,z1*h1*r1
    assert a1/a0==(z1/z0)*(h1/h0)*(r1/r0)
    fixture=dict(reference_class_ratio=str(z1/z0),proxy_ratio=str(h1/h0),
                 residual_ratio=str(r1/r0),actual_ratio=str(a1/a0),
                 status="EXACT_ACCOUNTING_FIXTURE_NOT_WILSON_DYNAMICS")
    out=dict(base_commit="cd345b45b030d20de2c8f64762bc9dc0a29a729c",
             exact_quaternion_identity_checks=exact_count,
             eigenvalues={k:list(map(str,eigenvalues(v))) for k,v in tensors.items()},
             same_minimum_ratio_certificates=same_min,
             uniform_regular_filter_certificates=regular_filters,
             wall_ratio_certificates=wall,
             rare_wall_controls=rare,reference_class_scalar_fixture=fixture,
             diagnostics=diag,
             scope="finite conditional SO3 integral and labeled reference controls only")
    (ROOT/'CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Exact quaternion identity checks:',exact_count)
    for beta,row in same_min.items():
        print('CERT same-min beta',beta,'ratio in',row['lower'],row['upper'])
    for row in wall: print('CERT wall beta',row['beta'],'ratio in',row['lower'],row['upper'])
    for row in rare: print('CERT rare-wall reference',row['reference_probability'],'tilted in',row['tilted_decimal_lower'],row['tilted_decimal_upper'])
    for row in diag: print('DIAGNOSTIC',row)
    print('No Wilson outer-law probability, continuum bound, MCMC, or Lean replay claimed.')

if __name__=='__main__': main()
