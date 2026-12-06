#!/usr/bin/env python3
"""Exact controls for the initial-excess correction, not Wilson simulation."""
from fractions import Fraction as Q
from collections import Counter
import json

counts=Counter()
def ok(name, value):
    if not value: raise AssertionError(name)
    counts[name]+=1

def main():
    for p in (Q(0),Q(3,11),Q(1),Q(7),Q(4608)):
        k=p/2+1
        for A in (Q(1,1000),Q(1,2),Q(2)):
            for t in (Q(1,100),Q(1,2),Q(1),Q(7),Q(100)):
                h=A+p/(2*t)+k*k/(t*(k+A*t))
                hp=-p/(2*t*t)-k*k*(k+2*A*t)/(t*t*(k+A*t)**2)
                b=2*h-p/t
                ok('baseline_supersolution',hp+h*h-p*h/t>=A*A)
                ok('inverse_time_damping',b>=(p+2)/t)
                ok('positive_constant_damping',b>=2*A)
    for p in (0,1,4,12,4608):
        for s in (Q(1,8),Q(1),Q(2)):
            for ratio in (Q(1),Q(3,2),Q(2)):
                t=s*ratio
                u=(s/t)**(p+2); v=(s/t)**(p+1)
                jb=s*(1-v)/(p+1)
                ok('bernoulli_kernel_budget',0<=jb<=s/(p+1))
                for r0 in (Q(0),Q(1,2),Q(3)):
                    den=1+r0*jb
                    r=r0*u/den
                    rp=r0*(-(p+2)*u/t)/den-r0*r0*u*u/(den*den)
                    ok('bernoulli_equation',rp==-(p+2)*r/t-r*r)
                    ok('log_correction_argument',1+r0*jb<=1+r0*s/(p+1))
    for p in (Q(0),Q(3,11),Q(4608)):
        k=p/2+1
        ok('cutoff_time_slope',p/2+k==p+1)
    example=Q(2)*Q(2,5)+Q(1,10)+Q(4609)*Q(1,100000)
    ok('illustrative_budget_only',example==Q(94609,100000) and example<1)
    beta=Q(1,28); lam=1-14*beta; x2=8*beta*beta/(lam*lam)
    ok('true_small_beta_square',x2==Q(2,49))
    cosh_upper=1/(1-x2/2)
    ok('true_small_beta_rational_price',2/(1+cosh_upper)==Q(96,97))
    for m in range(1,9):
        a=Q(1,2**(4*m)); exp_j=Q(2**(3*m))
        d=2/(1+exp_j)
        ok('physical_rate_identity',d/a==2/(a+a*exp_j))
        ok('subcritical_band_contradiction_scale',d/a>=2**m)
        a=Q(1,2**(m*m)); exp_j=Q(2**(m*m+m))
        ok('critical_slope_not_bounded_excess',2/(a*(1+exp_j))<Q(2,2**m))
        for exp_c in (Q(1),Q(3),Q(7)):
            exp_j=exp_c/a
            ok('bounded_excess_pays_positive_rate',2/(a*(1+exp_j))>=2/(1+exp_c))
    result={'passed':sum(counts.values()),'counts':dict(counts),
            'illustrative_rate_budget_not_a_Wilson_estimate':str(example),
            'derived_small_beta_Wilson_price':{'beta':'1/28','d_lower':'96/97','analytic_input':'gauge_drift/PROOF.md section 1 and cosh(x)<=1/(1-x*x/2)'},
            'scope':'Exact rational controls of root integration lemma; no actual-source coefficients, Wilson chain, or continuum certification.'}
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
