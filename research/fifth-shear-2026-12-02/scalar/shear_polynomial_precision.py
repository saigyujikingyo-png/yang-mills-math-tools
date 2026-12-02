"""Rational, unrounded Chebyshev bounds and a precision schedule for a normalized spectral source."""
import argparse
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path


def polynomial_error(B,M,k):
    degree=120
    epsilon=F((2*B)**(degree+1),factorial(degree+1))/(1-F(2*B,degree+2))
    Z=sum((F(B**(2*j),4**j*factorial(j)*factorial(j+1)) for j in range(51)),F(0))
    first=F(B**102,4**51*factorial(51)*factorial(52))
    Z+=first/(1-F(B**2,4*52*53))
    assert (1+epsilon)*Z<M
    top=F(M+1,M-1);degree_now=1
    while degree_now<k:
        top=2*top*top-1;degree_now*=2
    assert degree_now==k and top>1
    N=153*(64+128); err=2048*N*(epsilon+1/(top*top))
    # Integer ceiling with a fixed denominator, without truncating the recurrence at any step.
    scale=10**18; upper=F(-((-err*scale).__floor__()),scale)
    strict_cap={14:F(5337,10**15),16:F(1872,10**14)}[B]
    assert 0<err<=upper<strict_cap
    return {'field_bound':B,'partition_cap':M,'chebyshev_degree':k,'moves':N,
            'error_upper_1e18_grid':str(upper),'strict_decimal_ceiling':str(strict_cap)}


def precision(ell,n,d,rho):
    if not 0<ell<=F(1,4) or n<1 or d<1 or d%2!=1 or rho<=0:raise ValueError('invalid spectral budget')
    L=F(4)**(n-1)*ell**n
    return {'normalized_Ln_floor':str(L),'mixed_or_cost_entry_error_at_most':str(rho*L/(3*(6*d+2)))}


def audit():
    file=Path(__file__).resolve().parents[1]/'math_tools/handoffs/2026-12-02/wilson-return-review/return-box.json'
    moments=json.loads(file.read_text())['moments'];x=F(1,32)
    for j,row in enumerate(moments,1):
        lo,hi=map(F,row['exact']);assert lo<=x**j<=hi
    checks=0
    for sites,weights in [((F(0),F(3,4)),(F(1,2),F(1,2))),
                          ((F(1,9),F(1,2),F(9,10)),(F(2,7),F(1,7),F(4,7)))]:
        mean=sum(p*t for t,p in zip(sites,weights)); var=sum(p*(t-mean)**2 for t,p in zip(sites,weights))
        fourth=sum(p*(t-mean)**4 for t,p in zip(sites,weights))
        for n in (1,2,7,24):
            L=sum(p*t**(2*n) for t,p in zip(sites,weights))-sum(p*t**n for t,p in zip(sites,weights))**2
            sharp=var*(fourth/var+3*var)**(n-1)
            assert L>=sharp>=4**(n-1)*var**n
            if sites[0]==0: assert L==sharp==4**(n-1)*var**n
            checks+=1
    return {'absolute_kernel_bounds':[polynomial_error(14,32768,2048),polynomial_error(16,131072,4096)],
            'single_atom_consistent_with_three_box_intervals':str(x),'its_L1':'0',
            'sharp_lower_norm_rational_checks':checks,
            'illustrative_precision_with_ell_1_32_n4_d3_rho_1_20':precision(F(1,32),4,3,F(1,20))}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ell',type=F);p.add_argument('--depth',type=int);p.add_argument('--refinement',type=int);p.add_argument('--relative',type=F)
    a=p.parse_args();args=[a.ell,a.depth,a.refinement,a.relative]
    if any(x is not None for x in args) and any(x is None for x in args):p.error('provide all four budget inputs')
    print(json.dumps(audit() if a.ell is None else precision(*args),indent=2))
