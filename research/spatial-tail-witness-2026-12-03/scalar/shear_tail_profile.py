"""Simultaneous closed-window bounds from one paid holdout row; no new chain statistics."""
import argparse
from fractions import Fraction as F
import json
from math import comb
from pathlib import Path

from sympy import Poly, QQ, symbols

from .shear_tail_benchmark import B, K, STAGE


def bernstein_min(poly):
    degree=poly.degree()
    return min(sum(F(comb(k,j),comb(degree,j))*F(poly.nth(j)) for j in range(k+1))
               for k in range(degree+1))


def profile(path):
    data=json.loads(path.read_text())
    base=data['benchmark']
    a=F(base['tangent'])
    moments=[list(map(F,v)) for v in base['normalized_old_moments']]
    ell=moments[0][0]; third=moments[2][1]
    selected=next(r for r in data['rows'] if r['name']=='quadratic_2')
    raw=F(selected['paid_endpoint']); norm=F(data['norm_bounds'][1])
    gain=raw/norm
    cost=B**2/(2*a)
    assert cost>=1-B
    numerator=third-3*a*a*ell+2*a**3-gain
    # The residualized quartic is (x-a)^2 times an increasing nonnegative function on [0,1].
    assert 1+4*a/B-4*a/B**2>0
    def quartic(x):
        return x*(x-a)**2*(1+4*a/B-(2*a/B**2)*x)
    for x in (F(0),a,F(1,2),B,F(1)):
        assert quartic(x)==K(x,a)-(x-a)**2*(x-B)**2/cost
    lower,upper=F(37,50),B
    epsilon=F(1,10**6)
    t=symbols('t')
    x=Poly(lower+(upper-lower)*t,t,domain=QQ)
    d=quartic(x); pnum=d*epsilon+numerator
    rem=d-pnum; node=ell*d-x*pnum
    m2num=x**2*pnum*rem+node**2
    m3num=x**3*pnum*rem**2+node**3
    constraints={'denominator':d,'positive_slow_mass':pnum,'positive_bulk_mass':rem,
                 'bulk_node_positive':node,'bulk_node_below_window':x*rem-node,
                 'second_above_lower':m2num-moments[1][0]*d*rem,
                 'second_below_upper':moments[1][1]*d*rem-m2num,
                 'third_below_upper':third*d*rem**2-m3num}
    certificates={k:{'degree':int(v.degree()),'bernstein_minimum':str(bernstein_min(v))} for k,v in constraints.items()}
    assert all(F(v['bernstein_minimum'])>0 for v in certificates.values())
    rows=[]
    for v in (F(37,50),F(3,4),F(39,50),F(79,100),B):
        cap=numerator/quartic(v); p=cap+epsilon
        node_value=(ell-p*v)/(1-p)
        assert feasible(moments,p,node_value,v)
        # Old optimum at each displayed threshold; verify the second moment does not obstruct it.
        lo,hi=p,ell/v
        for _ in range(70):
            mid=(lo+hi)/2; z=(ell-mid*v)/(1-mid)
            if mid*v**3+(1-mid)*z**3<=third: lo=mid
            else: hi=mid
        assert feasible(moments,lo,(ell-lo*v)/(1-lo),v)
        rows.append({'threshold':str(v),'new_upper':str(cap),'new_upper_decimal':float(cap),
                     'old_optimum_range':[str(lo),str(hi)],'old_optimum_decimal':float(hi)})
    return {'certified_from_single_previous_row':selected['name'],'absolute_signed_deduction_lower':str(raw),
            'relative_annihilator_norm_squared_lower':str(cost*gain),'relative_annihilator_norm_squared_decimal':float(cost*gain),
            'uniform_threshold_interval':[str(lower),str(upper)],'uniform_absolute_improvement':str(epsilon),
            'bernstein_proofs':certificates,'windows':rows}


def feasible(moments,p,node,edge):
    return 0<p<1 and 0<node<edge and all(lo<=p*edge**j+(1-p)*node**j<=hi
                                         for j,(lo,hi) in enumerate(moments,1))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--validation',type=Path,default=STAGE/'validation.json')
    print(json.dumps(profile(p.parse_args().validation),indent=2))
