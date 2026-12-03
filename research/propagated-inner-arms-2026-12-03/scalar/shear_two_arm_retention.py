"""Certified posterior variance retained by two independent Wilson column arms."""

import json
from fractions import Fraction as F
from itertools import product
from math import comb, exp, lcm, log
from pathlib import Path
from statistics import mean, stdev

import sympy as sp
from scipy.stats import t as student

from .shear_column_field import UNIT, ceildiv, haar


ROOT = Path(__file__).resolve().parents[1]
DEGREES = (2, 2, 3)
INDICES = tuple(product(*(range(n + 1) for n in DEGREES)))
STEPS = (1, 2, 3, 4, 6, 8, 16)
LOWER = {
    '2.299188': ('.01167', '.26671', '.28596', '.50024', '.67748', '.80023', '.97567'),
    '2.510363': ('.00674', '.19501', '.20854', '.38525', '.54365', '.67093', '.92532'),
}
ASYMMETRIC = {
    '2.299188': [('3.751905', '.040894'), ('1.420154', '.461543'), ('1.341993', '.526524')],
    '2.510363': [('.232513', '33.219688'), ('1.688386', '.301520'), ('1.637389', '.325941')],
}


def arm_bounds(beta, steps):
    """Both endpoints of the design bound H=(1+u)/(1-u), rounded out."""
    low, high = (F(z, UNIT) for z in haar(4 * beta**2))
    exp_term = exp_sum = F(1)
    for j in range(1, 60):
        exp_term *= 2 * beta / j
        exp_sum += exp_term
    assert 2 * beta / 60 < F(1, 2)
    result = []
    for z, exp_value in ((low, exp_sum), (high, exp_sum + exp_term)):
        u = ((z - 1) / (z + 1)) ** (steps // 2)
        if steps % 2:
            u *= (exp_value - 1) / (exp_value + 1)
        result.append((1 + u) / (1 - u))
    scale = 10**13
    end = result[1]*scale
    return F(int(result[0]*scale), scale), F(ceildiv(end.numerator,end.denominator), scale)


def retained(H, x, y, t):
    R = H**2
    D0, D1 = (1+x)*(1+y), (1+R*x)*(1+R*y)
    return (1/D1 + t/D0) * (1/(1+t) + (x+y)*R/(1+t*R) + x*y*R**2/(1+t*R**2))


def bernstein_weights(H, lower):
    """Compactify three positive odds, clear the common positive denominator."""
    x, y, t = sp.symbols('x y t')
    R = H**2
    D0, D1 = (1+x)*(1+y), (1+R*x)*(1+R*y)
    factors = [1+t*R**i for i in range(3)]
    weights = [1, x+y, x*y]
    numerator = (D0+t*D1)*sum(weights[i]*R**i*factors[(i+1)%3]*factors[(i+2)%3]
                                for i in range(3)) - lower*D0*D1*sp.prod(factors)
    poly = sp.Poly(numerator, x, y, t)
    assert poly.degree_list() == DEGREES
    coeff = {idx: F(poly.coeff_monomial(idx)) /
             (H**(idx[0]+idx[1])*R**idx[2]*comb(2,idx[0])*comb(2,idx[1])*comb(3,idx[2]))
             for idx in INDICES}
    den = lcm(*(c.denominator for c in coeff.values()))
    return {idx: int(c*den) for idx, c in coeff.items()}


def split(weights, axis):
    left, right = {}, {}
    degree = DEGREES[axis]
    for idx in INDICES:
        if idx[axis]:
            continue
        def index(i):
            return idx[:axis] + (i,) + idx[axis+1:]
        row = [weights[index(i)] for i in range(degree+1)]
        for k in range(degree+1):
            # All coefficients of either half have common scale 2**degree.
            left[index(k)] = row[0] << (degree-k)
            right[index(degree-k)] = row[-1] << (degree-k)
            row = [a+b for a,b in zip(row,row[1:])]
    return left,right


def certify(H, lower):
    stack = [(bernstein_weights(H, lower),0)]
    leaves = deepest = 0
    while stack:
        coefs, depth = stack.pop()
        if min(coefs.values()) >= 0:
            leaves += 1
            deepest = max(deepest, depth)
        else:
            if depth >= 60:
                raise ValueError(f'uncertified box at depth {depth}')
            for half in split(coefs, depth%3):
                stack.append((half, depth+1))
    return leaves,deepest


def verify_closed_form():
    """Symbolically check the square completion below the symmetry threshold."""
    a, b, u = sp.symbols('a b u')
    H = (1+u)/(1-u)
    x = (1+a)/(H*(1-a))
    t = (1+b)/(H**2*(1-b))
    r = u**2
    C = 1-r*a*a
    den = (1+r)*C**2*((1+r)**2-4*b**2*r)
    numerator = ((1-b*b)*(a*a*C*(1+r)**2 + 2*a*b*u*(1+r)*(1-a*a))
                 + b*b*(1-r)*C**2)
    difference = retained(H, x, x, t) - (1-r)/(1+r)
    assert sp.cancel(sp.together(difference*den - 2*r*(1-r)*numerator)) == 0
    assert sp.expand((1-a*a/2)**3-(1-a*a)**2-a*a*(4-2*a*a-a**4)/8) == 0


def round_up(x, digits=12):
    return ceildiv(x.numerator*10**digits, x.denominator)/10**digits


def round_down(x, digits=12):
    return (x.numerator*10**digits//x.denominator)/10**digits


def wall_screen():
    """The same 0.015 seam events already charged for the two time vacua."""
    handoffs = ROOT/'math_tools/handoffs'
    volume = json.loads((handoffs/'2026-12-02/joint515-volume/volume.json').read_text())
    wall = json.loads((handoffs/'2026-12-03/common-k2/wall-input.json').read_text())
    small = json.loads((ROOT/'math_tools/frontier_2026/midpoint-purity-seam.json').read_text())
    large = json.loads((ROOT/'scalar/mixed_paired_expansion_data/sewn.json').read_text())
    assert large['L']==large['T']==6 and large['projected'] is False
    assert F(str(large['beta']))==F(wall['beta'])
    beta = F(wall['beta'])
    kappa = F(wall['kappa'])
    assert wall['d']==1 and kappa==F(1,4)
    Zlo,_ = haar(4*beta**2)
    gamma_hi = F(4*UNIT,UNIT+Zlo)
    _,H = arm_bounds(beta,4)
    retention = 2*H/(1+H**2)
    assert ((H-1)/(H+1))**2 <= F(1,2)
    boxes = {}
    for row, raw, key in zip(volume['purity'],(small,large),('log_estimate','log_ratio'),strict=True):
        side = str(row['side'])
        n = row['thermal_steps']
        assert (side,n) in [('4',8),('6',6)]
        baseline = wall['boxes'][side]
        assert baseline['inherited_risks']['purity']==.015
        endpoints = row['endpoints']['0.015']
        p = F(endpoints['purity_lower'])
        y = F(endpoints['source_upper'])
        model = exp(raw[key]-student.isf(.015,15)*raw['se_working'])
        assert 0 <= model-float(p) < 1.01e-9
        def doublet(z):
            return (1+2*z**2)/(1+2*z)**2
        assert doublet(y**n)<p and p>F(1,2)
        cap = gamma_hi*y*y
        # gamma_d = d*gamma_1. From here onward this upper bound decreases.
        tail_start = 1
        while not ((tail_start+1)*y**2 <= tail_start
                   and tail_start*gamma_hi*y**(2*tail_start)<kappa):
            tail_start += 1
        assert tail_start == {4:6,6:1}[int(side)]
        tail_cap = tail_start*gamma_hi*y**(2*tail_start)
        f_upper = F(baseline['f_upper'])
        w_low,w_high = map(F,baseline['w'])
        assert w_low>0
        # Positive margin: use F; negative margin: use W and preserve the sign.
        margin = min((cap-kappa)*w_high,(gamma_hi-kappa/y**2)*f_upper) if cap>=kappa else (cap-kappa)*w_low
        critical_purity = doublet((kappa/gamma_hi)**(n//2))
        boxes[side]=dict(source_upper=str(y),purity_lower=str(p),
                         critical_purity_upper=round_up(critical_purity),
                         descriptive_one_sided_p=float(student.sf((raw[key]-log(float(critical_purity)))/raw['se_working'],15)),
                         wall_ratio_upper=round_up(cap),relative_margin_upper=round_up(cap-kappa),
                         excluded_for_all_d_from=tail_start,tail_ratio_upper=round_up(tail_cap),
                         absolute_margin_upper=round_up(margin,48 if margin<0 else 12),
                         tube_only_wall_upper=round_up(F(baseline['tube4_upper'])/retention),
                         smoothed_norm_upper=baseline['f_upper'])
    assert boxes['6']['wall_ratio_upper'] < .25 < boxes['4']['wall_ratio_upper']
    return boxes


def stage265():
    folder = Path(__file__).resolve().parent
    old,extra = (json.loads((folder/f'mixed_paired_spatial_resumed_{s}.json').read_text())
                 for s in ('discrimination','remainder'))
    costs = []
    for i,(base,rem) in enumerate(zip(old['roots'],extra['roots'],strict=True)):
        assert base['root']==rem['root']==i and base['rank']==rem['rank']
        first,second = (v['fine']['full']['coupled_weight_2'] for v in (base,rem))
        costs.append(mean(first['linear'])+mean(second['residual_upper']))
    assert len(costs)==24
    upper = mean(costs)+student.ppf(.95,23)*stdev(costs)/len(costs)**.5
    budget = (1-.94636**.5)/3457
    return dict(roots=len(costs), budget=budget, combined_upper=upper, ratio=upper/budget)


def main():
    verify_closed_form()
    data = {}
    for beta,targets in LOWER.items():
        rows = []
        for steps, lower in zip(STEPS,targets,strict=True):
            H_lo, H_hi = arm_bounds(F(beta), steps)
            leaves,depth = certify(H_hi, F(lower))
            if steps<=3:
                bias, tilt = map(F, ASYMMETRIC[beta][steps-1])
                witness = retained(H_lo,bias/H_lo,bias/H_lo,tilt/H_lo**2)
                certified = F(lower)
            else:
                assert ((H_hi-1)/(H_hi+1))**2 <= F(1,2)
                certified = 2*H_hi/(1+H_hi**2)
                witness = 2*H_lo/(1+H_lo**2)
                assert certified>F(lower)
            assert witness >= F(lower)
            u = (H_hi-1)/(H_hi+1)
            rows.append(dict(steps=steps, old_lower=round_down((1-u*u)**2),
                             lower=round_down(certified),upper_of_universal=round_up(witness),
                             bernstein_target=lower, leaves=leaves, depth=depth))
        data[beta] = rows
    print(json.dumps(dict(wilson=data, wall_screen=wall_screen(), stage265=stage265()), indent=2))


if __name__=='__main__':
    main()
