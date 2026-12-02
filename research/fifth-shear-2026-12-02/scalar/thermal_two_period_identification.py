"""Audit a purity-conditioned vacuum bound and exact two-period transfer twins."""

from fractions import Fraction as F
import json
from math import ceil, floor
from pathlib import Path


FRONTIER = Path(__file__).resolve().parents[1] / 'math_tools' / 'frontier_2026'


def purity_coefficient_at_most(u, bound):
    """Exact comparison (1-sqrt(2u-1))/(2u) <= bound, for u>1/2."""
    if not F(1, 2) < u <= 1 or bound < 0:
        raise ValueError('require 1/2 < u <= 1 and nonnegative coefficient')
    rhs = 1-2*u*bound
    return rhs <= 0 or 2*u-1 >= rhs**2


def working_anchors():
    data = json.loads((FRONTIER/'fifth-statistics.json').read_text(), parse_float=F)['results']
    scale = 10**12
    low = F(floor(scale*data['circle48']['C']['2']['interval'][0]), scale)
    high = F(ceil(scale*data['circle24']['C']['2']['interval'][1]), scale)
    normalizer = F(ceil(scale*data['circle48']['C']['1']['interval'][1]), scale)
    assert (low,high,normalizer) == (F(15126604,scale), F(64121497,scale), F(676707504,scale))
    ratio = low/high
    # The anchor is positive precisely when alpha(u) < this ratio.
    lo, hi = F('0.7184719140425'), F('0.7184719140426')
    assert not purity_coefficient_at_most(lo,ratio) and purity_coefficient_at_most(hi,ratio)
    assert (1-2*hi*ratio)**2 < 2*hi-1
    values = {}
    for purity, coefficient in ((F(13,18), F(3,13)), (F(3,4), F(1,5))):
        assert purity_coefficient_at_most(purity, coefficient)
        anchor = (low-coefficient*high)/normalizer
        assert anchor > 0
        values[str(purity)] = {'coefficient_upper': str(coefficient), 'anchor_lower': str(anchor),
                               'eta_1_lower_decimal': float(anchor), 'eta_4_lower_decimal': float(anchor**4)}
    # The anisotropic certificate estimates a different transfer operator.
    small_magnetic = json.loads((FRONTIER/'fifth-transfer.json').read_text())
    tau = F(small_magnetic['largest_excited_transfer_upper'])
    trace10 = F(small_magnetic['thermal_excited_trace_10'])
    defect = 1-1/(1+tau**14*trace10)**2
    assert defect < F(447,10**28)
    return {'working_threshold_interval': [str(lo),str(hi)], 'conditional_bounds': values,
            'anisotropic_purity_defect_upper': '4.47e-26'}


def source_spectrum(block_rates, x, y, y_weights):
    """Doubled cubic E eigenspaces. One fixed component couples to either copy."""
    levels, edges = [], []
    for r, w in zip(block_rates, y_weights, strict=True):
        ground = len(levels)
        levels.extend((r, r*x, r*x, r*y, r*y))
        edges.extend(((ground,ground+1,1-w), (ground,ground+3,w)))
    return levels, edges


def raw(levels, edges, n, k):
    z = sum(t**n for t in levels)
    return sum(weight*(levels[i]**(n-k-1)*levels[j]**(k-1)+levels[j]**(n-k-1)*levels[i]**(k-1))
               for i,j,weight in edges)/z


def conditional_values(levels, edges, v):
    values = [F(0)]*len(levels)
    for a,b,weight in edges:
        delta = weight*(levels[a]-levels[b])**2
        values[a] += delta*levels[b]**v/levels[a]**(v+4)
        values[b] += delta*levels[a]**v/levels[b]**(v+4)
    return values


def thermal_twins(s=1):
    if type(s) is not int or s<1:
        raise ValueError('s must be a positive integer')
    r = (F(1), F(31,32), F(15,16))
    x, y = F(1,2048), F(1,2)
    span = r[1]**24-r[2]**24
    delta = (F(1), -(1-r[2]**24)/(r[1]**22*span), (1-r[1]**24)/(r[2]**22*span))
    low, high = x**(s+1)*(1-x)**2, y**(s+1)*(1-y)**2
    epsilon = low/(low+high)
    first = (F(0),F(1,2),F(1,2))
    second = tuple(w+epsilon*d for w,d in zip(first,delta))
    assert all(0 <= w <= 1 for w in second)
    levels, edges1 = source_spectrum(r,x,y,first)
    other_levels, edges2 = source_spectrum(r,x,y,second)
    assert levels == other_levels and levels.count(max(levels)) == 1 and levels[0] == 1
    z = {n:sum(t**n for t in levels) for n in (24,48)}
    purity = z[48]/z[24]**2
    offsets = 0
    for n in (24,48):
        assert sum(h**(n-2)*d for h,d in zip(r,delta)) == 0
        for k in range(1,n):
            assert raw(levels,edges1,n,k) == raw(levels,edges2,n,k)
            offsets += 1
    assert offsets == 70 and sum(n//2 for n in (24,48)) == 36
    for edges in (edges1,edges2):
        for v in (1,2,3,5,9):
            h = conditional_values(levels,edges,v)
            assert all(value>=0 for value in h)
            for n in (24,48):
                c = raw(levels,edges,n,v+1)-2*raw(levels,edges,n,v+2)+raw(levels,edges,n,v+3)
                assert c == sum(t**n*value for t,value in zip(levels,h))/z[n]
        # One common rescaling of the transfer and the one-step source leaves W unchanged.
        factor = F(3,2)
        scaled_edges = [(i,j,factor**2*w) for i,j,w in edges]
        assert raw([factor*t for t in levels],scaled_edges,48,3) == raw(levels,edges,48,3)
    def vacuum_overlap(edges):
        base,middle,last = [conditional_values(levels,edges,v)[0] for v in (1,1+s,1+2*s)]
        return middle**2/(base*last)
    target = 4*(x*y)**s/(x**s+y**s)**2
    assert vacuum_overlap(edges1) == 1 and vacuum_overlap(edges2) == target
    return {'optimized_integer_s': s, 'epsilon': str(epsilon), 'equal_offsets': offsets,
            'distinct_up_to_reflection': 36, 'common_purity_24': float(purity),
            'vacuum_overlaps': ['1', str(target)]}


if __name__ == '__main__':
    print(json.dumps({'two_period_budget': working_anchors(), 'models': [thermal_twins(1),thermal_twins(4)]},
                     indent=2))
