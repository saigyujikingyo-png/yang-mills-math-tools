"""Exact sufficient costs of a single local pullback. All inputs are rational."""
from fractions import Fraction as Q
from math import ceil, comb
from itertools import count
import json
import sys


def ceil_lg(x):
    assert x > 0
    b = x.numerator.bit_length() - x.denominator.bit_length()
    return b + int(x > Q(2) ** b)


def schedule(beta, eps2):
    """eps2 is squared tolerance. Return conservative integer budgets."""
    if not (beta > 0 and 0 < eps2 <= 1):
        raise ValueError('positive beta and squared tolerance in (0,1] required')
    term = Q(3) ** ceil(84*beta)
    for d in count():
        term *= 35*beta/(d+1)
        if term**2 <= eps2:
            if d:
                assert (term*(d+1)/(35*beta))**2 > eps2
            break
    m = 4*d+1
    g2 = 3**(2*ceil(77*beta))*m**21*max(1,2*m/beta)**(8*d)
    upper = 2*(1+g2)
    bits = ceil_lg(upper/eps2)
    sweeps = bits*3**ceil(336*beta)
    # 4 exp(-4 j sqrt(alpha)) S <= eps^2, log(2) < 1.
    degree = ((bits+2)*3**ceil(168*beta)+3)//4
    assert term**2 <= eps2 and Q(2)**bits*eps2 >= upper
    return dict(beta=str(beta), taylor=d, degree=4*d, S_log2_ceil=ceil_lg(upper),
                sweeps_log2_ceil=ceil_lg(sweeps), signed_scan_degree_log2_ceil=ceil_lg(degree),
                worst_case=True)


def row(c, n, betas):
    if n < 2 or len(c) < 2*n+3 or c[0] != 1:
        raise ValueError('need normalized c[0..2n+2], n >= 2')
    x = c[2*n+1]/c[2*n]
    w = c[2*n+2]-x*c[2*n+1]
    y = c[2*n-2]-2*x*c[2*n-3]+x*x*c[2*n-4]
    a = x*(c[n-1]-c[n+1])-(c[n]-c[n+2])
    det = lambda i: c[i]*c[i+2]-c[i+1]**2
    if not (y >= w > 0 and a > 0 and a*a <= y-w and y*det(2*n) <= w*det(2*n-4)):
        raise ValueError('failed necessary sign, dimension or lag-cost tests')
    eps2 = a*a/(16*y)
    return dict(n=n, rho=str(x), W=str(w), Y2=str(y), A=str(a), eps2=str(eps2),
                signed_raw='negative', normalized=str(a*a/w),
                plans=[schedule(b, eps2) for b in betas])


def tests():
    betas = [Q('2.299188'), Q('2.510363')]
    out = []
    for n in (2, 8, 32, 128, 512, 2048):
        c = [Q(1,comb(i+6,6)) for i in range(2*n+3)]
        r = row(c,n,betas)
        assert Q(r['A']) == Q(48*(n+1),n*(n+7)*(n+8))*c[n]
        assert Q(r['W']) == Q(6*(2*n+1),(2*n+7)**2*(2*n+8))*c[2*n]
        out.append(r)
    return dict(moment_control='6(1-x)^5 only, not Wilson measurements', rows=out)


if __name__ == '__main__':
    if sys.argv[1:] == ['row']:
        obj = json.load(sys.stdin, parse_float=Q)
        report = row(list(map(Q,obj['moments'])),int(obj['n']),list(map(Q,obj['betas'])))
    elif len(sys.argv)==1:
        report = tests()
    else:
        raise SystemExit('usage: timeplan.py [row]')
    print(json.dumps(report,indent=2,sort_keys=True))
