"""Reproducible tests and a rational fixed-window threshold row.

Only --row and --threshold generate tests for the physical reader.
The default curves in the self-tests are model measures.
"""
import argparse
from fractions import Fraction as Q
from itertools import permutations
import json
from math import exp, factorial, isqrt, log, pi, sqrt, cos, sin, prod


def residues(nodes):
    """Partial fractions in (52), without the last square-root factor."""
    if len(set(nodes)) != len(nodes) or not nodes or min(nodes) <= 0:
        raise ValueError('distinct positive nodes required')
    return [Q(prod(-(b+a) for b in nodes[:-1])) /
            prod(b-a for b in nodes if b != a) for a in nodes]


def uniform_residues(n):
    """Nodes v(1+i/n), i=1,...,n. The common scale cancels."""
    return [(-1)**(n-i)*factorial(3*n+i-1) //
            (factorial(2*n+i)*factorial(i-1)*factorial(n-i))
            for i in range(1, n+1)]


def row(n, b, s=Q(1), v=Q(1)):
    if n < 1 or min(b, s, v) <= 0:
        raise ValueError("positive order, threshold, buffer and scale required")
    b, s, v = map(Q, (b, s, v))
    t = [v*(1+Q(i,n)) for i in range(1,n+1)]
    norm2 = sum(t)/t[-1]
    ceiling = 1+isqrt((norm2.numerator-1)//norm2.denominator)
    w = [r*(1+b*v/n)**(n+i) for i,r in enumerate(uniform_residues(n),1)]
    return {'order': n, 'threshold': str(b), 'constant_time': str(s),
            'scale': str(v), 'absolute_coefficient_sum': str(sum(map(abs,w))+ceiling),
            'convention': 'sum coefficient times C(time) <= 0',
            'terms': [[str(s), str(-ceiling)]]+[[str(s+a),str(c)] for a,c in zip(t,w)]}


def interpolation():
    checks = 0
    for nodes in permutations([Q(1,2), Q(3,4), Q(7,6), Q(13,8), Q(39,20)]):
        for j in range(1,len(nodes)+1):
            t = nodes[:j]
            r = residues(t)
            assert sum(r) == 1
            for a in t[:-1]:
                assert sum(c/(a+b) for b,c in zip(t,r)) == 0
            assert 2*t[-1]*r[-1]*sum(c/(t[-1]+b) for b,c in zip(t,r)) == 1
            for z in (-Q(7,9),Q(1,37),Q(6)):
                assert sum(c/(z+a) for a,c in zip(t,r)) == (
                    prod((z-a)/(z+a) for a in t[:-1])/(z+t[-1]))
            checks += 1
    for n in range(1,33):
        t = [Q(i+n,n) for i in range(1,n+1)]
        assert residues(t)==uniform_residues(n)
        # Inverse Cauchy matrix applied to the constant vector.
        a = [2*x*prod((x+y)/(x-y) for y in t if x != y) for x in t]
        assert all(sum(b/(x+y) for b,y in zip(a,t))==1 for x in t)
        assert sum(a)==2*sum(t)
        # Tiny rational perturbations of the nodes also give the same identity.
        e = Q(1,10**25)
        near = [1+e*i for i in range(1,n+1)]
        assert sum(residues(near))==1
    print('Orthogonalizations', checks, 'Cauchy identities and near-collisions', n)


def loss(order,b,signal,scale=Q(1)):
    test=row(order,b,Q(1),scale)
    return sum(Q(c)*signal(Q(t)) for t,c in test['terms'])


def masked_curve():
    # A point of mass log 4 versus the same point plus Lebesgue mass
    # of density 10^-20 on the whole half line.
    eps = Q(1,10**20)
    first = None
    bound = 0
    for n in range(1,500):
        # For any m>=b=1 the point contributes between -2*ceil and 0.
        # The example uses m=log 4 so C_point(1)=1/4.
        test = row(n,Q(1))
        ceiling = -Q(test['terms'][0][1])
        leak = eps*sum(Q(c)/Q(t) for t,c in test['terms'])
        if n<=24:
            # on (56), ceiling minus norm is explicitly positive unless it is
            # an integer. In the latter case bound the last component by also
            # retaining the first positive component on the shifted half line.
            norm2 = Q(3*n+1,4)
            # For n>=2 subtract 2t_1 exp(-2t_1(m-b_n)) >= 2t_1/256.
            # For n=1 the scaled value is (2/4)^2 directly.
            save=Q(n+1,512*n) if n>1 else Q(15,16)
            assert ceiling > 4*leak
            assert (ceiling-4*leak)**2>norm2-save
            bound=n
        if leak > ceiling/2:
            first=n
            break
    assert first and first>bound
    print('Point at log(4) plus 10^-20 Lebesgue density, first',bound,
          'orders compatible, rejection certified by order',first)


def envelope():
    for r in [0,1e-4,.2,.7,2,6,12,30]:
        lo,hi=0.,pi
        for _ in range(75):
            x=(lo+hi)/2
            if cos(x/2)*sqrt(x*x+r*r) > x*sin(x/2):
                lo=x
            else:
                hi=x
        b=2*(1-cos(hi))*exp(-sqrt(hi**2+r**2))
        if r==0:
            assert abs(b-2*exp(-pi/2))<1e-12
        assert abs(b-max(2*(1-cos(j*pi/4096))*exp(-sqrt((j*pi/4096)**2+r*r))
                         for j in range(4097)))<=1e-6*b
        assert log(2/b)**2-pi*pi/4 <= r*r+1e-10
    print('Spatial multiplier and inverse bound',8)


def run():
    interpolation()
    masked_curve()
    envelope()


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--row',type=int)
    ap.add_argument('--threshold',type=Q,default=Q(1))
    ap.add_argument('--buffer',type=Q,default=Q(1))
    ap.add_argument('--scale',type=Q,default=Q(1))
    options=ap.parse_args()
    if options.row is not None:
        print(json.dumps(row(options.row,options.threshold,options.buffer,options.scale),indent=2))
    else:
        run()
