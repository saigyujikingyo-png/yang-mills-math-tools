"""Exact reciprocal filters, two-edge contact constants and folded-circle tests."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, sqrt

import sympy as sp


A, B = F(1,256), -F(11,64)
FLOOR = (1+A+B)**2
CONTACT = F(41,2752704)


def forward(x):
    return A+B*x+x*x


def reverse(x):
    return 1+B*x+A*x*x


def row(vector):
    weights = [F(0)]*9
    for i,ci in enumerate(vector,1):
        for j,cj in enumerate(vector,1):
            weights[i+j] += ci*cj
            weights[i+j+2] -= ci*cj
    return weights[2:]


def folded(s, n, j):
    return (s**j+s**(n-j))/(1+s**n)


def exact_checks():
    reverse_weights = row([1,B,A])
    forward_weights = row([A,B,1])
    assert reverse_weights == [-v for v in reversed(forward_weights)]
    assert sum(reverse_weights) == 0
    assert [65536*x for x in reverse_weights] == [65536,-22528,-63088,22440,-2447,88,-1]
    assert FLOOR == F(45369,65536) and (1-A)*(1+B+A) >= FLOOR
    t = sp.symbols("t")
    assert sp.expand(reverse(t)**2-forward(t)**2
                     -(1-A)*(1-t*t)*((1+A)*(1+t*t)+2*B*t)) == 0
    # Verify the two extrema, intermediate mixtures and signed original rows
    # directly from the spectral trace, including N=10d at each scale.
    checked = 0
    for d in (1,2,3,4):
        for n in range(10*d,20*d+2,2):
            for s in [F(0),F(1,100),F(1,9),F(1,4),F(2,3),F(15,16),F(1)]:
                w = [folded(s,n,j*d) for j in range(2,9)]
                delta = w[0]-w[2]
                rev = sum(weight*x for weight,x in zip(reverse_weights,w))
                old = sum(weight*x for weight,x in zip(forward_weights,w))
                assert FLOOR*delta <= rev <= delta
                if n == 10*d:
                    assert old == -rev
                checked += 1
    # Uniform lower bound on the full conditional variance and upper bound
    # on both fourth moments. Squaring removes the sole irrational constant.
    exp_lower = sum(F(1,factorial(j)) for j in range(7))
    assert (F(11,2)/exp_lower)**8 * F(11,3)**3 < 118**2
    contact = (F(1,36)**2+2*F(1,36)*F(2,9)**2)/(2*118)
    assert contact == CONTACT
    # lambda=1/256. Bounds sqrt(eta)>.003859 and sqrt(1-sigma^2)>.999998.
    sigma = F(1,511)
    root_lower = F(3859,1_000_000)
    cos_lower = F(999998,1_000_000)
    assert root_lower**2 < CONTACT and cos_lower**2 < 1-sigma**2
    buffered = (root_lower*cos_lower-sigma)**2
    assert root_lower*cos_lower > sigma and buffered > F(36,10_000_000)
    # The forward potential is checked by exact Bernstein subdivision.
    k, a = F(31,250), F(6,25)
    gap = t*(forward(t)**2-k)+a*(1-t-t**3)
    def successful(lo,hi,depth):
        g = sp.Poly(gap.subs(t,lo+(hi-lo)*t),t)
        power = [F(g.nth(i)) for i in range(6)]
        bernstein = [sum(power[j]*F(comb(i,j),comb(5,j)) for j in range(i+1)) for i in range(6)]
        if min(bernstein)>0:
            return 1
        if depth >= 20:
            raise ValueError("forward potential")
        mid=(lo+hi)/2
        return successful(lo,mid,depth+1)+successful(mid,hi,depth+1)
    parts=successful(F(0),F(1),0)
    # A fair two-state spin has exactly this folded law. Keep the high and
    # low branches on the same circle when comparing two separations.
    def det(xs,ys):
        return (xs[1]-xs[0])*(ys[2]-ys[0])-(xs[2]-xs[0])*(ys[1]-ys[0])
    count=0
    for n in (8,10,12,24,48):
        for j in range(2,n//4+1):
            for triple in combinations([F(0),F(1,8),F(1,4),F(1,2),F(7,8),F(1)],3):
                x=[folded(s,n,2) for s in triple]
                y=[folded(s,n,2*j) for s in triple]
                assert x[0]<x[1]<x[2] and det(x,y)>0
                count+=1
    ex_s, n, j = F(3,4), 12, 3
    x, y = folded(ex_s,n,2), folded(ex_s,n,2*j)
    # J=1, S=y/(1-x) attain the sharp upper. A second, looser row cannot change it.
    example={"N":n,"j":j,"s":str(ex_s),"S":str(y/(1-x)),
             "W0_sup":str(1/(1-x)), "W2_sup":str(x/(1-x))}
    assert y>x**j
    # Rebuild the forward-filter thermal correction from exact pairs. Taking
    # 1/2.719 here tests a slightly smaller fee than the proven 1/e.
    for n in (32,40,48,64,96,128):
        ds=[1]
        while ds[-1]*2<=n//32:
            ds.append(ds[-1]*2)
        end=2*ds[-1]
        for s in (F(0),F(1,11),F(1,2),F(15,16),F(999,1000),F(1)):
            w=lambda j:folded(s,n,j)
            old=sum(sum(coef*w(i*d) for i,coef in enumerate(forward_weights,2)) for d in ds)
            fee=(F(4*(end-1),n)+a/F(n//2-3))*F(1000,2719)
            assert k*(w(2)-w(2*end)) <= old+a*(w(1)-w(3)-w(end)+w(3*end))+fee*w(n//2)
    return {"thermal_weight_lower":str(FLOOR),"signed_seven":[int(65536*v) for v in reverse_weights],
            "original_and_reversed_shell_tests":checked, "forward_potential_intervals":parts,
            "conditional_fraction":str(CONTACT),"gain_on_previous":float(CONTACT*559872),
            "central_filter_at_1_over_256_lower":str(buffered),
            "strict_lambda_threshold":2*sqrt(float(CONTACT))/(1+sqrt(float(CONTACT))),
            "folded_total_positivity_triples":count,"folded_extremizer":example}
