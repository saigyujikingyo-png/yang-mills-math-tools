"""Rational certificates for the finite-volume SU(2) Wilson transfer gap."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from math import factorial, floor, log10

import numpy as np

from mixed_odd_absolute_certificate import dyadic, sphere


def sphere_squared(x):
    """Outward bounds for z(sqrt(x)), directly in the rational variable x."""
    term = total = F(1)
    for j in range(1, 61):
        term *= x/(4*j*(j+1))
        total += term
    nxt = term*x/(4*61*62)
    ratio = x/(4*62*63)
    assert 0 <= ratio < 1
    return dyadic(total), dyadic(total+nxt/(1-ratio), True)


def log_unit(x):
    """log x for rational 1<=x<=2, via positive atanh series."""
    assert 1 <= x <= 2
    y = (x-1)/(x+1)
    term = y
    total = F(0)
    for j in range(35):
        total += term/(2*j+1)
        term *= y*y
    return dyadic(2*total), dyadic(2*(total+term/(71*(1-y*y))), True)


@lru_cache(maxsize=None)
def logarithm(x):
    if x < 1:
        lo, hi = logarithm(1/x)
        return -hi, -lo
    n = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**n:
        n -= 1
    unit = x/F(2**n)
    lo = log_unit(dyadic(unit))[0]
    hi = log_unit(dyadic(unit, True))[1]
    l2, h2 = log_unit(F(2))
    return n*l2+lo, n*h2+hi


def radial_moments(num, degree):
    # E z(t|sum_i U_i|)=z(t)^num by spherical symmetry and independence.
    coeff = [F(1, 4**j*factorial(j)*factorial(j+1)) for j in range(degree+1)]
    acc = [F(1)]+[F(0)]*degree
    for _ in range(num):
        acc = [sum(acc[k]*coeff[j-k] for k in range(j+1)) for j in range(degree+1)]
    return [a/b for a, b in zip(acc, coeff)]


def gauss_lower(beta, degree=4):
    """Gaussian quadrature of the size-biased distribution; exact lower side."""
    moments = radial_moments(6, 2*degree)
    assert moments[:3] == [1, 6, 51]
    biased = [m/moments[1] for m in moments[1:]]

    def inner(p, q):
        return sum(x*y*biased[i+j] for i, x in enumerate(p) for j, y in enumerate(q))

    polys, norms = [], []
    for j in range(degree+1):
        p = [F(0)]*j+[F(1)]
        for q, norm in zip(polys, norms):
            a = inner(p, q)/norm
            for i in range(len(q)):
                p[i] -= a*q[i]
        polys.append(p)
        if j < degree:
            norms.append(inner(p, p))

    def evaluate(p, x):
        acc = F(0)
        for a in reversed(p):
            acc = acc*x+a
        return acc

    def abs_upper(p, lo, hi):
        mid, half = (hi+lo)/2, (hi-lo)/2
        derivative = sum(i*abs(c)*hi**(i-1) for i, c in enumerate(p) if i)
        return abs(evaluate(p, mid)) + half*derivative

    roots = np.sort(np.roots([float(c) for c in reversed(polys[-1])]))
    edges = [F(0)]
    result = F(0)
    for root in roots:
        k = floor(float(root)*10**8)
        lo, hi = F(k-1, 10**8), F(k+2, 10**8)
        assert edges[-1] < lo < hi <= 36
        assert evaluate(polys[-1], lo)*evaluate(polys[-1], hi) < 0
        edges.append(hi)
        # The degree-k Christoffel weight is 1/sum p_j(x)^2/||p_j||^2.
        weight_lo = 1/sum(abs_upper(p, lo, hi)**2/norm for p, norm in zip(polys, norms))
        h_lo = logarithm(sphere_squared(beta**2*hi)[0])[0] / hi
        result += weight_lo*h_lo
    return dyadic(moments[1]*result)


def geometry(l):
    vertices = list(product(range(l), repeat=3))
    volume = l**3
    selected = {v for v in vertices if sum(v) % (2 if l % 2 == 0 else 3) == 0}

    def step(v, axis, sign=1):
        return tuple((x+(sign if i == axis else 0)) % l for i, x in enumerate(v))

    for v in vertices:
        neighbours = {step(v, axis, sign) for axis in range(3) for sign in (-1, 1)}
        assert len(neighbours) == 6
        if v in selected:
            assert neighbours.isdisjoint(selected)
    # A translated planar path per layer; every prescribed edge is positive.
    path, directions, v = [], [], (0, 0, 0)
    for _ in range(l):
        for row in range(l):
            for axis in ([0]*(l-1)+[1 if row < l-1 else 2]):
                path.append(v)
                directions.append(axis)
                v = step(v, axis)
    assert v == path[0] and len(set(path)) == volume
    # Translating each ordered permuted orbit covers every edge of its orientation
    # exactly once per occurrence of that orientation in the base path.
    for length in (volume-1, volume):
        totals = [0]*3
        for perm in permutations(range(3)):
            for axis in directions[:length]:
                totals[perm[axis]] += 1
        assert totals == [2*length]*3
    return len(selected)


def report_gap(label, hi, lo):
    # log(a*gap) >= log(2) + lo - hi by 2 artanh(x) >= 2x.
    lower = logarithm(F(2))[0]+lo-hi
    exponent = floor(float(lower)*log10(2.718281828459045))
    # Float chooses a candidate only; the printed inequality is rationally checked.
    tens = F(10)**exponent
    # Keep three significant digits and search using rational log comparisons.
    low, high = 0, 1001
    while high-low > 1:
        k = (low+high)//2
        if logarithm(tens*F(k, 100))[1] < lower:
            low = k
        else:
            high = k
    assert 100 <= low <= 999 and logarithm(tens*F(low, 100))[1] < lower
    print(f"  {label:26s} a*gap > {low/100:.2f}e{exponent:+d}")


def certify(side, value):
    beta, v = F(value), side**3
    s = geometry(side)
    z_lo, _, _, zp_hi = sphere(beta)
    line = max(F(0), (v-side**2)*logarithm(z_lo)[0] -
               beta*side**2*(zp_hi/z_lo)**(side-1))
    tree = (v-1)*logarithm(sphere(3*beta*v/(v-1))[1])[1]
    requested = s*logarithm(sphere_squared(beta**2*F(72, 17))[0])[0]
    two = s*F(12, 17)*logarithm(sphere_squared(beta**2*F(17, 2))[0])[0]
    gauss = gauss_lower(beta)
    assert s*gauss > two > requested and requested > line
    z3_lo, z3_hi, _, z3prime_hi = sphere(3*beta)
    r = dyadic(z3prime_hi/z3_lo, True)
    trace2 = sphere_squared(36*beta**2)[1]/z3_lo**2
    cyc_corr = dyadic(1+r**(v-2)*(trace2-1), True)
    cycle = v*logarithm(z3_hi)[1] + logarithm(cyc_corr)[1]
    assert cycle < tree
    print(f"L={side}, beta={value}, vertices={v}, independent={s}, " +
          f"log K upper tree/cycle {float(tree):.9f}/{float(cycle):.9f}")
    print("  log K lower requested/two moments/four nodes",
          *(f"{float(z):.9f}" for z in (requested, two, s*gauss)))
    for label, upper, lower in (("edge amplitude and Haar", 3*beta*v, F(0)),
                                ("tree and Haar", tree, F(0)),
                                ("tree and old lines", tree, line),
                                ("tree and norm Jensen", tree, requested),
                                ("tree and two moments", tree, two),
                                ("tree and four nodes", tree, s*gauss),
                                ("cycle and four nodes", cycle, s*gauss)):
        report_gap(label, upper, lower)


if __name__ == "__main__":
    certify(3, "2.299188")
    certify(6, "2.510363")
