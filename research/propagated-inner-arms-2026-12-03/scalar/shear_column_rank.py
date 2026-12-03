"""Exact checks for the rank-two twist and the period-six Wilson column."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, isqrt
import json


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def diff(x, y):
    return tuple(a-b for a, b in zip(x, y))


def tetrahedron():
    # Units 1/sqrt(8). The scalar coordinate is omitted.
    m = [x for x in product((-1, 1), repeat=3) if x[0]*x[1]*x[2] == 1]
    assert [sum(col) for col in zip(*m)] == [0]*3
    assert all(dot(x, y) == (4 if x == y else 0)
               for x, y in product(list(zip(*m)), repeat=2))
    path = [m[i] for i in (0, 1, 2, 3, 2, 1)]
    h = [tuple(2*b-a-c for a, b, c in zip(path[i-1], path[i], path[(i+1)%6]))
         for i in range(6)]
    assert h[0] == (0, -4, 4)
    assert all(h[i] == h[-i] for i in range(6))
    a, b, c = h[:3]
    det = sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
    assert det
    norms = [Q(dot(v, v), 8) for v in h]
    assert norms == [4, 3, 3, 4, 3, 3]
    for v, n in zip(h, norms):
        # Four unit staples. Two of each scalar sign, spatial part v/4.
        assert 1-n/16 > 0
        assert (1-n/16)+Q(dot(v, v), 8*16) == 1
    # Sum (|v+m_i|^2-1)^2 = 4(q-5/8)^2+2q = 1+4(q-3/8)^2.
    for q in (Q(0), Q(1), Q(3, 8)):
        assert 4*(q-Q(5, 8))**2+2*q == 1+4*(q-Q(3, 8))**2
    # For a continuous zero at s in [0,3], sum_i |s-i| <= 6.
    assert max(sum(abs(j-i) for i in range(4)) for j in range(4)) == 6
    root = Q(307, 1000)
    assert root**2 >= Q(6, 64)
    upper = Q(12, 64)*(2+root)**2
    assert upper < 1
    return dict(h_in_units_of_one_over_sqrt8=h, determinant=det,
                squared_norms=list(map(int, norms)), barrier="1/64",
                contradiction_upper=str(upper))


def cap_cost(beta):
    # e^r/Z(r), Z(r) = sum (r^2/4)^j/(j!(j+1)!), r=6 beta.
    r = 6*beta
    terms = 96
    assert r/(terms+2) < 1
    e = sum(r**j/factorial(j) for j in range(terms+1))
    e += r**(terms+1)/factorial(terms+1)/(1-r/(terms+2))
    z = sum((r*r/4)**j/(factorial(j)*factorial(j+1)) for j in range(terms+1))
    d = Q(1, 20)
    theta = Q(501, 10000)
    assert theta-theta**3/6 > d
    return e/z, (e/z)*2*theta**3/(3*Q(314, 100))


def up(x, figures=10):
    digits = 10**figures
    num = -((-x.numerator*digits)//x.denominator)
    return f"{num//digits}.{num%digits:0{figures}d}"


def shields():
    out = {}
    for beta in ("2.299188", "2.510363"):
        density, single = cap_cost(Q(beta))
        assert single < Q(22, 10000)
        out[beta] = dict(density_upper=up(density), single_upper=up(single),
                         twelve_step={str(L): up(L**3//2 * single**5, 18) for L in (4, 6, 12)})
    return out


def lattice():
    checks = {}
    for L in (4, 6, 12):
        origin = (0, 0, 0)
        selected = [p for p in product(range(L), repeat=3) if (p[0]+p[1])%2 == 0]
        def shift(p, j, d):
            return tuple((x + (d if i == j else 0)) % L for i, x in enumerate(p))
        neighbours = [shift(origin, j, d) for j in (0, 1) for d in (-1, 1)]
        assert len(set(neighbours)) == 4 and not set(neighbours).intersection(selected)
        sites = set(selected)
        assert all(shift(p, j, 1) not in sites for p in selected for j in (0, 1))
        checks[str(L)] = len(selected)
    return checks


def spectral_example():
    # At beta=65536, n=2^256 six-step periods. Bound the sign defect
    # using v_{1/sqrt(beta)} >= beta^{-3/2}/24 and e>2.
    beta = 65536
    assert isqrt(beta)**2 == beta
    n = 2**256
    bound = Q(2*n*(24*isqrt(beta)**3)**6, 2**(beta//64-12))
    assert bound < Q(1, 2**570)
    return dict(beta=beta, periods="2^256", defect_upper="2^-570")


def main():
    report = dict(geometry=lattice(), tetrahedron=tetrahedron(),
                  rare_event=shields(), low_temperature_example=spectral_example())
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
