"""Deterministic finite checks for Edge.md. Only the Python standard library."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import factorial, prod
from pathlib import Path
import re


def orbit(row):
    return sorted(set(permutations(row)))


def check_multiplicities():
    # alpha=1. Rows are the slopes, including the three contact rows.
    blocks = [orbit(x) for x in combinations_with_replacement(range(-4, 2), 3)
              if sum(x) <= -1]
    base = orbit((-3, 1, 1))
    cases = inequalities = sharp = 0
    for b, c in combinations_with_replacement(blocks, 2):
        rows = base + b + c
        roots = sorted(x[0] for x in rows)
        r = len(roots)
        z, n = roots.count(0), roots.count(1)
        j = sum(x + y == 2 for x, y, _ in rows)
        assert 1 <= j and n >= 2*j and r >= 2*n-j
        assert z <= 2*r//3-n <= 2*(r-3*j)//3
        assert 3*roots[(r-1)//3] <= -1 and roots[(n-1)//2] <= -1
        # Zero-based indices. The largest admissible k suffices by monotonicity.
        for i in range(r):
            for l in range(r-i):
                assert roots[i] + roots[l] + roots[r-1-i-l] <= -1
                inequalities += 1
        d = sorted(y for x, y, _ in rows if x == 1)
        assert d[(len(d)-1)//2] <= -1
        cases += 1
    for j, b in product(range(1, 9), range(9)):
        rows = base*j + orbit((-1, 0, 0))*b
        r = len(rows)
        z, n = (sum(x == i for x, _, _ in rows) for i in (0, 1))
        assert z == 2*r//3-n == 2*(r-3*j)//3 == 2*b
        sharp += 1
    return cases, inequalities, sharp


def check_two_planes():
    # J_1+J_2 has eigenvalues alpha*(2,-2,-42).
    # S=4*alpha*(I+ones)^2 has eigenvalues alpha*(4,4,64).
    rows = [(2, 1, 1), (1, 2, 1), (1, 1, 2)]
    tables = 0
    for a, k in product([Q(1, m) for m in range(1, 12)], (1, 2, 3)):
        matrix = [[a*(k*int(i == j)-4*sum(x[i]*x[j] for x in rows[:k]))
                   for j in range(3)] for i in range(3)]
        roots = [a*x for x in ((1, 1, -23), (2, -2, -42), (-1, -1, -61))[k-1]]
        for t in range(-4, 5):
            m = [[t*int(i == j)-matrix[i][j] for j in range(3)] for i in range(3)]
            det = sum((-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1,3))
                      *prod(m[i][p[i]] for i in range(3)) for p in permutations(range(3)))
            assert det == prod(t-s for s in roots)
            tables += 1
        if k == 2:
            possible = {a*(x+y) for x,y in product((1, -23), repeat=2)}
            assert set(roots) - possible == {-2*a, -42*a}
    return tables


def check_newton():
    # Include a conjugate pair x+-iy using its quadratic over the rationals.
    tests = nonreal = zero = 0
    for r in range(1, 7):
        for real in combinations_with_replacement((Q(1,4), Q(1,2), Q(1), Q(2)), r):
            for pair in (None, (Q(0), Q(1,2)), (Q(-1,2), Q(1,2)), (Q(-1), Q(1))):
                j = r + 2*int(pair is not None)
                power = [sum(x**h for x in real) for h in range(j+1)]
                determinant = prod(real)
                if pair is not None:
                    x, y = pair
                    determinant *= x*x+y*y
                    pair_sums = [Q(2), 2*x]
                    for h in range(2, j+1):
                        pair_sums.append(2*x*pair_sums[-1]-(x*x+y*y)*pair_sums[-2])
                    power = [p+q for p,q in zip(power, pair_sums)]
                assert power[0] == j
                elem = [Q(1)]
                for k in range(1, j+1):
                    elem.append(sum((-1)**(b-1)*power[b]*elem[k-b] for b in range(1,k+1))/k)
                assert elem[-1] == determinant
                if min(power) >= 0:
                    # max_b p_b^(1/b) >= det^(1/j), with exact powers.
                    assert any(power[b]**j >= determinant**b for b in range(1,j+1))
                    if j <= 2:
                        assert power[1]**j >= j**j*determinant
                    nonreal += pair is not None
                    zero += power[1] == 0
                    tests += 1
                for q in (1,2,3,4):
                    assert prod(x**q for x in real + (Q(0),)) == 0
                    assert determinant**q == prod(x**q for x in real) * (
                        sum(x*x for x in pair)**q if pair is not None else 1)
    assert nonreal and zero
    return tests, nonreal, zero


def check_slope_coefficient():
    # Exact w^(r-1) term of prod(w*(y-s_i)-c_i).
    count = 0
    for slopes in [(-3, 0, 0, 1, 1), (-4, -2, 1), (-5, -5, 0, 1, 1, 1)]:
        r = len(slopes)
        for u, v, y in product(range(-2,3), range(-2,3), range(-6,4)):
            c = [Q(i-1, 3)*v - i*u*u - Q(i, 5) for i in range(r)]
            coefficients = [Q(1)]
            for s, b in zip(slopes, c):
                coefficients = [-b*k+(y-s)*l
                                for k,l in zip(coefficients+[0], [0]+coefficients)]
            expected = 0
            for s in set(slopes):
                group = [i for i,t in enumerate(slopes) if s == t]
                first = group[0]
                expected -= sum(c[i] for i in group) * prod(
                    y-t for i,t in enumerate(slopes) if i != first)
            assert expected == coefficients[-2]
            count += 1
    return count


def check_boundary():
    # With X=exp(-g*tau), Y=exp(-u^2*tau), c=cos(tau*u), the factor is 1+2XYc.
    # Restrict to the admissible samples where this factor is nonnegative.
    tests = equal = 0
    grid = [Q(1,3), Q(1,2), Q(1), Q(2)]
    for x, y, c in product([Q(1,2), Q(2,3), Q(1)], [Q(1,2), Q(3,4), Q(1)],
                           [Q(-1), Q(-1,2), Q(0), Q(1,2), Q(1)]):
        factor = 1+2*x*y*c
        if factor < 0:
            continue
        for v, w, t in product(grid, repeat=3):
            # v,w,t are exponentials of the offsets times alpha*tau.
            first = v**-3*w*t
            last = v*(w**-3*t+w*t**-3)
            f = factor*(first+last)
            ordinary = (1+2*x)*(first+last)
            assert 0 <= f <= ordinary and f >= 2*last-ordinary
            assert f <= factor*(v**-3+2*v)*max(w,w**-3)*max(t,t**-3)
            assert (1+2*x)*first == ordinary-last*(1+2*x)
            equal += f == 0
            tests += 1
    assert equal
    # At the proposed crossing u=delta/2, 2*sqrt(g)=delta.
    for d in [Q(i,100) for i in range(1,100)]:
        g = d*d/4
        for u in [d/2, -d/2, Q(-2,3), Q(1,5), Q(0)]:
            assert g+u*u-d*abs(u) == (abs(u)-d/2)**2 >= 0
            assert abs(u) <= g+u*u/(4*g)
            tests += 1
    # A positive lower bound for delta follows at theta=pi from log 2 > 22/35.
    y0 = Q(22,35)
    assert sum(y0**i/factorial(i) for i in range(6)) + y0**6/factorial(6)/(1-y0/7) < 2
    return tests, equal


def check_text():
    p = Path(__file__).with_name("Edge.md")
    md = p.read_text(encoding="utf-8")
    links = re.findall(r"\]\(([^)]*)\)", md)
    for link in links:
        assert (p.parent / link).is_file(), link
    for i,j in [(r"\[", r"\]"), (r"\(", r"\)")]:
        assert md.count(i) == md.count(j)
    return len(links)


if __name__ == "__main__":
    print("orbits, index triples, equality cases", *check_multiplicities())
    print("matrix characteristic values", check_two_planes())
    print("Newton, with nonreal pair, first sum zero", *check_newton())
    print("slope coefficient", check_slope_coefficient())
    print("boundary tests, zero samples", *check_boundary())
    print("relative links", check_text())
