"""Exact checks of the filtered quotient, including high pure b derivatives."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial


checks = Counter()


def lower_bound():
    # Use rational points on circles in the z plane, including z=-1.
    for r, kappa, t in product(
        (Q(i, 7) for i in range(1, 32)),
        (Q(1, 10), Q(2, 3), Q(99, 100)),
        [Q(i, 5) for i in range(-25, 26)] + [None]
    ):
        radius = kappa / max(1, r)
        x, y = ((-radius, 0) if t is None else
                (radius*(1-t*t)/(1+t*t), radius*2*t/(1+t*t)))
        assert x*x+y*y == radius**2
        re = 1-(1-r)*x-r*(1-r)*(x*x-y*y)
        im = -(1-r)*y-2*r*(1-r)*x*y
        assert re*re+im*im >= (1-kappa)**(2 if r <= 1 else 4)
        f = r*r*(1-r)
        a = 1-x+f*(x**3-3*x*y*y)
        b = -y+f*(3*x*x*y-y**3)
        assert a == (1-r*x)*re+r*y*im
        assert b == (1-r*x)*im-r*y*re
        assert 4*(a*a+b*b) >= (1-kappa)**6*((1-x)**2+y*y)
        checks['R9_R10'] += 1


def interpolation():
    # Directional Taylor interpolation uses no complex phase shifts.
    for R in range(1, 10):
        for r in range(R+1):
            coefficients = []
            for j in range(2*R):
                row = [Q(1)]
                for k in range(2*R):
                    if k == j:
                        continue
                    nxt = [Q(0)]*(len(row)+1)
                    for i, a in enumerate(row):
                        nxt[i] -= k*a/(j-k)
                        nxt[i+1] += a/(j-k)
                    row = nxt
                coefficients.append(factorial(r)*row[r])
            for power in range(2*R):
                assert sum(c*j**power for j, c in enumerate(coefficients)) == (
                    factorial(r) if power == r else 0)
                checks['R2'] += 1
        for r in range(R+1):
            for power in range(r+1):
                assert sum((-1)**(r-j)*comb(r, j)*j**power for j in range(r+1)) == (
                    factorial(r) if power == r else 0)
                checks['R6'] += 1


# Truncated Taylor jets in b and z. Coefficients are normalized by factorials.
I, M = 8, 17
one = {(0, 0): Q(1)}


def scale(a, c):
    return {k: x*c for k, x in a.items() if x*c}


def add(*args):
    out = {}
    for a in args:
        for k, v in a.items():
            out[k] = out.get(k, 0) + v
    return {k: x for k, x in out.items() if x}


def mul(*args):
    if not args:
        return one
    a = args[0]
    for b in args[1:]:
        terms = {}
        for (i, j), x in a.items():
            for (k, l), y in b.items():
                if i+k <= I and j+l <= M:
                    key = (i+k, j+l)
                    terms[key] = terms.get(key, 0) + x*y
        a = {k: v for k, v in terms.items() if v}
    return a


def jets():
    zeta = {(0, j): Q(-1) for j in range(3, M+1)}
    c = [one, {(0, 1): Q(1)}, {(0, j): Q(1) for j in range(2, M+1)}]
    # Two roots collide at b=0. Others break evenness so that D_b is essential.
    rows = [(Q(3, 2), 2, -1, 2), (Q(3, 2), -2, -1, 3),
            (Q(1, 3), -1, 1, -3), (Q(1), 1, 2, 5)]
    roots, factors, exp_arg = [], [], {}
    for r0, r1, r2, mark in rows:
        r = {(0, 0): r0, (1, 0): Q(r1), (2, 0): Q(r2)}
        rr = [one]
        for _ in range(5+M):
            rr.append(mul(rr[-1], r))
        roots.append((rr, mark))
        u = mul(zeta, add(rr[2], scale(rr[3], -1)))
        factors.append(add(one, scale(u, -1)))
        exp_arg = add(exp_arg, u)
    exp_factor, term = one, one
    for d in range(1, M//3+1):
        term = scale(mul(term, exp_arg), Q(1, d))
        exp_factor = add(exp_factor, term)
    D = mul(exp_factor, *factors)
    assert any(k == 1 and x for (k, _), x in D.items())
    assert all(m == 0 or m >= 6 for (_, m) in D)
    terms = []
    for l, (rr, mark) in enumerate(roots):
        e = mul(exp_factor, *[f for k, f in enumerate(factors) if k != l])
        terms.append((rr, mark, e))
    for h, j in product((0, 1, 10**15), range(7)):
        # The artificial w amplitude is exp((mark+b)*w). The identities
        # are linear in this amplitude and do not depend on its form.
        Bs = [scale(D, -h) if j == 0 else {} for _ in c]
        true = {(0, n): -h for n in range(M+1)} if h and j == 0 else {}
        for rr, mark, e in terms:
            gamma = {(k, 0): Q(comb(j, k)*mark**(j-k)) for k in range(j+1)}
            for nu in range(3):
                Bs[nu] = add(Bs[nu], mul(e, rr[5+nu], gamma))
            for n in range(M+1):
                true = add(true, mul(rr[5+n], gamma, {(0, n): 1}))
        lhs = add(*(mul(a, b) for a, b in zip(c, Bs)))
        assert lhs == mul(D, true)
        recovered = {}
        # Solve the coefficient equations with no parity simplification.
        for i in range(I+1):
            for n in range(M+1):
                rhs = lhs.get((i, n), 0)
                for (k, m), coeff in D.items():
                    if k <= i and m <= n and (k or m):
                        rhs -= coeff*recovered.get((i-k, n-m), 0)
                recovered[i, n] = rhs
                assert rhs == true.get((i, n), 0)
                checks['R8_R11'] += 1


if __name__ == '__main__':
    lower_bound()
    interpolation()
    jets()
    print(dict(checks))
    print('total', sum(checks.values()))
