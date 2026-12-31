"""Finite consistency checks for EndCheck.md. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, exp, pi, sin
from cmath import exp as cexp

checks = Counter()


def mul(z, w):
    a, b = z
    x, y = w
    return a*x-b*y, a*y+b*x


def power(z, n):
    p = (1, 0)
    for _ in range(n):
        p = mul(p, z)
    return p


def norm(z):
    return z[0]**2 + z[1]**2


def trace_and_filter():
    for i, j in product(range(-9, 10), repeat=2):
        z = (F(i, 7), F(j, 5))
        assert norm(z) - power(z, 2)[0] == 2*z[1]**2
        f = mul(power(z, 2), (1-z[0], -z[1]))
        re = sum(a*power(z, n)[0] for a, n in ((1, 4), (-2, 5), (1, 6)))
        assert norm(f) == re+2*f[1]**2
        checks["E2_E5"] += 1
        for p in range(-6, 7):
            x = F(p, 4)
            if x == 1:
                continue
            y = x**3/(x-1)
            c2 = -x**2/(x-1)
            r2 = power(z, 2)
            lhs = (1-y*f[0], -y*f[1])
            rhs = mul((1-x*z[0], -x*z[1]),
                      (1+x*z[0]+c2*r2[0], x*z[1]+c2*r2[1]))
            assert lhs == rhs
            checks["E8"] += 1


def residues():
    # Coefficients of (L**m)*(1-omega**(k*L))*u**L.
    # At positive-axis pole u, allow a polynomial of degree m.
    # Cyclic rotations vanish identically for every principal-part order.
    for q in range(1, 15):
        for k in range(1, 2*q+2):
            for L in range(4*q, 6*q):
                assert Counter((j*L) % q for j in range(q)) == \
                    Counter(((j+k)*L) % q for j in range(q))
                if L % q == 0:
                    assert (k*L) % q == 0
                checks["E4_rotations"] += 1
        for ell, m in product(range(-q//4, q//4+1), range(1, 9)):
            if 4*abs(ell) > q:
                continue
            # After removing the common geometric factor, all shifts by q
            # have the same phase. Check the order m+1 recurrence exactly.
            for n in range(m+6, m+10):
                vals = [q*(n-i)-ell for i in range(m+2)]
                assert min(vals) >= 4*q
                assert len({t % q for t in vals}) == 1
                assert sum((-1)**i*comb(m+1, i)*v**m
                           for i, v in enumerate(vals)) == 0
                checks["E4_orders"] += 1


def contour():
    # F(b,t)=h+2**t+2*r**t*cos((2*pi*k+b)*t).
    # The contour lies beyond the ordinary leading pole 1/2.
    # The single-pair closed form gives the difference quotient of G.
    worst = 0.0
    radius, npts = 1.25, 192
    grid = [radius*cexp(2j*pi*l/npts) for l in range(npts)]
    for k, r in product((1, 2, 5), (0.32, 0.45, 0.6)):
        for q in (8, 17, 101, 100003):
            w = 1/q
            def quotient(z):
                p = z*r
                return (2*sin(2*pi*k*w)/w*r**(5-w)
                        * ((5-w)/(1-p)+p/(1-p)**2))
            vals = [quotient(z) for z in grid]
            for n in range(5, 19):
                got = sum(v/z**(n-5) for z, v in zip(grid, vals))/npts
                exact = 2*sin(2*pi*k*w)/w*(n-w)*r**(n-w)
                error = abs(got-exact)
                worst = max(worst, error)
                assert error < 1e-11
                if q > 100000:
                    assert abs(got-4*pi*k*n*r**n) < 2e-4
                checks["E9_contour"] += 1
    return worst


def real_surface():
    # Evaluate the polynomial on four actual corners, with no symbolic
    # derivative imposed on the mixed term. Central differences are exact
    # here since the degrees in b and w separately do not exceed two.
    for n, l1, l2, v, a, cross in product(
            (5, 9, 26), (-2, 0, 3), (0, 1), (0, 3), (0, 2), (-3, 0, 1)):
        def g(b, w):
            u = n*b+(1-b)*w
            return (l1*(n*b-u)+F(n*n*l2-v, 2)*b*b+cross*b*u
                    +F(l2-a, 2)*u*u)
        t = F(1, 13)
        gbb = (g(t, 0)-2*g(0, 0)+g(-t, 0))/t**2
        gbw = (g(t, t)-g(t, -t)-g(-t, t)+g(-t, -t))/(4*t*t)
        assert -gbb+2*n*gbw+n*n*a-2*n*l1 == v
        checks["E11"] += 1


def lengths():
    for n in (5, 11, 18, 40):
        for d in (2, 3, 7, 16):
            for i in range(1, d):
                u, v = F(i, d), F(d-i, d)
                t = n+u
                assert (v*(-u/t)+u*(v/t))/(u+v) == 0
                assert (v*(u/t)**2+u*(v/t)**2)/(u+v) == u*v/t**2
                checks["P2"] += 1
                ratio = (t-n*F(1, 2))/(n*F(1, 2))
                for L, D in product((1, 4), (2, 8)):
                    pairs = []
                    for ix, mark in enumerate((0, 2, 2, -7, 8, -12, -12)):
                        x = F(ix, 6)*(L+D)*t
                        y = x*(1/ratio if ix % 2 else ratio)
                        mu, nu = L*t-x, L*n-y
                        assert -D*t <= mu and x/ratio <= y <= x*ratio
                        C = L+3*(L+D)
                        assert abs(nu-mu) <= C
                        pairs.append((mark, mu, nu))
                    Q = 1+max(abs(a[0]-b[0]) for a, b in product(pairs, repeat=2))
                    for a, b in product(pairs, repeat=2):
                        if a[0] % Q == b[0] % Q:
                            assert a[0] == b[0]
                    assert sum(k*k*exp(mu) for k, mu, _ in pairs) <= \
                        exp(C)*sum(k*k*exp(nu) for k, _, nu in pairs)
                    checks["E12"] += 1


if __name__ == "__main__":
    trace_and_filter()
    residues()
    worst_error = contour()
    real_surface()
    lengths()
    print(dict(checks))
    print("total", sum(checks.values()), "max contour absolute error", worst_error)
