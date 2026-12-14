"""Offline finite checks for (C1)--(C18). Python 3.10+, NumPy, SciPy. No writes."""
from fractions import Fraction as F
from math import atanh, cos, exp, expm1, isqrt, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import quad


def gaussian_exact():
    # u is the optimizing residual correlation. x=atanh(r), z=atanh(u).
    count = 0
    for denominator in (2, 5, 17, 51):
        for numerator in range(denominator):
            u = F(numerator, denominator)
            threshold = 2*u/(1+u*u)
            choices = [(threshold, u), (threshold, (1+u)/2), (threshold, F(1)),
                       ((1+threshold)/2, u), ((2+threshold)/3, u)]
            for r, eta in choices:
                hp, hm = (1-u)*(1+r), (1+u)*(1-r)
                mp, mm = hm*(1+u)/(1-u), hm
                q = (mp+mm)/2
                assert hp >= mp and (hp == mp or eta == u)
                assert (1-eta)/hp + (1+eta)/mp - 1/q == 1/(1+r)
                assert (1-eta)/hm + (1+eta)/mm - 1/q == 1/(1-r)
                assert hp/(1+r) + hm/(1-r) == 2
                assert hp*hm/(1-r*r) == 1-u*u
                assert mp*mm/q**2 == 1-u*u
                assert hp/mp == (1+r)/(1-r) * ((1-u)/(1+u))**2
                assert (mp-mm)/(2*q) == u
                count += 1
    return count


def atan_interval(d, terms=41):
    val = sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(terms))
    adj = val + F((-1)**terms, (2*terms+1)*d**(2*terms+1))
    return min(val, adj), max(val, adj)


def geometric_constant():
    # Machin enclosure, followed by interval arithmetic for c_n = binom(2n,n)/4^n.
    a, b = atan_interval(5)
    c, d = atan_interval(239)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    size, unit = 40000, 10**42
    c_lo = c_hi = unit
    lo = hi = 0
    for j in range(1, size+1):
        c_lo = c_lo*(2*j-1)//(2*j)
        c_hi = -((-c_hi*(2*j-1))//(2*j))
        lo += c_lo//j**4
        hi += -((-c_hi)//j**4)
    # c_n <= (n+1)^(-1/2). Integrate x^(-9/2) over (size, infinity).
    tail = F(2, 7*size**3*isqrt(size))
    lower = (pi_lo**4/90-F(hi, unit)-tail)/(16*pi_hi**2)
    upper = (pi_hi**4/90-F(lo, unit))/(16*pi_lo**2)
    assert 0 < upper-lower < F(2, 10**19)
    places = 19
    x, y = lower*10**places, upper*10**places
    return (f"0.{x.numerator//x.denominator:019d}",
            f"0.{-((-y.numerator)//y.denominator):019d}", float(lower))


def radial(eta):
    # All reported numbers have D=1. Stable formulas at both ends.
    def values(k):
        x = 0.5*(log1p(exp(-k))-log(-expm1(-k)))
        z = min(x/2, atanh(eta)) if eta < 1 else x/2
        return ((x-2*z)*k*k/pi**2,
                -0.5*log1p(-np.tanh(z)**2)*k*k/pi**2)
    split = -log(2*eta/(1+eta*eta)) if 0 < eta < 1 else 0
    intervals = [(0, split), (split, 80)] if split else [(0, 80)]
    return tuple(sum(quad(lambda k: values(k)[i], left, right,
                          epsabs=2e-14, epsrel=2e-13, limit=200)[0]
                     for left, right in intervals)
                 for i in range(2))


def rate_checks(e):
    rows = [(eta, *radial(eta)) for eta in (0, .01, .05, .1, .2, .4, .6, 1)]
    assert abs(rows[0][1] - pi*pi/48) < 1e-13
    assert abs(rows[-1][2] - e) < 1e-14
    for a, x, y in rows:
        for b, w, t in rows:
            assert 2*y >= 2*t + b*(w-x) - 1e-12
            if a < b:
                assert x > w and y < t
    return rows


def cap_and_open():
    # Exact Cauchy comparisons can also be checked with a stochastic, positive T.
    t = np.array([[.72, .23, .05], [.23, .64, .13], [.05, .13, .82]])
    assert np.all(np.linalg.eigvalsh(t) > 0)
    power = lambda j: np.linalg.matrix_power(t, j)
    m, s, a, b = 4, 7, 2, 1
    l, c = m*s, s-a-b
    g = np.sqrt(np.diag(power(l-s)))
    norm = g @ power(s) @ g
    k_l, k_short = np.trace(power(l)), g @ g
    assert k_l <= norm <= k_short
    long_pair = power(b)*power(l-b).T/k_l
    opened = np.outer(power(a) @ g, power(c) @ g)*power(b)/norm
    assert abs(opened.sum()-1) < 2e-15
    assert (long_pair <= opened*(norm/k_l)+1e-14).all()
    # Endpoint-dependent non-symmetric exponential insertion.
    f = np.arange(9).reshape(3, 3)/9
    af = power(a) @ (power(b)*np.exp(f)) @ power(c)
    assert np.isclose(g @ af @ g/norm, np.sum(opened*np.exp(f)))
    assert g @ af @ g <= k_short*np.trace(np.linalg.matrix_power(af@af.T, m//2))**(1/m)
    # Dirichlet mean with arbitrary endpoints, including the smallest positive mode.
    for tau in (7, 18, 29):
        for omega in (.0001, .12, 1.25):
            k = np.diag(np.full(tau-1, 2*np.cosh(omega)))
            k += np.diag(np.full(tau-2, -1.), 1)
            k += np.diag(np.full(tau-2, -1.), -1)
            rhs = np.zeros(tau-1)
            rhs[0], rhs[-1] = 1.2, -.8
            grid = np.arange(1, tau)
            from_top = np.sinh(grid*omega)/np.sinh(tau*omega)
            assert np.all(from_top <= np.exp(-(tau-grid)*omega)+1e-14)
            assert np.max(np.abs(np.linalg.solve(k, rhs) -
                                 1.2*from_top[::-1] + .8*from_top)) < 2e-12
    return norm/k_l, k_short/k_l


def cycle_checks():
    # Evaluate the Hellinger midpoint by direct unstructured determinants.
    count = 0
    worst = 0.
    for p in (2, 3, 4, 5, 8):
        one = np.eye(p)
        shift = np.roll(one, 1, axis=1)
        for r in (0., .2, .7, .97, .999):
            s0 = np.block([[one, r*one], [r*one, one]])
            s1 = np.block([[one, r*shift], [r*shift.T, one]])
            mean = np.linalg.inv((np.linalg.inv(s0)+np.linalg.inv(s1))/2)
            det = lambda s: np.linalg.slogdet(s)[1]
            f = sum(.5*log((1-r*r*cos(pi*j/p)**2)/(1-r*r)) for j in range(p))
            assert abs(.5*(det(s0)-det(mean))-f) < 3e-11
            for ref in (s0, s1):
                d = .5*(np.trace(np.linalg.solve(ref, mean))-2*p+det(ref)-det(mean))
                worst = max(worst, abs(d-f))
            x = atanh(r)
            alt = log(np.cosh(x/2)**(2*p)-np.sinh(x/2)**(2*p))
            assert abs(alt-f) < 2e-11
            if p == 2:
                assert abs(f+.5*log1p(-r*r)) < 2e-12
            count += 1
    assert worst < 1e-10
    return count, worst



def exact_tree_fill():
    """Check all edge identities of the BRIDGE tree by integer cochains."""
    from itertools import product

    lengths = (3, 2, 3, 2)  # x1, x2, x3, t
    vertices = list(product(*(range(n+1) for n in lengths)))
    edges = [(x, k) for x in vertices for k in range(4) if x[k] < lengths[k]]
    unit = np.eye(len(edges), dtype=np.int16)
    raw = dict(zip(edges, unit))
    zero = np.zeros(len(edges), dtype=np.int16)

    def place(x, k, a):
        return x[:k]+(a,)+x[k+1:]

    def move(x, k):
        return place(x, k, x[k]+1)

    def route(x):
        y = (0, 0, 0, 0)
        a = zero.copy()
        axes = (1, 2, 0, 3) if x[0] == lengths[0] else (1, 2, 3, 0)
        for k in axes:
            for _ in range(x[k]):
                a += raw[y, k]
                y = move(y, k)
        return a

    def face(x, i, j):
        return raw[x, i]+raw[move(x, i), j]-raw[move(x, j), i]-raw[x, j]

    for x, k in edges:
        fixed = route(x) + raw[x, k] - route(move(x, k))
        a, b, c, t = x
        total = zero.copy()
        if k == 0:
            if a == lengths[0]-1:
                for j, z in product(range(lengths[0]), range(t)):
                    total += face((j, b, c, z), 3, 0)
        elif k == 3:
            if a < lengths[0]:
                for j in range(a):
                    total += face((j, b, c, t), 0, k)
        else:
            right = a == lengths[0]
            for j in range(a):
                total += face((j, b, c, 0 if right else t), 0, k)
            for z in range(t):
                total += face((a if right else 0, b, c, z), 3, k)
            if k == 1:
                for j in range(c):
                    total += face((0, b, j, 0), 2, 1)
        assert np.array_equal(fixed, total), (x, k)
    # s powers before polylogs, including the contribution from the bottom-left face.
    prefix = 3*4
    last = 2*4+3
    temporal = 4+3
    right = 2*4+1
    corner = 4*4+1+2*9
    fourth = max(max(prefix, last, temporal, right)+2*13, corner)
    cubic = F(13+fourth, 2)
    per_scale = 3 - 3*4
    assert (fourth, corner, cubic, cubic+per_scale) == (38, 35, F(51, 2), F(33, 2))
    assert fourth+per_scale == 29 < 33
    return len(edges), len(edges)**2, fourth, str(cubic+per_scale)

def counterexample():
    # P is uniform diagonal on 4^n atoms. Q increases one atom to 2^-n.
    for n in (2, 10, 50, 200):
        m = 2**n
        p, q0, q1 = F(1, m*m), F(1, m), F(1, m*(m+1))
        assert q0+(m*m-1)*q1 == 1
        assert p/q1 == 1+F(1, m)
        assert q0/p == m and q1 < p
        # Diagonal affinity squared is exactly the largest mass.
        assert q0**2 == p
    return True


if __name__ == "__main__":
    print("exact Gaussian blocks", gaussian_exact())
    lo, hi, e = geometric_constant()
    print("rigorous E1 / D in", lo, hi)
    print("eta                 W / D               E / D")
    for v, w, f in rate_checks(e):
        print(f"{v:5.2f}  {w:20.14g}  {f:20.14g}")
    print("open C/K_L, K_(L-s)/K_L", cap_and_open())
    print("cycle count, worst KL absolute residual", cycle_checks())
    print("tree edges, coefficients, fourth power, cubic net power", exact_tree_fill())
    print("two-way KL counterexample", counterexample())
    print("PASS")
