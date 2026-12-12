"""Exact bounds for an isotropic SU(2) plaquette and a periodic time sweep.

All bounds use Fractions. The window samples at the end only check identities
derived in README.md. Run with python3 -B, no external dependencies.
"""
from fractions import Fraction as F
from math import cos, sin, pi, sqrt, acosh, prod
from itertools import product
from collections import Counter, defaultdict
import json


def power_series(z, kind="F", terms=28):
    """Rational enclosures of F(z), F'(z) or exp(z) by positive tails."""
    assert z >= 0
    def ratio(j):
        if kind == "exp":
            return z / j
        return z / (4 * j * (j + (2 if kind == "Fp" else 1)))
    v = t = F(1, 8) if kind == "Fp" else F(1)
    for j in range(1, terms+1):
        t *= ratio(j)
        v += t
    q = ratio(terms+1)
    assert 0 <= q < 1
    return v, v + t*q/(1-q)


def tangent(x, y, kappa, loss):
    """Certify k=2xy F'(x²+y²)/F(x²+y²) and log loss ≤ given bounds."""
    assert max(x, y)**2 < 8
    d = x*x + y*y
    f0, f1 = power_series(d)
    d0, d1 = power_series(d, "Fp")
    k0, k1 = 2*x*y*d0/f1, 2*x*y*d1/f0
    assert 0 < k0 <= k1 < kappa
    # Avoid log evaluations. Round down k0 before exponentiating.
    kl = F(int(k0*10**9), 10**9)
    fm, _ = power_series((x-y)**2)
    assert f1 < fm * power_series(loss+kl, "exp")[0]
    return kappa, loss


def correlations():
    b, h = F(1, 2), F(5, 2)
    a, da = tangent(h, b, F(".2519"), F(".00906"))
    aa, daa = tangent(h, a, F(".12755"), F(".00225"))
    c, dc = tangent(h, h, F("1.0972"), F(".19073"))
    _, dcc = tangent(h, c, F(".53921"), F(".04415"))
    p3, p4 = F(".0676"), F(".0376")
    r3, r4 = F(".01892"), F(".01978")
    assert a/4 + da/2 < p3
    assert aa/4 + (da+daa)/2 < p4
    assert (b/4)**2 * power_series(dc, "exp")[1] < r3
    assert (b/4)**2 * power_series(dc+dcc, "exp")[1] < r4
    return (p3, r3), (p4, r4)


def local_gap(k, prev, p, rsq, target):
    """Check the two-by-two compression for *all* q by a quadratic minimum."""
    q0, q1 = 1-(k-1)*p, 1+(k-1)*p
    alpha, eta = prev*(1-p), k*prev/(k-1)
    assert 0 < q0 < q1 < k
    assert 0 < alpha < target < eta < k
    assert 1-rsq > q1*target
    assert k-q1 > alpha*(1+(k-2)*q1)

    def poly(q):
        d = 1+(k-2)*q
        return ((1-rsq-target*q)*(eta-target)*(k-q-alpha*d)
                -(target-alpha)*(k-eta)*(q*(k-q)-(1-rsq)*d))
    c = poly(0)
    b = (poly(1)-poly(-1))/2
    a = poly(1)-c-b
    points = [q0, q1]
    if a > 0 and q0 < -b/(2*a) < q1:
        points.append(-b/(2*a))
    minimum = min(poly(q) for q in points)
    assert minimum > 0
    return str(minimum)


def certificate():
    (p3, r3), (p4, r4) = correlations()
    g2, g3, g4 = F(7, 8), F(".8465"), F(161, 192)
    m3 = local_gap(3, g2, p3, r3, g3)
    m4 = local_gap(4, g3, p4, r4, g4)
    gamma = 6*g4-5
    assert gamma == F(1, 32)
    rho = F(1, 8)
    limit = F(37, 50)
    assert 0 < ((limit+1/limit)/2-1)**2 * (28*rho*rho) < gamma**2
    assert power_series(F(3, 10), "exp")[1] < 1/limit
    # The step-51 projection and a separate 1/64 rationalization allowance.
    assert F(8, 9)**7 * F(54, 55)**192 < F(1, 64)
    assert limit+F(2, 64) < 1-F(3, 16)
    return {"G3": str(g3), "G4": str(g4), "delta_H": str(gamma),
            "quadratic_minima": [m3, m4], "time_ratio_lt": str(limit),
            "mass_lower_display": acosh(1+float(gamma/rho)/sqrt(28))}


def edge_geometry(n=4):
    """Enumerate the smallest four-dimensional torus used here."""
    zero = (0,)*4
    def shift(x, j):
        z = list(x)
        z[j] = (z[j]+1) % n
        return tuple(z)
    faces = []
    links = defaultdict(list)
    neigh = defaultdict(set)
    for x in product(range(n), repeat=4):
        for i in range(4):
            for j in range(i+1, 4):
                p = ((x, i), (shift(x, i), j),
                     (shift(x, j), i), (x, j))
                faces.append(p)
                for e in p:
                    links[e].append(p)
                    neigh[e].update(v for v in p if v != e)
    assert len(links) == 4*n**4 and len(faces) == 6*n**4
    assert all(len(links[e]) == 6 and len(neigh[e]) == 18 for e in links)
    def odd(e):
        return e[1] != 3 and e[0][3] % 2
    for e in links:
        if odd(e):
            assert Counter(v[1] == 3 for v in neigh[e] if not odd(v)) == {True: 4, False: 2}
        else:
            assert sum(odd(v) for v in neigh[e]) == (6 if e[1] == 3 else 2)
    assert 2*2+4*6 == 28

    # One unshared opposite edge controls each of the 20 exterior staples.
    p = next(t for t in faces if t[0] == (zero, 0) and t[1][1] == 1)
    far, side = [], set()
    for e in p:
        for face in links[e]:
            if face == p:
                continue
            opposite = face[(face.index(e)+2) % 4]
            far.append(opposite)
            side.update(set(face) - {e, opposite})
    assert len(set(far)) == 20 and not set(far) & (side | set(p))
    return len(set(far))


def frozen_counterexample():
    out = {}
    for value, cap in [("1.6", ".819"), ("2.299188", ".701"), ("2.510363", ".668")]:
        b = F(value)
        a0 = 2*b*power_series(b*b, "Fp")[0]/power_series(b*b)[1]
        assert F(cap) < F(5, 6)
        assert 1+3*a0*a0 > (2-F(cap))**2
        out[value] = cap
    return out


def resolvent():
    # Test the scalar identity at arbitrary nonnegative energies.
    for K, gap in product((F(1, 10), F(3), F(8)), (F(1, 32), F(1))):
        for lam in (F(0), F(1, 8), F(5, 3), K+gap):
            assert K*K*(1+lam/K)**2-(2*K+gap)*(2*lam-gap) == (lam-K-gap)**2


def harmonic_budget():
    # A two-point law where one shell fails the pointwise threshold.
    # Explicitly test the weighted quadratic form on both coordinates.
    p, x, g = F(1, 4), F(3, 20), F(7, 10)
    assert x < F(1, 6) and g < F(5, 6)
    assert p/(x+g) + (1-p)/(x+1) < 1
    a, d, c = p*(x+g-p), (1-p)*(x+1-(1-p)), -p*(1-p)
    assert min(a, d, a*d-c*c) > 0
    for length in (4, 5, 6, 7):
        counts = Counter()
        for i in range(length):
            for step in (-2, 2):
                j = (i+step) % length
                counts[tuple(sorted((i, j)))] += 1
        assert max(counts.values()) == (4 if length == 4 else 2)


def thermal_support():
    # Equal-sided 288 box, using sqrt(2) < 3/2 and exp(-m0) < 37/50.
    n = 288
    cap = (24 * F(7, 2) * 32 * n * (3*n**3) * F(1, 4)
           * 2 * F(37, 50)**(n//2-4))
    assert cap < F(1, 65536)
    assert power_series(F(1, 65536), "exp")[1] - 1 < F(1, 65535)
    # Initial P_E on a timelike plaquette based at j.
    def odd_support(j, T):
        even = j+j%2
        return {(even-1) % T, (even+1) % T}
    for n in range(12, 82, 2):
        for T in (n, 2*n):
            cuts = range(n//2, T, n)
            source = odd_support(0, T)
            seam = set().union(*(odd_support(j, T) for j in cuts))
            dist = min(min((i-j) % T, (j-i) % T) for i in source for j in seam)
            assert dist >= n//2-4 and dist % 2 == 0
            # A single omitted layer cannot propagate through two O layers.
            reach = source
            for _ in range(dist//2):
                assert reach.isdisjoint(seam)
                reach |= {(i+s) % T for i in reach for s in (-2, 2)}
            assert not reach.isdisjoint(seam)
    # Exact parity sums on a periodic two-state chain with transition s.
    for s in (F(1, 5), F(1, 2), F(7, 8)):
        for T in (6, 10, 16):
            same = sum(s**j+s**(T-j) for j in range(0, T, 2))
            other = sum(s**j+s**(T-j) for j in range(1, T, 2))
            assert other/same == 2*s/(1+s*s)


def window_obstruction(n, threshold):
    # The common factor along axis one cancels. Compute the transverse
    # Dirichlet energy directly, including both boundary faces.
    assert n >= 3
    assert n*n*(6*n*n-11*n-11)+5*n+5 > 0
    assert F(n, n+1)**2 < (1-F(1,n))*(1-F(5,6*n*n))
    assert abs(threshold-(1-F(1,n))*(1-cos(pi/n))) < 1e-12
    assert 1-cos(pi/(n+1)) < threshold
    if n > 16:
        return
    vals = {y: prod(sin(pi*(j+1)/(n+1)) for j in y)
            for y in product(range(n), repeat=3)}
    norm = sum(v*v for v in vals.values())
    energy = 0.
    for y,v in vals.items():
        for i in range(3):
            z = list(y)
            z[i] += 1
            energy += (v-vals.get(tuple(z), 0.))**2
            if y[i] == 0:
                energy += v*v
    assert abs(energy/(6*norm)-(1-cos(pi/(n+1)))) < 1e-12


def windows():
    """Floating-point smoke test of the analytic sine-window identities."""
    out = {}
    for n in (3, 4, 5, 8, 16, 32, 64):
        c = cos(pi/n)
        star = c+(1-c)/n
        mix = 2*star/(1+c)
        assert 0 < mix <= 1
        def profile(half):
            return {2*j+half: sqrt(2/n)*sin(pi*(j+half/2)/n) for j in range(n)}
        def corr(a, b, lag):
            return sum(x*b.get(j+lag, 0.) for j, x in a.items())
        a, t = profile(0), profile(1)
        assert abs(corr(a, a, 0)-1)+abs(corr(t, t, 0)-1) < 1e-12
        assert abs(corr(t, t, 2)-star) < 1e-12
        assert abs(corr(a, a, 2)-c) < 1e-12
        assert abs(mix*corr(a, t, 1)**2-star) < 1e-12
        assert max(corr(t, t, j) for j in range(1, 2*n+1)) < star+1e-12
        assert max(corr(a, a, j) for j in range(1, 2*n+1)) < star+1e-12
        assert max(corr(a, t, j)**2*mix for j in range(-2*n, 2*n+1)) < star+1e-12
        out[n] = 1-star
        window_obstruction(n, out[n])
    return out


def main():
    if not __debug__:
        raise RuntimeError("run without -O")
    resolvent()
    harmonic_budget()
    thermal_support()
    records = {"certificate": certificate(), "exterior_staples": edge_geometry(),
               "bad_shell_local_gap_upper": frozen_counterexample(),
               "thermal_excited_weight_288_lt": "1/65535",
               "window_threshold_display": windows()}
    print(json.dumps(records, indent=2))
    return records


if __name__ == "__main__":
    main()
