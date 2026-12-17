"""FN164. Finite algebra, sample spectra and physical controls, offline.

The finite checks support the calculations in README.md.  They do not test a
Wilson scaling limit or the analytic compactness and continuation arguments.
"""
import cmath
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import (cos, exp, expm1, factorial, fsum,
                  log, pi, prod, sin, sqrt, tanh)
from pathlib import Path
from random import Random
import re


def near(a, b, tol=2e-11):
    assert abs(a - b) <= tol * max(1, abs(a), abs(b)), (a, b)


def characters(vector):
    return tuple(sum((-1) ** ((a & b).bit_count()) * v
                     for a, v in enumerate(vector))
                 for b in range(len(vector)))


def orbit_tests():
    # Supports of the characters of a single orbit are exactly subgroups.
    subgroups = []
    for mask in range(1, 256, 2):
        members = [x for x in range(8) if mask & (1 << x)]
        if all((a ^ b) in members for a in members for b in members):
            subgroups.append(tuple(int(i in members) for i in range(8)))
    assert len(subgroups) == 16
    feasible = equality = strict = 0
    for d0 in (1, 2):
        for orbits in combinations_with_replacement(subgroups, d0):
            d = tuple(map(sum, zip(*orbits)))
            assert d[0] == d0 and max(d) == d0
            # k is the most significant bit. FN6, all four magnetic readings.
            D = [characters(d[4*k:4*k+4]) for k in (0, 1)]
            if any(min(row) < 0 for row in D):
                continue
            feasible += 1
            for k, upper in enumerate(D):
                assert all(x == 4*y for x, y in
                           zip(characters(upper), d[4*k:4*k+4]))
                for r in product(range(d0 + 1), repeat=4):
                    R = characters(r)
                    if not max(r) or any(abs(y) > x for x, y in zip(upper, R)):
                        continue
                    assert max(r) <= d[4*k]
                    if max(r) == d[4*k]:
                        assert R[0] == upper[0]
                        equality += 1
                    if R[0] < upper[0]:
                        assert d0 == 2 and max(r) == 1
                        strict += 1
                    # At a largest positive frequency §6 has the strict factor 2.
                    assert any(y and 2 * abs(y) >= x for x, y in zip(upper, R))
    assert 0 < strict < equality
    assert any(min(characters(g[4:])) < 0 for g in subgroups)
    print("FN6–13 and §6   orbits, feasible, equal, strict",
          len(subgroups), feasible, equality, strict)


def determinant_tests():
    # Exact moment cancellation for D°, arbitrary non-integral N is permitted.
    roots = [F(1, 3), F(2), F(5, 4)] + [F(1)] * 93
    N = F(749, 8)
    power = lambda k: sum(r ** k for r in roots)
    assert sum(r * (1-r)**2 for r in roots) == (
        (power(1)-N)-2*(power(2)-N)+(power(3)-N))
    for u in (0.01, complex(.3, -.25), complex(-.8, 1.1)):
        w = 1 - cmath.exp(-u)
        b = u - w*cmath.exp(u)
        left = prod((1-w*float(r))*cmath.exp(u*float(r)-b*float(r*(r-1)))
                    for r in roots)
        right = (cmath.exp(float(N)*u)*prod(1-w*float(r) for r in roots)
                 * cmath.exp(float(power(1)-N)*u-b*float(power(2)-power(1))))
        near(left, right)
        near(prod(1-w*w*float(r*r) for r in roots),
             prod(1-w*float(r) for r in roots)*prod(1+w*float(r) for r in roots))
    # A nonconstant angle dependence can survive positive-definiteness.
    # Toeplitz form with first off-diagonals 1 and diagonal 2 is a sum of squares.
    for m in range(2, 31):
        a = [(-1)**j for j in range(m)]
        off = 2*sum(x*y for x, y in zip(a, a[1:]))
        assert 2*m+off == 2 and (m <= 2 or m+off < 0)
    print("FN8, §5        plateau and dyadic identities, Toeplitz forms")


def circle_tests():
    # Orthogonal projection estimates and log windows, including omitted roots.
    rng = Random(164)
    largest = 0.0
    tests = 0
    for n in (5, 7, 12, 31):
        for l in range(24):
            x = 3 + rng.random()
            s = [rng.random()**2 for _ in range(n)] + [1e-6]
            norm = sqrt(fsum(z*z for z in s))
            s = [z/norm for z in s]
            v = [z*(1-1e-4*rng.random()) for z in s[:-1]]+[0]
            if l % 3 == 0:
                v[-2] *= 0.85 if v[-2] < .001 else 1
            epsilon = sqrt(fsum((z-w)**2 for z, w in zip(s, v)))
            assert epsilon**2 <= fsum(z*z-w*w for z, w in zip(s, v))+1e-16

            def residual(data):
                u2, u3, u4 = [fsum(z**j for z in data) for j in (2, 3, 4)]
                a = u3/u4
                r = [z-a*z*z for z in data]
                near(fsum(w*z*z for w, z in zip(r, data)), 0)
                H = fsum(w*w for w in r)
                near(H, u2-u3*u3/u4)
                return H, [w*w/H for w in r], u4, a, r

            h, p, _, _, r = residual(s)
            hv, pv, s4, a, rv = residual(v)
            assert h > 0
            E = epsilon*(1+2/sqrt(s4))
            assert E < sqrt(hv)
            assert sqrt(fsum((z-w)**2 for z, w in zip(r, rv))) <= E
            tv = fsum(abs(z-w) for z, w in zip(p, pv))/2
            assert tv <= 2*E/sqrt(hv)
            rho, delta = .015, .17
            L = epsilon**2*(1+a)**2/(hv*(-expm1(-x*rho/2))**2)
            y = [2*log(z)/x for z in s]
            yv = [2*log(z)/x if z else -1e20 for z in v]
            assert fsum(z for z, u, w in zip(pv, y, yv) if abs(u-w) > rho) <= L
            for b in yv[:-1]:
                for k in range(3):
                    p0 = fsum(p[i] for i in range(k, len(s), 3)
                              if abs(y[i]-b) <= delta)
                    p1 = fsum(pv[i] for i in range(k, len(v), 3)
                              if abs(yv[i]-b) <= delta-rho)
                    assert p0 >= p1-2*E/sqrt(hv)-L
                    tests += 1
            largest = max(largest, tv)
    # Equal weights give H=0 exactly in rational moments.
    for m in range(1, 21):
        s = F(1, m)
        assert m*m*s*s-(m*m*s**3)**2/(m*m*s**4) == 0
    print("FN27           windows, largest observed TV", tests, f"{largest:.7g}")


def quantile_tests():
    # Two populations of equal total mass. A rare part of the plateau is
    # moved into the active band and some active coordinates lose half.
    samples = 0
    for length in (16, 36, 64, 144, 256, 1024):
        frac = F(1, length**3)
        h = length**3 * 2**(2*length)
        n = h*2**(2*length)
        active = F(1, 2*n)
        flat = F(1, 2*h)
        # Multiplicity, original probability, estimated probability, band.
        groups = [(n-n*frac, active, active*(1-frac), True),
                  (n*frac, active, active/2, True),
                  (h-h*frac, flat, flat, False),
                  (h*frac, flat, active, False)]
        assert all(F(m).denominator == 1 for m, _, _, _ in groups)
        assert sum(m*p for m, p, _, _ in groups) == 1
        mass = sum(m*b for m, _, b, _ in groups)
        loss = 1-mass
        assert 0 < loss < 2*frac
        acc = 0
        for m, _, b, _ in sorted(groups, key=lambda row: row[2]):
            acc += m*b
            if acc*4 >= 3*mass:
                quantile = b
                break
        assert quantile == flat
        # Compare b/Q first. Absolute b values may underflow a float.
        retained = [float(b/quantile) <= exp(-sqrt(length))
                    for _, _, b, _ in groups]
        assert retained == [True, True, False, True]
        total = sum(m*b for (m, _, b, _), use in zip(groups, retained) if use)
        assert abs(total-F(1, 2)) <= loss
        tv = sum(m*abs((b/total if use else 0)-(2*p if act else 0))
                 for (m, p, b, act), use in zip(groups, retained))/2
        assert tv <= 4*loss
        for fac in (F(2), F(4, 3), F(1)+F(1, length)):
            tail = sum(m*b for (m, p, b, _), use in zip(groups, retained)
                       if use and p > b*fac)
            assert tail*(fac-1) <= loss
            samples += 1
    print("FN27a          quantile and log-error cases", samples)


def coefficients(m):
    # Literal two copies of each odd fermion. No logarithmic recurrence assumed.
    coeff = [1]+[0]*m
    for factor in range(1, m+1, 2):
        for _ in range(2):
            for j in range(m, factor-1, -1):
                coeff[j] += coeff[j-factor]
    return coeff


def modular_tests():
    # E1 has two positive integer transfer spectra. It is only a two-axis check.
    coeff = coefficients(6000)
    assert coeff[:5] == [1, 2, 1, 2, 4]
    ell = .25
    curves = []
    for x in (3.0, 3.5, 4.0):
        trend = []
        for t in (64, 128, 256, 384):
            mu = [(pi/12-k*pi)/t for k in range(len(coeff))]
            roots = [exp(x*y/2) for y in mu]
            # Sum by degeneracies. Integer multiplicities are never resampled.
            base = [m*z*z for m, z in zip(coeff, roots)]
            Z = fsum(base)
            ref = exp(pi*t/(12*x))*prod(
                (1+exp(-(2*j+1)*pi*t/x))**2 for j in range(6))
            near(Z, ref)
            D = [w*expm1(ell*y)**2 for w, y in zip(base, mu)]
            Dsum = fsum(D)
            xi2 = fsum(w*expm1(x*y/2)**2 for w, y in zip(base, mu))
            p = [w/Dsum for w in D]
            near(Dsum, ref-2*exp(pi*t/(12*(x+ell)))+
                 exp(pi*t/(12*(x+2*ell))), 2e-10)
            phase = fsum(w*cos(y) for w, y in zip(p, mu))+1j*fsum(
                w*sin(y) for w, y in zip(p, mu))
            dual = sum(sign*cmath.exp(pi*t/(12*(x+j*ell+1j)))
                       for j, sign in enumerate([1, -2, 1]))
            near(phase, dual/Dsum, 2e-10)
            # FN23, finite form before taking a limit, at a moving center.
            b = -t*pi/(12*x*x)
            window = [i for i, u in enumerate(mu) if -.21 <= u-b <= .17]
            count = sum(coeff[i] for i in window)
            recover = fsum(p[i]*exp(-x*(mu[i]-b))/expm1(ell*mu[i])**2
                           for i in window)
            near(exp(x*b)*count/Dsum, recover)
            c = fsum(w*z*(1-z) for w, z in zip(base, roots))
            z2 = fsum(w*z*z for w, z in zip(base, roots))
            tvs = []
            for plateau in (0, 10**4, 10**60):
                delta = c/(z2+plateau)
                # Stable form, avoiding subtraction of two enormous plateaux.
                HZ = [w*((1-z)-delta*z)**2 for w, z in zip(base, roots)]
                tail = plateau*delta*delta
                total = fsum(HZ)+tail
                near(total, xi2-c*c/(z2+plateau), 1e-10)
                assert total > 0
                tv = (fsum(abs(w/total-v) for w, v in zip(HZ, p))
                      + tail/total)/2
                tvs.append(tv)
            trend.append((max(tvs), sqrt(t)*max(p), abs(phase)))
        for j in (0, 1):
            assert all(a[j] > b[j] for a, b in zip(trend, trend[1:])), trend
        curves.append((x, trend[0], trend[-1]))
    for x, first, last in curves:
        print(f"FN23, §8 x={x:.1f}   t=64 to 384, TV, scaled atom, phase",
              tuple(f"{v:.6g}" for v in first), tuple(f"{v:.6g}" for v in last))


def phase_tests():
    # FN32a fixed accuracy, with an operator replacing each thermal spectrum.
    rng = Random(328)
    assert F(13, 30**2) < F(1, 8**2)
    count = 0
    for m in (1, 2, 5, 13, 51):
        for equal in (False, True):
            data = [1 if equal else rng.randrange(1, 1000) for _ in range(m)]
            p = [F(j, sum(data)) for j in data] + [F(0)]
            costs = [rng.randrange(1, 1000) for _ in p]
            # Subtract 5 percent and add 5 percent, including a spurious root.
            b = [F(19, 20)*w+F(j, 20*sum(costs)) for w, j in zip(p, costs)]
            distance = sum(abs(a-u) for a, u in zip(p, b))
            assert distance <= F(1, 10)
            order = sorted(range(len(p)), key=b.__getitem__, reverse=True)
            n = next(k for k in range(1, len(order)+1)
                     if sum(b[i] for i in order[:k]) >= F(1, 2))
            assert sum(p[i] for i in order[:n]) >= F(2, 5)
            assert n*sum(w*w for w in p) >= F(4, 25)
            if equal:
                assert n <= m
            for j in range(1, 26):
                for x, v in ((3+1/j, 1), (3+1/j, 2), (4, 1+1/j)):
                    def signal(values):
                        return abs(sum(complex(w)**(1+1j*v/x) for w in values if w))
                    a0, a1 = signal(p), signal(b)
                    assert abs(a0-a1) <= sqrt(13)/3*float(distance)+2e-15
                    if equal:
                        near(a0, 1)
                        assert a1 > 7/8
                    count += 1
    print("FN32a          rank proxies and fixed-precision signals", count)


def bounded_tests():
    # Nonorthogonal nonnegative columns with stationarity given by their weights.
    # The two coordinate axes and a 3-4-5 unit vector allow exact Gram evaluation.
    rows = [(F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5))]
    prior = [F(2, 9), F(4, 9), F(3, 9)]
    gram = [[sum(x*y for x, y in zip(u, v))**2 for v in rows] for u in rows]
    cond = [sum(x*b for x, b in zip(row, prior)) for row in gram]
    C = [[sum(w*r[i]*r[j] for w, r in zip(prior, rows))
          for j in range(2)] for i in range(2)]
    assert C[0][0]+C[1][1] == 1
    assert sum(w*l for w, l in zip(prior, cond)) == sum(x*x for row in C for x in row)
    for t in range(1, 7):
        W = sum(w*(1-(1-l)**t) for w, l in zip(prior, cond))
        direct = sum(prior[u]*prod(prior[v] for v in indices)
                     * (1-prod(1-gram[u][v] for v in indices))
                     for u in range(3) for indices in product(range(3), repeat=t))
        assert direct == W <= t*max(cond)
    for k, t in product((1, 3, 9, 31), (1, 5, 100, 400)):
        w = 1-(1-F(1, k))**t
        assert 0 < w <= min(1, F(t, k))
        if t == 400:
            assert w > F(999, 1000)
    # Two independent endpoint pairs before/after the second-end swap.
    overlap = affinity = F(0)
    for i, j, a, b in product(range(3), range(3), range(2), range(2)):
        w = prior[i]*prior[j]
        amp0, amp1 = rows[i][a]*rows[j][b], rows[i][b]*rows[j][a]
        overlap += w*min(amp0, amp1)**2
        affinity += w*amp0*amp1
    assert affinity == sum(x*x for row in C for x in row)
    assert affinity**2/2 <= overlap <= affinity
    assert 1-F(17, 64) == F(47, 64)
    print("FN32b          nonorthogonal Gram products and flat limits", 6, 16)


def continuous_tests():
    # FN28 boundary algebra, including both signs of a slope gap.
    for x, q, B, v in product((3, 4), (F(0), F(1, 10)), (F(1), F(3)), (1, 5)):
        A = q*x + B
        V = A/x
        for gap in (F(0), F(1, 20)):
            s = 2*q-V-gap
            assert -v*(V-q)-v*(s-q) == v*gap
    # FN34. Integrating each term for exp(-x*y/sqrt(t)) must give
    # exp(c*t/x**2), for general positive t, with a fixed spectral measure.
    for t0, x, c in product((F(1, 3), F(3, 2), F(4)), (F(3), F(7, 2)), (1, -8)):
        rate = x/t0
        for k in range(1, 13):
            integral = F(c**k, factorial(k)*factorial(2*k-1))*factorial(2*k-1)/rate**(2*k)
            assert integral == (c*t0*t0/(x*x))**k/factorial(k)
    # FN33–34.  Exact bounds for small and large y.
    terms = [F(8**k*4**(k-1), factorial(k)*factorial(2*k-1))
             for k in range(1, 5)]
    assert sum(terms[:3])+terms[3]/(1-F(32, 5*8*9)) < 50
    # Elementary enclosures 3 < pi < 22/7 and 5/2 < e < 11/4.
    assert 34**2*F(22, 21) < 36**2
    assert F(17, 15)**3 < 4
    assert 52**2*2*F(11, 4)**7 < 9*1024**2
    assert 2*sqrt(2) < 3
    for x in (1.0, 2.0, 3.5, 4.0):
        v = sqrt(3)*x
        z = complex(x, v)
        near(-8/z**2, (1+1j*sqrt(3))/x**2)
        near(-48/z**4, (6/x**4)/(1+1j*sqrt(3)))
        for j in range(1, 50):
            y = j*x/10
            z = complex(x, y)
            near(1/x**2-(-8/z**2).real, (y*y-3*x*x)**2/(x*x*(x*x+y*y)**2))
            for c in (1, -8):
                for k in range(1, 40):
                    tau = x*k/40
                    H = c/z**2
                    assert H.real+(x-tau)*abs(H.imag)/y <= 1/tau**2+1e-13
    # Direct signed series with rational y. Tail past 70 terms is bounded
    # by a geometric series using the exact monotonically decreasing ratio.
    least = None
    for i in range(1, 49):
        y = F(i, 2)
        values = []
        for c in (1, -8):
            a = F(c)*y
            total = a
            for k in range(1, 70):
                a *= c*y*y/((k+1)*(2*k)*(2*k+1))
                total += a
            ratio = abs(c)*y*y/(71*140*141)
            values.append((total, abs(a)*ratio/(1-ratio)))
        (one, err1), (minus, err8) = values
        lower = (1024*(one-err1)+minus-err8)/(one+err1)
        assert lower > 1000
        least = lower if least is None else min(least, lower)
    print("FN28–34        exact bounds, sampled lower density ratio", float(least))


def controls():
    # True compact Wilson magnetic comparison from C36's preceding paragraph.
    v1, v3 = (1/tanh(pi*j/32) for j in (1, 3))
    affinity = (2*sqrt(v1*v3)/(v1+v3))**2
    assert 0 < affinity**3 < affinity < 1
    # Maxwell controls are finite sums with fixed truncation, no continuum claim.
    def theta(r):
        return fsum(exp(-pi*r*i*i) for i in range(-100, 101))

    def heat(x, y, z, j):
        g, t = 1.25, .5*x*j
        flux = prod((theta(t*g*g*w*w/(x*y*z))*theta(t*w*w/(x*y*z*g*g)))**3
                    for w in (x, y, z))
        modes = ((i/x, k/y, l/z) for i, k, l in product(range(-10, 11), repeat=3)
                 if (i, k, l) != (0, 0, 0))
        osc = -6*fsum(log(-expm1(-2*pi*t*sqrt(i*i+k*k+l*l)))
                      for i, k, l in modes)
        return flux*exp(osc), flux

    stats = {}
    for x in (48, 96):
        for y in (x, 2):
            (k1, f1), (k2, f2), (k3, f3) = (heat(x, y, 1, j) for j in (1, 2, 3))
            stats[x, y] = k1*k1/k2
            assert k1*k3 > k2*k2
            if y == x:
                near(f1*f3/(f2*f2), 64/27, 1e-10)
    near(stats[96, 96]/stats[48, 48], 8)
    near(stats[96, 2]/stats[48, 2], 1)
    # Conditional finite-shape scaling spectrum with a vacuum and a positive root.
    K = lambda a: 1 + 3*exp(-a/2)
    assert K(1)*K(32) > K(16.5)**2 and K(1)*K(3) > K(2)**2
    # C39, a length-six chain with each site pinned to a field -1,0,1
    # in units of beta=log(2). The unnormalised matrices are integer.
    for h in product((-1, 0, 1), repeat=7):
        a, b, c, d = 2**(1-h[0]), 0, 0, 2**(1+h[0])
        for s in h[1:]:
            a, b, c, d = ((4*a+b)*2**(1-s), (a+4*b)*2**(1+s),
                          (4*c+d)*2**(1-s), (c+4*d)*2**(1+s))
        assert a*d-b*c == 4**7*15**6
        p = a+b+c+d
        assert ((a-b-c+d)*p - (c+d-a-b)*(b+d-a-c)
                == 4*(a*d-b*c) > 0)
    print("Controls       compact one/three, Maxwell ratios, Ising chains",
          round(affinity, 7), round(affinity**3, 7), 8, 1, 3**7)


def references():
    here = Path(__file__).resolve().parent
    doc = (here/"README.md").read_text(encoding="utf-8")
    refs = re.findall(r"\]\(([^)# ]+)", doc)
    for name in refs:
        assert (here/name).is_file(), name
    labels = re.findall(r"\\tag\{FN(\d+)\}", doc)
    assert sorted(map(int, labels)) == list(range(1, 35)), labels
    assert doc.count(r"\tag{FN27a}") == 1
    assert doc.count(r"\tag{FN32a}") == 1
    assert doc.count(r"\tag{FN32b}") == 1
    print("README         equation labels, local links", len(labels)+3, len(refs))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    orbit_tests()
    determinant_tests()
    circle_tests()
    quantile_tests()
    modular_tests()
    phase_tests()
    bounded_tests()
    continuous_tests()
    controls()
    references()
