"""Read-only rational checks for the independent review. No physical inference."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def files():
    tags = Counter()
    links = 0
    for directory in (ROOT, ROOT.parent / "physical-thin111"):
        for name in directory.glob("*.md"):
            body = name.read_text(encoding="utf-8")
            tags.update(re.findall(r"\\tag\{([AN]\d+)\}", body))
            if directory == ROOT:
                assert body.count(r"\[") == body.count(r"\]")
                assert body.count(r"\(") == body.count(r"\)")
                for target in re.findall(r"\]\(([^)]+\.md)\)", body):
                    assert (name.parent / target).is_file(), target
                    links += 1
    for letter, maximum in (("N", 49), ("A", 17)):
        assert all(tags[letter + str(i)] == 1 for i in range(1, maximum + 1))
    return len(tags), links


def long_axis():
    balances = windows = 0
    for t, X in product((F(1, 7), F(1, 40), F(1, 201)), (F(1, 2), 4, 4096)):
        A = t * X
        for alpha in (F(0), F(3, 7), F(31, 100), F(201, 577)):
            def length_squared(d):
                return (d * t)**2 + X**2 * (d * alpha - round(d * alpha))**2
            # The initial search supplies a rigorous cutoff for the shortest vector.
            witness = min(length_squared(d) for d in range(1, isqrt(int(X/t)) + 3))
            bound = isqrt(int(witness / (t*t)))
            r2, d = min((length_squared(d), d) for d in range(1, bound + 1))
            assert gcd(d, round(d * alpha)) == 1
            assert t*t <= r2 <= 4*A
            u2 = A*A/r2
            smaller, larger = sorted((r2, u2))
            shift2 = A - smaller
            assert shift2 >= 0 and smaller + shift2 == A
            assert smaller * larger / A == A
            assert u2/r2 == A*A/r2**2
            assert A/t**4 == X/t**3
            assert 1/(A*t*t) == (X/t**3)/F(X)**2
            balances += 1
    t = F(1, 101)
    X = t**-6
    assert (t*X)**2/(X/t**3) == 1/t > 1
    for L, R, p, b, k2 in product(range(1, 14), (3, 17, 31),
                  (F(1, 7), F(9, 5)), (F(0), F(3, 2)), (F(0), F(2, 5))):
        if L > R:
            continue
        J = (b + k2)/(2*p)
        threshold = L*p + J/L
        assert threshold**2 - (L*p)**2 - k2 == b + (J/L)**2
        for mul in (F(L, R), F(1), F(R, L)):
            assert L*((R*p)*(F(L, R)) + mul*J/R - L*p) <= J
        windows += 1
    return balances, windows


def projection():
    projectors = grids = lost = 0
    for d in range(1, 17):
        for b in range(d):
            if gcd(b, d) != 1:
                continue
            for k, h in product(((0, 0), (1, -2), (d, 1), (1, d)),
                                ((0, 0), (b, -2*b), (2, 3), (0, b))):
                a1, a2 = b*k[0]-h[0], b*k[1]-h[1]
                phases = Counter((a1*i + a2*j) % d
                                 for i, j in product(range(d), repeat=2))
                step = gcd(d, a1, a2)
                assert phases == Counter({r: d*step for r in range(0, d, step)})
                assert (len(phases) == 1) == (step == d)
                if a1 % d == 0 and a2 % d != 0:
                    lost += 1
                projectors += 1
        for z, L, K in product((1, 2, 5), (1, 3, 7), range(1, 6)):
            u = F(z, d*L)
            near = {j for j in range(d) if any(
                    abs(F(l*j, d)-round(F(l*j, d))) <= u*K
                    for l in range(1, K+1))}
            assert len(near)**2 <= (3*K*K*z)**2
            grids += 1
    assert lost and F(1, 2) % 1 != 0
    return projectors, grids, lost


def heats():
    cases = 0
    for d, L, T, M, z, rho in product((1, 2, 5, 11), (1, 3, 8),
                       (256, 4096), (64, 99, 347), (1, 2, 4), (F(1, 9), F(1), F(7))):
        w, R = d*L, F(T, M)
        b = F(z*z*M*M, T*isqrt(T))
        for r in (z, 2*z):
            u = F(r, w)
            eta = F(r*r*L)/(2*b*R**2)
            q = rho + eta
            s2 = 1 + 2*b*rho*(R/r)**2/L
            xi2 = 2*b*R*R*q/L
            v2 = s2*F(r*w, T)**2
            assert r*r*s2 == xi2
            assert v2 == xi2*F(w, T)**2
            assert u*u*v2/s2 == F(r*r, T)**2
            N = T*T*M*M
            assert s2/(u*u*v2*N) == F(1, r**4*M*M)
            main = s2*r*r/(d*d*v2**2*N)
            assert main == 1/(2*b*q*d**6*L**3)
            grid = s2*v2*r*r/(u**6*d*d*N)
            assert grid == s2**2*w**8/(r*r*d*d*T**4*M*M)
            assert grid <= 2*F(w**8, r*r*d*d*T**4*M*M) + 8*b*b*rho*rho*F(w**6, r**6*M**6)
            secondary = v2/((s2*u*u)**3*N)
            assert secondary == F(w**8, M**2*r**4*T**4)/s2**2
            assert b*(R/r)**2 == F(isqrt(T)*z*z, r*r)
            cases += 1
        # Identical q on both paths fixes v; the only displacement is in W.
        q = rho + 2*z*z*L/(b*R*R)
        xi2 = 2*b*R*R*q/L
        Wscale = (4*z*z-z*z)/xi2
        assert Wscale == F(3*z*z*L)/(2*b*R*R*q)
        assert Wscale <= 1
    return cases


def errors():
    count = 0
    for T, M, z in product((256, 4096, 65536), (33, 181, 999), (1, 2, 4, 8)):
        root = isqrt(T)
        R, b = F(T, M), F(z*z*M*M, T*root)
        base = F(T*T*root, M**4)
        terms = (T/(M*M*z*z*b),
                 b*T**4/(M**6*z**6),
                 F(z*z)/(R*R*b**3),
                 F(T*root)/(M*M*z*z*R*R*b*b))
        assert terms == (base/z**4, base/z**4, base/z**4, base/z**6)
        count += 1
    assert F(5, 2) == 4*F(5, 8)
    assert 4-6*F(5, 8)-6*F(1, 16) == -F(1, 8)
    assert 2*F(1, 16)+2*F(2, 3)-F(3, 2) == -F(1, 24)
    assert 2*(1-F(2, 3)-F(1, 16)) > F(1, 2)
    assert 7*F(6, 7) == 6
    assert 9*F(6, 7)-2-4*F(3, 2) == -F(2, 7)
    return count


def intervals():
    lower, upper, length = F(6, 7), F(16, 17), F(1, 10)
    assert 7 * upper - 6 - 6 * length == -F(1, 85)
    assert upper * F(17, 4) == 4
    # Exponents at all vertices of 6/7 <= j <= 16/17, 4/5 <= k <= j.
    for j in (lower, upper):
        for k in (F(4, 5), j):
            b = 2 - j/4 - 5*k/2
            assert -F(10, 17) <= b <= -F(3, 14)
            assert b + 2*length <= -F(1, 70)
            assert b + 4*k - 2 >= k
            assert b + 4*k - 2 >= F(6, 5) - F(4, 17)
            assert j - 2 - b == 5*j/4 + 5*k/2 - 4
            assert b + j + 6*k - 6 == 3*j/4 + 7*k/2 - 4
            assert 2 - 4*k - 3*b == 3*j/4 + 7*k/2 - 4
            assert max(j-2-b, b+j+6*k-6, 2-4*k-3*b) <= 17*j/4-4
    count = 0
    for M, j, k, z in product((13, 31, 61), range(2, 6), range(2, 6), (1, 2, 8)):
        J, K = j**4, k**2
        T = K**2
        R, b0 = F(T, M), F(M*M, j*k**5)
        b = z*z*b0
        assert b0 * R**2 == F(k**3, j)
        first = F(J, M**2*z**2)/b
        last = F(z**2)/(R**2*b**3)
        middle = b*J*K**6/(M**6*z**6)
        assert first == F(j**5*k**5, M**4*z**4)
        assert middle == last == F(j**3*k**7, M**4*z**4)
        count += 1
    return count


def signs():
    # Let h = exp(-b) be rational. The left and right cumulatives differ in sign.
    for n in range(2, 40):
        h = F(n-1, n)
        assert 1 + h*h - 2*h == (1-h)**2
        assert F(1)-0 > 0 and F(1)-2 < 0
        for t0, t, j in product(range(4), range(4, 8), range(1, 6)):
            # Integral of the negative derivative, checked for a = j*b.
            assert 0 <= h**(j*t0)-h**(j*t) <= j*(h**t0-h**t)
    return 38


def two_scales():
    count = 0
    for j, t, M in product(range(2, 9), range(2, 10), (43, 101, 337)):
        J, T = j**4, t**4
        if J > T:
            continue
        k = min(j*j, t)
        K = k*k
        R = F(T, M)
        first = F(J*K**3, M**4)
        second = F(j**3*k**9, M**4*t*t)
        b = max(F(M**2, K**3), F(M**2, j*k**3*t*t))
        assert b*R**2 >= K
        assert F(J, M*M)/b <= first
        assert b*J*K**6/M**6 == max(first, second)
        assert 1/(R**2*b**3) <= second
        if J >= t*t:
            assert first <= second and second**4 == F(J**3*T**7, M**16)
        else:
            assert second**4 == F(J**21, T**2*M**16)
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    print("tags and local links", files())
    print("area balances and closed windows", long_axis())
    print("projectors, grid bounds and one-coordinate failures", projection())
    print("heat scales and projected errors", heats())
    print("doubling balances", errors())
    print("short interval balances", intervals())
    print("two-scale balances", two_scales())
    print("signed cumulative counterexamples", signs())
