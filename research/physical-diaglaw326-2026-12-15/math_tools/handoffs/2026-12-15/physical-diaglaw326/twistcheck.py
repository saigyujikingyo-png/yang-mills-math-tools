"""Exact, standard-library checks of the finite identities in Twist.md."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, floor, gcd, isqrt, prod
from pathlib import Path
from random import Random
import re

counts = Counter()
rng = Random(475)


def col(i, a, j, b):
    return tuple(i * x + j * y for x, y in zip(a, b))


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def basis(v, shift):
    t, X, y, z = v
    return X + shift*t, X - shift*t if shift else t, y, z


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def check_shifts():
    # Reconstruct the same four physical periods before and after reduction.
    for q in range(2, 34):
        for p in range(-q, q + 1):
            if gcd(p, q) != 1:
                continue
            for j in (-1, 0, 1):
                d = pow(p, -1, q) + rng.choice((-3, 0, 1, 5))*q
                n = (1-p*d)//q
                T = q*q*100
                Y = Q(7*T, 5) + Q(1, 11)
                x = 1 + Q(rng.choice((-2, 0, 3)), T)
                omega = rng.choice(((Q(0), Q(0)), (Q(17, 53), Q(-12, 37)),
                                    (Q(1, q), Q(-7, q)), (Q(109, 61), Q(77, 59))))
                E = (x, Y*Q(p, q)-j*x, *omega)
                F = (Q(0), Y, Q(0), Q(0))
                sign = -j if j else 1
                a = col(d, E, n, F)
                c = col(sign*q, E, -sign*p, F)
                assert det(a, c) == -sign*x*Y
                assert col(p, a, sign*n, c) == E
                assert col(q, a, -sign*d, c) == F
                a, c = basis(a, j), basis(c, j)
                u, V = Y/q, (2 if j else 1)*q*x
                psi = tuple(sign*q*z for z in omega)
                gamma = u/V-j*Q(d, q) if j else Q(d, q)
                xi = tuple(j*q*u/V*z for z in omega)
                assert c == (0, V, *psi)
                assert a == (u, gamma*V, *col(gamma, psi, 1, xi))
                assert det(a, c) == (2 if j else 1)*x*Y
                # Reducing the space period requires changing the time coefficients.
                m = tuple(map(floor, psi))
                newpsi = col(1, psi, -1, m)
                newxi = col(1, xi, gamma, m)
                assert all(0 <= z < 1 for z in newpsi)
                assert a[2:] == col(gamma, newpsi, 1, newxi)
                h, l1, l2 = (rng.randrange(-20, 21) for _ in range(3))
                label = (l1, l2)
                hp = h - dot(m, label)
                assert hp*gamma + dot(newxi, label) == h*gamma + dot(xi, label)
                # A new Bezout solution changes a by a full period.
                da = basis(col(d+q, E, n-p, F), j)
                assert da == col(1, a, sign, c)
                counts["shifted bases" if j else "ordinary bases"] += 1
                counts["both transverse seams nonintegral"] += int(all(newpsi))
                counts["nontrivial coordinate corrections"] += int(any(z % 1 for z in col(1, xi, -1, newxi)))


def check_shapes():
    for J in range(2, 76):
        for t in (Q(1, J), Q(1, 2), Q(1), Q(J+1, 2), Q(J)):
            other = Q(J) if t <= 1 else Q(1, J)
            weight = (1-other)/(t-other)
            assert weight*t + (1-weight)*other == 1
            assert Q(1, J+1) <= weight <= 1
            counts["compact endpoints"] += 1
        s = Q(J + 5, 13)
        a, b = (s/2, s/2), (-J*s/2, J*s/2)
        assert col(J, a, 1, b) == (0, J*s)
        assert a[1]/(J*s) == Q(1, 2*J)
        assert col(-J, (s, -s), 1, (J*s, J*s)) == (0, 2*J*s)
        for off in (0, Q(1, 10**12), Q(1, 3), 1 - Q(1, 10**12)):
            u, v = 2+s, (2+s)*(J+off)
            R = u*(v//u)
            assert R == J*u and v/2 < R <= v
            a, b = (u/2, v/2), (0, v)
            c = col(2, a, -1, b)
            assert c == (u, 0) and det(a[::-1], c[::-1]) == u*v/2
            assert col(2, a, -1, c) == b
            counts["diagonal and half seams"] += 1
    for B in range(2, 33):
        for offset in (-2, 0, 3):
            T = 1600*B**4 + offset
            Y = Q(13*T, 11)
            x = 1 + Q(offset, T)
            for k in (2*B*B, 2*B*B+1, isqrt(T), floor(Y/(2*B*B))):
                target = Y/(k*B), k*B*x
                assert min(*target, Y/B, Y/k, B*x, k*x) >= Q(B, 2)
                for m, n in ((k, B), (B, k)):
                    a, b = (m*x, Y/(m*n)), (Q(0), Y/m)
                    transformed = col(n, a, -1, b)
                    assert transformed == (target[1], 0)
                    assert (a[::-1], transformed[::-1]) == ((target[0], target[1]/n), (0, target[1]))
                    assert det(a, b) == det(a[::-1], transformed[::-1]) == Y*x
                    counts["two paths to one rectangle"] += 1


def elementary(xs, r):
    return sum((prod(y) for y in combinations(xs, r)), Q(0))


def check_counting():
    # A deliberately huge, nonintegral constant disappears before normalization.
    h = 10**500 + Q(1, 17)
    for _ in range(160):
        zs = [Q(rng.randint(1, 25), 13) for _ in range(rng.randint(1, 10))]
        r = rng.randint(1, 25)
        a, b, c = (sum(z**j for z in zs)-h for j in (2*r, 2*r+1, 2*r+2))
        assert a-2*b+c == sum(z**(2*r)*(z-1)**2 for z in zs) >= 0
        counts["second differences"] += 1
    for K in range(1, 8):
        r = K + 1
        epsilon = Q(1, 8*(K*(K+2)+1))
        M = (2*K)**r
        N = 2*M/epsilon
        assert N.denominator == 1 and M-1-N*epsilon <= -N*epsilon/2
        assert 2*K*(K+2)*epsilon < Q(1, 2)
        for values in product(range(K+1), repeat=2):
            # Nonincreasing lists are checked separately over *all* possibilities.
            if values[0] < values[1]:
                continue
            hi, lo = values
            tiny = Q(1, 10**5)
            p = [Q(1)]*lo + [1-tiny]*(hi-lo) + [tiny]*(K+3)
            sums = [sum(x**j for x in p) for j in range(1, K+3)]
            assert all(abs(v-hi) < Q(1, 100) for v in sums)
            assert max(p[K:]) <= 1-Q(1, 2*K+2)
            for j in range(1, K+2):
                assert sum(x**r for x in p[K:]) <= (2*K+2)*(sums[j-1]-sums[j])
            if K <= 4:
                E = elementary([x**r for x in p], r)
                assert E <= sum(x**r for x in p[K:])*sum(x**r for x in p)**(r-1)
                for power in (1, 2, 5):
                    assert 0 <= elementary([x**(r*power) for x in p], r) <= E**power
            counts["power tails"] += 1
        # Stars and bars, listed from high to low including the zero case.
        for cuts in combinations(range(2*K+2), K):
            ends = (-1,) + cuts + (2*K+2,)
            seq = [K-i for i in range(K+1) for _ in range(ends[i+1]-ends[i]-1)]
            assert len(seq) == K+2
            assert any(a == b for a, b in zip(seq, seq[1:]))
            counts["integer lists including zero"] += 1
        assert len(set(range(K, -1, -1))) == K+1


def check_newton():
    for _ in range(300):
        r = rng.randint(1, 6)
        n = rng.randint(0, 9)
        p = [rng.choice((Q(0), Q(1), Q(2, 3), Q(1, 3), Q(1001, 3000))) for _ in range(n)]
        power = r*rng.randint(1, 7)
        sums = [sum((x**(power*j) for x in p), Q()) for j in range(r+1)]
        es = [Q(1)]
        for m in range(1, r+1):
            es.append(sum((-1)**(j+1)*sums[j]*es[m-j] for j in range(1, m+1))/m)
        assert es[-1] == elementary([x**power for x in p], r)
        counts["Newton products"] += 1


def times_linear(a, x):
    result = [Q(0)]*(len(a)+1)
    for i, c in enumerate(a):
        result[i] -= x*c
        result[i+1] += c
    return result


def check_extrapolation():
    # Independently compute the remainder of z^(l-1) by the node polynomial.
    for _ in range(150):
        tiny = Q(1, 10**12)
        pool = (Q(0), tiny, Q(1, 3), Q(1, 3)+tiny, 1-tiny, Q(1))
        M = rng.randint(2, 10)
        length = rng.randint(M, M+25)
        points = rng.choices(pool, k=M)
        signs = [Q(rng.randint(-7, 7), rng.randint(1, 6)) for _ in points]
        poly = [Q(1)]
        for x in set(points):
            poly = times_linear(poly, x)
        rem = [Q(0)]*(length-1) + [Q(1)]
        while len(rem) >= len(poly):
            last = rem[-1]
            offset = len(rem)-len(poly)
            for i, value in enumerate(poly):
                rem[offset+i] -= last*value
            assert rem.pop() == 0
        moments = [dot(signs, (z**j for z in points)) for j in range(1, M+1)]
        target = dot(signs, (z**length for z in points))
        bound = sum(2**i*comb(length-1, i) for i in range(M))
        assert dot(rem, moments) == target
        assert sum(map(abs, rem)) <= bound
        assert abs(target) <= bound*max(map(abs, moments))
        counts["extrapolation by remainders"] += 1


def lagrange(table):
    result = [Q(0)]*len(table)
    for x, value in table.items():
        f = [value]
        for y in table:
            if y != x:
                f = times_linear(f, y)
                f = [v/(x-y) for v in f]
        result = [a+b for a, b in zip(result, f)]
    return result


def check_smoothing():
    tiny = Q(1, 10**12)
    for q in range(1, 6):
        for p in range(q, 2*q+1):
            if gcd(p, q) > 1:
                continue
            for K, denominator in product(range(1, 5), (2, 13, 100)):
                off = Q(1, denominator)
                rho = off**q
                pool = (off, off+tiny, Q(1, 2), Q(2, 3), 1-tiny, Q(1))
                for roots in ([off]*(2*K), [off, off+tiny]*K,
                              rng.choices(pool, k=2*K), [1-i*tiny for i in range(2*K)]):
                    table = {z**q-rho: z**p for z in roots}
                    a = lagrange(table)
                    m = 2*K
                    norm = sum(map(abs, a))
                    assert norm <= 4*(2**m)*rho**(1-m)
                    for t, value in table.items():
                        assert 0 <= t <= 1
                        assert sum(v*t**j for j, v in enumerate(a)) == value
                        assert max(Q(), value - 4*rho)**q <= t**p <= value**q
                    signs = [1]*K+[-1]*K
                    moments = [dot(signs, ((z**q-rho)**j for z in roots)) for j in range(m+1)]
                    smoothed = dot(signs, (z**p for z in roots))
                    assert moments[0] == 0 and smoothed == dot(a, moments)
                    assert abs(smoothed) <= norm*max(map(abs, moments[1:]))
                    counts["fractional powers by Lagrange"] += 1


def check_fourier():
    # Exact roots of unity. For a prime q use the relation 1+z+...+z^(q-1)=0.
    for q in (2, 3, 5, 7, 11):
        for dim in (1, 2):
            group = list(product(range(q), repeat=dim))
            for instance in range(3):
                slopes = (1, rng.randint(0, q-1))
                mesh = {x: x if dim == 2 else tuple(x[0]*s for s in slopes) for x in group}
                rows = [((rng.randint(-25, 25), rng.randint(-25, 25)), rng.randint(-20, 20))
                        for _ in range(40)]
                rows.extend([((0, 0), 2**100), ((0, 0), -2**100), ((q, 2*q), 11)])
                samples = {}
                for g in group:
                    sample = [0]*q
                    for L, b in rows:
                        sample[dot(L, mesh[g]) % q] += b
                    samples[g] = sample
                total = 0
                for r in group:
                    inv = [0]*q
                    for g in group:
                        k = dot(r, g)
                        for l, value in enumerate(samples[g]):
                            inv[(l-k) % q] += value
                    assert len(set(inv[1:])) == 1
                    real = inv[0]-inv[1]
                    assert real % len(group) == 0
                    folded = sum(b for L, b in rows if
                                 (tuple(t % q for t in L) if dim == 2 else (dot(L, slopes) % q,)) == r)
                    assert real == len(group)*folded
                    total += abs(folded)
                    counts["Fourier coefficients"] += 1
                assert total <= sum(abs(b) for _, b in rows)
                counts["finite transverse grids"] += 1


def check_distances():
    for q in range(1, 76):
        half = Q(1, 2*q)
        for u, v in product((half, Q(-1, 19), Q(11, 7), 1-half), repeat=2):
            dx, dy = (z - Q(floor(z*q+Q(1, 2)), q) for z in (u, v))
            distance2 = dx*dx + dy*dy
            assert distance2 <= Q(1, 2*q*q)
            if u == v == half:
                assert distance2 == Q(1, 2*q*q)
            for a, b in ((q, 1), (3, -2), (0, 0)):
                phase = a*dx+b*dy
                angle = phase-floor(phase+Q(1, 2))
                assert angle**2 <= (a*a+b*b)*distance2
            counts["transverse distances"] += 1


def check_links():
    page = Path(__file__).with_name("Twist.md")
    s = page.read_text(encoding="utf-8")
    for link in re.findall(r"\]\(([^()\n]+\.md)\)", s):
        assert (page.parent / link).is_file(), link
        counts["local links"] += 1
    labels = [int(x) for x in re.findall(r"\\tag\{([0-9]+)\}", s)]
    assert labels == list(range(1, 24)), labels
    assert s.count(r"\[") == s.count(r"\]")
    assert s.count(r"\(") == s.count(r"\)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Checks require assertions enabled.")
    for check in (check_shifts, check_shapes, check_counting, check_newton,
                  check_extrapolation, check_smoothing, check_fourier, check_distances, check_links):
        check()
    print("All checks passed")
    for name, n in sorted(counts.items()):
        print(name, n)
