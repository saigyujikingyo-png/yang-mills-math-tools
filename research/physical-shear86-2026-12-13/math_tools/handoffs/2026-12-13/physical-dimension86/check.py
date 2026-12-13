#!/usr/bin/env python3
"""Offline checks for round 86, standard library only, no file writes.

The infinite existence theorem in RADIAL.md is checked at the level of
inequalities and identities. No truncated pair is passed off as (D1).
"""
from __future__ import annotations

import cmath
import itertools
import math
import re
from fractions import Fraction as Q
from pathlib import Path


def bounds():
    # RADIAL sections 2 to 5. No construction of 2**(R**5) is needed.
    R = 10**100
    d = 26
    assert Q(2, 13)**13 > Q(1, 10**25)
    # m=10^6 n^2 Taylor and continuation. Use pi < 4, e < 3.
    assert 4 * 4 * 3 * 4 * 1000 < 10**6
    assert 8 * (10**6) + 4 < 10**7
    assert 8 * (10**6) + 4 + 1 + 6 * d < 10**8
    assert (1 + 16) * (8**d) < 60**(10**3)
    # First cell bound. 2^(R^5/27) absorbs all fractional-power overheads.
    assert R**5 - 100 > 26 * (R**5 // 27 + 2)
    assert R**5 // 27 > R**3 + 10**4
    b = Q(3 * 314, 200)
    tv = 1 + 3 / b**3 + 3 / b + Q(9, 2) / b**2
    assert tv / 2 < Q(94, 100)
    assert 2**25 * 4 * 3**16 < 10**16
    # CDF, Taylor and integration by parts bounds.
    assert 1024 * 10**16 + 1 < 2 * 10**19
    assert 2 * (1024 * 10**16 + 1) < 10**22
    assert 36**12 * 4 * Q(4, 3)**12 < 10**24
    assert 2**23 * 10**24 < 10**31
    assert 2 * 10**31 * 10**22 < 10**54
    assert 8 * 4 * 3 < 100
    assert 2 * 16 * 10**22 < 10**25
    # For n>=R, 100/n <= 1/4, n<=2^n, 10^25<2^84.
    assert R**3 > 84 + 19 * R
    # Initial, then both sides. 2^(10^8 n^2-n^3) <= n^-5.
    assert R**2 - 10**8 * R > 5
    assert 2 * Q(10**54 + 1, 4 * R**4) < Q(1, 1000)
    # Equal-weight quadrature's inward margin.
    assert Q(1, 16) - Q(2, 1024) > Q(1, 32)
    assert Q(1, 8 * 32) > Q(1, 1024)
    assert 1 - Q(1, 4) - Q(1, 16) > 0
    # Coefficients in W after spherical averaging and Gaussian integration.
    moment = Q(1)
    for j in range(101):
        assert (4**j * moment * math.factorial(j + 12)
                == Q(math.factorial(2 * j) * math.factorial(12), math.factorial(j)))
        moment *= Q(2 * j + 1, 26 + 2 * j)
    print("RADIAL rational inequalities, W coefficients 0..100 passed")
    print(f"half total variation bound = {tv / 2} < 47/50")


def wilson_z2(lengths, shift, histogram=False):
    """Z_2 Wilson integral using plaquette weights 3 and 1, Haar probability.

    A tree sets V-1 links to +1. Gray order over the remaining links.
    The time generator may carry one or three spatial shifts.
    """
    sites = list(itertools.product(*(range(n) for n in lengths)))
    ids = {x: i for i, x in enumerate(sites)}
    jump = (shift,0,0) if isinstance(shift, int) else shift

    def neighbor(x, axis):
        y = list(x)
        y[axis] = (y[axis] + 1) % lengths[axis]
        if axis == 0 and y[0] == 0:
            for i,h in enumerate(jump, 1):
                y[i] = (y[i] - h) % lengths[i]
        return tuple(y)

    parents = list(range(len(sites)))

    def root(a):
        while parents[a] != a:
            a = parents[a]
        return a

    free = {}
    for x in sites:
        for a in range(4):
            u, v = root(ids[x]), root(ids[neighbor(x, a)])
            if u == v:
                free[(x, a)] = len(free)
            else:
                parents[u] = v
    assert len(free) == 3 * len(sites) + 1
    masks = [0] * len(free)
    faces = 0
    for x in sites:
        for a, b in itertools.combinations(range(4), 2):
            assert neighbor(neighbor(x, a), b) == neighbor(neighbor(x, b), a)
            for link in ((x, a), (neighbor(x, a), b),
                         (neighbor(x, b), a), (x, b)):
                if link in free:
                    masks[free[link]] ^= 1 << faces
            faces += 1
    powers = [3**(faces - h) for h in range(faces + 1)]
    number, parity = powers[0], 0
    counts = [1] + [0]*faces
    for j in range(1, 1 << len(free)):
        parity ^= masks[(j & -j).bit_length() - 1]
        number += powers[parity.bit_count()]
        if histogram:
            counts[parity.bit_count()] += 1
    if histogram:
        return counts
    return Q(number, 1 << len(free))


def seams():
    from functools import lru_cache
    value = lru_cache(None)(wilson_z2)
    checks, strict = 0, 0
    for t, x, y, z in [(1, 2, 1, 1), (1, 2, 2, 1), (1, 2, 1, 3),
                       (2, 2, 1, 1), (1, 3, 1, 1), (1, 3, 2, 1),
                       (2, 3, 1, 1), (1, 4, 1, 1), (1, 5, 1, 1),
                       (1, 6, 1, 1)]:
        box = t, x, y, z
        normal = value(box, 0)
        for m in range(2, x + 1):
            if x % m:
                continue
            alt = x // m, m * t, y, z
            for k in range(1, m):
                if math.gcd(k, m) != 1:
                    continue
                ell = pow(k, -1, m)
                a = value(box, k * x // m)
                b = value(alt, ell * t)
                assert a == b and 0 < a <= min(normal, value(alt, 0))
                checks += 1
                strict += a < min(normal, value(alt, 0))
                if box == (1, 4, 1, 1) and m == 2:
                    print("Z2 shift/unshift for (1,4,1,1), m=2:", a / normal)
    assert strict > 0
    # Generic exact changes of basis.
    for m in range(2, 81):
        for k in range(1, m):
            if math.gcd(k, m) != 1:
                continue
            ell = pow(k, -1, m)
            j = (1 - k * ell) // m
            assert k * ell + j * m == 1
            assert -ell * k - j * m == -1
    print(f"Wilson Z2 Haar integral, {checks} seam identities, {strict} strict two-sided bounds")


def nonzero_cube(N):
    for n in itertools.product(range(-N, N + 1), repeat=3):
        if any(n):
            yield n


def casimir(L):
    # Ewald splitting of the reciprocal fourth-power sum at Mellin time 1.
    pi = math.pi
    V = math.prod(L)
    val = 2 / V - .5
    for n in nonzero_cube(7):
        a = pi * sum((r * x)**2 for r, x in zip(n, L))
        b = pi * sum((r / x)**2 for r, x in zip(n, L))
        val += math.exp(-a) * (1 + a) / a**2
        val += 2 / V * (math.exp(-b) - math.sqrt(pi * b) * math.erfc(math.sqrt(b)))
    return V * val / 2


def oscillators(t, L):
    return math.fsum(
        -math.log1p(-math.exp(-2 * math.pi * t
                              * math.sqrt(sum((r / x)**2 for r, x in zip(n, L)))))
        for n in nonzero_cube(17))


def logtheta(q):
    # Ordinary integer lattice comparison, with no imaginary polar term.
    return 26 * math.log(1 + 2 * math.fsum(math.exp(-math.pi * q * n * n)
                                           for n in range(1, 25)))


def shapes():
    lengths = (.82, 1.03, 1.22, 1.51)
    U = math.prod(lengths)
    results, compare = [], []
    for i, t in enumerate(lengths):
        L = lengths[:i] + lengths[i + 1:]
        V = math.prod(L)
        free = t * casimir(L) + oscillators(t, L)
        det = -math.log(t) + free
        results.append(det)
        d1 = 26 * det - 13 * math.log(U) + sum(logtheta(l*l / U) for l in lengths)
        d2 = 26 * free + logtheta(t / V) + sum(logtheta(t * V / x**2) for x in L)
        assert abs(d1 - d2) < 2e-11
        compare.append(d2)
    assert max(results) - min(results) < 5e-12
    assert max(compare) - min(compare) < 1e-10
    print(f"D14 four axes, Ewald/Fock spread = {max(results)-min(results):.3g}")
    print(f"ordinary theta d=26, four normalized frames spread = {max(compare)-min(compare):.3g}")


def gaussian_shift():
    a, u, t = .81, .89, 1.18
    L = (2.01, 2.26, 3.14)
    for z in [(.23, -.34, .17), (-.15j, .3j, .27j), (0., 0., 0.)]:
        def direct(n):
            p = [2 * math.pi * r / x for r, x in zip(n, L)]
            return cmath.exp(-t * sum(y*y for y in p) / (4*a*u*u)
                             + 1j * sum(y*h for y, h in zip(p, z)))

        def image(n):
            v = [(r*x + h)**2 for r, x, h in zip(n, L, z)]
            return cmath.exp(-a*u*u * sum(v) / t)

        grid = list(itertools.product(range(-10, 11), repeat=3))
        x = sum(map(direct, grid))
        y = math.prod(L) * (a*u*u / (math.pi * t))**1.5 * sum(map(image, grid))
        assert abs(x - y) < 1e-12
    print("B5 gaussian and all lattice images, real and imaginary shifts passed")


def dyadic_round():
    # Exact small simultaneous order rounding. 2D piecewise linear rates.
    n = 142
    weights = [Q((127 * i + 13) % 97 + 1, 101) for i in range(n)]
    orders = [sorted(range(n), key=lambda i: (i * h + 3) % 149)
              for h in (1, 23, 61)]
    rows = []

    def split(indices):
        rows.append(frozenset(indices))
        if len(indices) > 1:
            k = len(indices) // 2
            split(indices[:k])
            split(indices[k:])

    for order in orders:
        split(order)
    q = max(sum(i in row for row in rows) for i in range(n))
    y = weights.copy()
    while True:
        active = [i for i in range(n) if y[i] not in (0, 1)]
        if not active:
            break
        large = [row for row in rows if len(row.intersection(active)) > 2*q]
        assert 2 * len(large) < len(active)
        cols = active[:len(large) + 1]
        A = [[Q(i in row) for i in cols] for row in large]
        pivots = []
        for j in range(len(cols)):
            k = len(pivots)
            lead = next((i for i in range(k, len(A)) if A[i][j]), None)
            if lead is None:
                continue
            A[k], A[lead] = A[lead], A[k]
            scale = A[k][j]
            A[k] = [x / scale for x in A[k]]
            for i in range(len(A)):
                if i != k:
                    A[i] = [x - A[i][j] * z for x, z in zip(A[i], A[k])]
            pivots.append(j)
        free = next(j for j in range(len(cols)) if j not in pivots)
        d = [Q(0)] * len(cols)
        d[free] = Q(1)
        for i, j in enumerate(pivots):
            d[j] = -A[i][free]
        for row in large:
            assert sum(z for z, i in zip(d, cols) if i in row) == 0
        step = min(((1-y[i]) / z if z > 0 else -y[i] / z)
                   for i, z in zip(cols, d) if z)
        for i, z in zip(cols, d):
            y[i] += step * z
        assert min(y) >= 0 and max(y) <= 1
    assert all(abs(sum(y[i]-weights[i] for i in row)) <= 2*q for row in rows)
    worst = max(abs(sum(y[i]-weights[i] for i in order[:j]))
                for order in orders for j in range(n + 1))
    assert worst <= 2*q * (n.bit_length() + 2) + 1
    print("N1 simultaneous order rounding, exact prefix error =", worst)


def markov():
    # Finite cyclic version of the positive kernel in (B2)-(B3).
    n = 9
    weights = (.36, .47, .17)
    F = (0., .39, .51)
    A, eps, c = .78, .058, .65
    noise = [0.] + [.005 * (-1)**min(k, n-k) for k in range(1, n)]
    assert sum(map(abs, noise)) < eps and F[1] < A - eps
    states = [(0, k) for k in range(n)] + [(1, 0), (2, 0)]
    masses = [weights[j] / (n if j == 0 else 1) for j, k in states]
    char = lambda k, x: math.cos(2*math.pi*k*x/n)
    val = [A + 2*c*(1-char(k, 1)) + noise[k] for k in range(n)]
    jump = [eps - sum(noise[k]*char(k, j) for k in range(1, n)) for j in range(n)]
    assert min(jump) > 0

    def matrix(t):
        def entry(l, r):
            j, x = states[l]
            h, z = states[r]
            p2 = 0 if (j == 0) != (h == 0) else 1/(weights[0] if j == 0 else 1-weights[0])
            p3 = 1/weights[j] if j == h else 0.
            result = (1-math.exp(-t*F[1])
                      + (math.exp(-t*F[1])-math.exp(-t*F[2]))*p2
                      + math.exp(-t*F[2])*p3)
            if h == j == 0:
                result += sum(math.exp(-t*val[k])*char(k, x-z)
                              for k in range(1, n)) / weights[0]
            return masses[r] * result
        count = len(states)
        M = [[entry(i, j) for j in range(count)] for i in range(count)]
        assert min(min(row) for row in M) > 0
        assert all(abs(sum(row)-1) < 1e-12 for row in M)
        for shift in range(n):
            trace = sum(M[i][(i+shift) % n if i < n else i] for i in range(count))
            exact = sum(math.exp(-t*z) for z in F)
            exact += sum(math.exp(-t*val[k])*char(k, shift) for k in range(1, n))
            assert abs(trace-exact) < 1e-12
        return M

    P, R, T = matrix(.33), matrix(.67), matrix(1.)
    for i, row in enumerate(T):
        for j, x in enumerate(row):
            assert abs(x - sum(P[i][r]*R[r][j] for r in range(len(T)))) < 1e-12
    print("B3 finite positive kernel, all twists and semigroup passed")


def cubic_bounds():
    vals = []
    for m, a in [(3, Q(6, 5)), (5, Q(2, 5)), (11, Q(13, 200)), (97, Q(1, 1000))]:
        q = a.denominator
        assert 96**q < (a*a*(a+2))**q * m**(4*q - a.numerator)
        vals.append(round(96*m**(float(a)-4) / (float(a)**2*(float(a)+2)), 6))
    assert Q(11, 10) + Q(10, 54) < Q(129, 100)
    assert sum(Q(11, 10)**j / math.factorial(j) for j in range(10)) > 3
    assert sum(Q(1, math.factorial(j)) for j in range(6)) > Q(27, 10)
    assert 24 * Q(129, 100)**2 / 81 < Q(1, 2)
    for side in range(1, 81):
        c = Q(side, 161)
        assert (1+3*c*c) - (Q(1, 4)+6*c*c) == 3*(Q(1, 4)-c*c) > 0
    print("C2 exact integer-power tests, ratios rounded =", vals)
    print("C1 contraction upper =", 24 * Q(129, 100)**2 / 81)



def joint():
    # (R1) with more than one spatial shift. Integer shifts need only
    # fit each original spatial cycle, even for different denominators.
    trials = 0
    for lengths, shift in [((1, 2, 2, 1), (1, 1, 0)),
                           ((1, 2, 3, 1), (1, 1, 0)),
                           ((1, 2, 3, 1), (1, 2, 0))]:
        value = wilson_z2(lengths, shift)
        assert 0 < value <= wilson_z2(lengths, 0)
        for order in itertools.permutations(range(3)):
            modified = list(lengths)
            D = 1
            for i in order:
                d = Q(D * shift[i], lengths[i+1]).denominator
                D *= d
                assert modified[i+1] % d == 0
                modified[i+1] //= d
                modified[0] *= d
            assert math.prod(modified) == math.prod(lengths)
            assert value <= wilson_z2(tuple(modified), 0)
            trials += 1
    print("R1 joint Wilson Z2 shifts with all axis orders passed:", trials)

    for m in range(3, 26, 2):
        unused = set(itertools.product(range(m), repeat=3))
        counts = {n: 0 for n in (1, 6, 8, 12, 24, 48)}
        while unused:
            u = next(iter(unused))
            orbit = {tuple((x*y) % m for x, y in zip(v, w))
                     for v in itertools.permutations(u)
                     for w in itertools.product((-1, 1), repeat=3)}
            assert orbit <= unused
            unused -= orbit
            counts[len(orbit)] += len(orbit)
        bad = lambda b: sum(total for size, total in counts.items() if size % b)
        assert bad(2) == 1
        assert bad(24) == 1 + 13*(m-1)
        assert bad(48) == m**3 - (m-1)*(m-3)*(m-5)
    print("R3 all signed permutation orbits, odd m=3..25 passed")


def aspect():
    def coeff(m):
        r = Q(1, m)
        return ((1-r)*(1-r*r), r*(1-r*r), r*r)

    def norm_factor(m, a):
        c2, c3, c4 = coeff(m)
        assert c2+c3+c4 == 1
        return 96*c4/(a*a*(a+2)) + 24*c3/(a*(a+2)) + 4*c2/a

    for m in range(2, 200):
        assert norm_factor(m, Q(2))/m**2 <= Q(27, 32)
        q = Q(1, m)
        a4, a3 = q**3, q*q*(1-q**3)
        a2, a1 = q*(1-q)*(1-q*q)*(1+2*q), (1-q)*(1-q*q)**2
        assert a1+a2+a3+a4 == 1
        if m >= 8:
            assert (a1+2*a2+3*a3+6*a4)/4 < 1
    ratios = []
    for m, a in [(2, Q(31,20)), (3, Q(2,5)), (5, Q(7,100)),
                 (11, Q(7,1000)), (97, Q(1,100000))]:
        # Bound exp(a log m) by a rational geometric upper remainder,
        # or exact integer powers for the small denominators.
        f = norm_factor(m, a)
        if a.denominator < 2000:
            assert f**a.denominator < m**(4*a.denominator-a.numerator)
        else:
            assert m == 97 and a == Q(1,100000)
            assert 97 < 2**7 and 1-7*a > 0
            assert f/(1-7*a) < m**4
        ratios.append(round(float(f)*m**(float(a)-4), 8))
    v = Q(124, 100)
    assert Q(11, 10) + Q(10, 81) < v
    assert 24*v*v/3**6 + 12*v/3**5 + 4*v/3**4 < Q(1,4)
    print("A5-A8 contractions passed, fixed m ratios rounded =", ratios)


def det_integer(A):
    # Fraction-free elimination for positive definite matrices.
    M = [row[:] for row in A]
    previous = 1
    for s in range(len(M)-1):
        p = M[s][s]
        assert p > 0
        for i in range(s+1, len(M)):
            for j in range(s+1, len(M)):
                d, rem = divmod(p*M[i][j] - M[i][s]*M[s][j], previous)
                assert rem == 0
                M[i][j] = d
        previous = p
    return M[-1][-1]


def gram(rows):
    n = len(rows[0])
    result = [[0]*n for _ in range(n)]
    for row in rows:
        nz = [(i, v) for i, v in enumerate(row) if v]
        for i, a in nz:
            for j, b in nz:
                result[i][j] += a*b
    return result


def hodge():
    # Check W6 and the pinned holonomy determinant at h=1 and h=-1
    # on an open block and a cylinder. Last axis is time.
    for closed, sign in [(False,1), (True,1), (True,-1)]:
        lengths = (2, 2, 2, 3 if closed else 2)
        sites = list(itertools.product(*(range(n) for n in lengths)))
        ids = {x: i for i, x in enumerate(sites)}

        def neighbor(x, a):
            y = list(x)
            y[a] += 1
            if y[a] == lengths[a]:
                if closed and a == 3:
                    y[a] = 0
                else:
                    return None, 1
                return tuple(y), sign
            return tuple(y), 1

        edges = [(x, a) for x in sites for a in range(4)
                 if neighbor(x, a)[0] is not None]
        index = {e:i for i,e in enumerate(edges)}
        tree = set()
        for y in sites[1:]:
            a = max(i for i,v in enumerate(y) if v)
            x = list(y)
            x[a] -= 1
            tree.add(index[(tuple(x),a)])
        assert len(tree) == len(sites)-1
        P = []
        for x, a in edges:
            y, tau = neighbor(x,a)
            row = [0]*len(sites)
            row[ids[y]] += tau
            row[ids[x]] -= 1
            P.append(row[1:])
        d1 = []
        for x in sites:
            for a,b in itertools.combinations(range(4),2):
                y, t = neighbor(x, a)
                z, u = neighbor(x, b)
                if y is None or z is None:
                    continue
                row = [0]*len(edges)
                row[index[(x,a)]] += 1
                row[index[(y,b)]] += t
                row[index[(x,b)]] -= 1
                row[index[(z,a)]] -= u
                d1.append(row)
        H = []
        reserved = set()
        if closed:
            H = [[int(a == 3 and not any(x[:3])) for x,a in edges]]
            reserved.add(index[((0,0,0,lengths[-1]-1), 3)])
        for row in d1 + H:
            pieces = [(P[i], a) for i,a in enumerate(row) if a]
            assert all(sum(a * r[j] for r,a in pieces) == 0
                       for j in range(len(sites)-1))
        all_free = sorted(set(range(len(edges))) - tree)
        free = [i for i in all_free if i not in reserved]
        B = gram([[row[i] for i in free] for row in d1])
        Bplus = gram([[row[i] for i in all_free] for row in d1 + H])
        M = gram(d1 + list(map(list, zip(*P))) + H)
        detB = det_integer(B)
        detP = det_integer(gram(P))
        assert detB == det_integer(Bplus) > 0
        assert det_integer(M) == detB * detP**2
        print("W6", "cylinder" if closed else "open", "sign", sign,
              "det B =", detB, "det P*P =", detP)
    for n in range(3,30):
        for theta in (0., .13, 1.65, math.pi):
            for a in (.017, 1.47, 6.23):
                w = 2*math.asinh(math.sqrt(a)/2)
                exact = 2*(math.cosh(n*w)-math.cos(theta))
                prod = math.prod(a+2-2*math.cos((2*math.pi*j+theta)/n)
                                 for j in range(n))
                assert abs(prod/exact - 1) < 1e-12
                assert exact >= 2*(math.cosh(n*w)-1)
    print("W7 holonomy factors and W1 scalar mode products passed")



def exact_pressure():
    def d2(a, b):
        thermal = math.fsum(-2*math.log1p(-math.exp(-2*math.pi*n*a/b))
                            for n in range(1, 101))
        return -math.log(a)+math.pi*a/(6*b)+thermal

    lengths = (.82, 1.03, 1.22, 1.51)
    U = math.prod(lengths)
    values = []
    for i, t in enumerate(lengths):
        L = lengths[:i] + lengths[i+1:]
        V = math.prod(L)
        for x in L:
            assert abs(d2(t*x, V/x) - d2(V/x, t*x)) < 1e-12
        pair = sum(d2(t*x, V/x) for x in L)
        z = 13*pair + sum(logtheta(x*x/U) for x in lengths)
        series = (13*(pair + 3*math.log(t)+math.log(V)) + logtheta(t/V)
                  + sum(logtheta(t*V/x**2) for x in L))
        assert abs(z - series) < 1e-11
        values.append(series)
    assert max(values)-min(values) < 1e-11
    print("E4-E5 ordinary theta check, four normalized frames spread =",
          f"{max(values)-min(values):.3g}")

    def integral(h, derivative=False):
        step = .00025
        def term(j):
            x = (j+.5)*step
            w = math.sqrt(h+x*x)
            if derivative:
                return -x*x/(2*w*math.expm1(w))
            return -x*x*math.log(-math.expm1(-w))
        return math.fsum(term(j) for j in range(180000))*step/(2*math.pi**2)
    c = math.pi**2/90
    assert abs(integral(0)-c) < 1e-11
    assert abs(integral(0,True)+1/24) < 1e-9
    for h in (.01, .001, .0001):
        assert 0 < (integral(h)-c+h/24)/h**1.5 < .03
    print("E2 massive high-temperature value and slope passed")


def plaquette():
    # Check the sign of the coupling integral on two small ordinary
    # boxes. These tests concern P1, without invoking the large-n error.
    def data(box):
        count = wilson_z2(box, 0, histogram=True)
        N, total = math.prod(box), sum(count)
        def compute(b):
            z = [x*math.exp(-2*b*h) for h,x in enumerate(count)]
            return (math.log(sum(z)/total)/N,
                    2*sum(h*x for h,x in enumerate(z))/(sum(z)*N))
        return compute
    hot, cold = data((1,2,1,1)), data((2,2,1,1))
    left, right, steps = .05, 1.35, 2048
    rates = []
    for j in range(steps+1):
        b = left + (right-left)*j/steps
        rates.append((hot(b)[1], cold(b)[1]))
    for u,v in zip(rates, rates[1:]):
        assert min(v) >= 0 and max(u) <= 12 and u[0] >= v[0] and u[1] >= v[1]
    diff = (hot(left)[0]-cold(left)[0])-(hot(right)[0]-cold(right)[0])
    integral = (right-left)/(3*steps)*math.fsum(
        (a-b)*(1 if j in (0,steps) else 4 if j%2 else 2)
        for j,(a,b) in enumerate(rates))
    assert abs(diff-integral) <= 1e-10
    print("P1 Wilson Z2 action integral sign and endpoints passed")


def links():
    here = Path(__file__).resolve().parent
    n = 0
    for doc in sorted(here.glob("*.md")):
        source = doc.read_text()
        assert source.count(r"\[") == source.count(r"\]"), doc
        assert source.count(r"\(") == source.count(r"\)"), doc
        for item in re.findall(r"\]\(([^ )#]+)", source):
            if "://" not in item:
                assert (doc.parent / item).exists(), (doc.name, item)
                n += 1
    print(f"{n} local references present")


if __name__ == "__main__":
    bounds()
    seams()
    shapes()
    gaussian_shift()
    dyadic_round()
    markov()
    cubic_bounds()
    joint()
    aspect()
    hodge()
    exact_pressure()
    plaquette()
    links()
