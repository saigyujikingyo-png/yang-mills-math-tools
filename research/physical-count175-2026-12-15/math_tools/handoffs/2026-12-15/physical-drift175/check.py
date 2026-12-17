"""ED1–160. Deterministic scalar, transfer, and finite certificate checks only."""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import asinh, comb, exp, log, log1p, pi, sin, sqrt
import os
from pathlib import Path
from random import Random
import re
import subprocess

ROOT = Path(__file__).resolve().parent
RNG = Random(17520261217)


def matrix_product(A, B):
    return tuple(tuple(sum(a*b for a, b in zip(row, column))
                       for column in zip(*B)) for row in A)


def matrix_power(A, k):
    out = ((1, 0), (0, 1))
    for _ in range(k):
        out = matrix_product(out, A)
    return out


def trace(A):
    return A[0][0] + A[1][1]


def transfers():
    # Positive two-state transfer with half on-site potentials. T(s), T(u)
    # need not commute. Integer powers allow an exact Jensen comparison.
    def T(s, a, b, c):
        return ((Q(1, 2**(s*a)), Q(1, 2**(s*b))),
                (Q(1, 2**(s*b)), Q(1, 2**(s*c))))
    count = 0
    for a, c in [(0, 2), (1, 3), (0, 4)]:
        for b in (c, c+1):
            for h, r in [(4, 2), (6, 2), (6, 3), (8, 2), (8, 6)]:
                q = h-r
                for beta, shift, long in product([10, 12], [-1, 1], [9, 11]):
                    U = T(beta, a, b, c)
                    L = T(beta+q*shift, a, b, c)
                    W = T(beta+h*shift, a, b, c)
                    assert matrix_product(U, W) != matrix_product(W, U)
                    Z = trace(matrix_power(L, h))
                    z_mix = trace(matrix_product(matrix_power(W, q), matrix_power(U, r)))
                    assert Z <= z_mix
                    assert z_mix**long <= (trace(matrix_power(W, long))**q
                                           * trace(matrix_power(U, r))**long)
                    assert trace(matrix_power(L, long))**h <= Z**long
                    count += 1
    # A symmetric marked step may have negative spectrum.
    marked = [((1, 2), (2, 1)), ((1, 1), (1, 0)), ((3, 1), (1, 2))]
    for q in [2, 4, 6]:
        for seq in product(marked, repeat=q):
            out, prod = ((1, 0), (0, 1)), 1
            for T0 in seq:
                out = matrix_product(out, T0)
                tq = trace(matrix_power(T0, q))
                assert tq*tq <= trace(matrix_power(T0, 2))**q
                prod *= tq
            assert abs(trace(out))**q <= prod
            count += 1
    print("ED8–24    ", count, "exact noncommuting transfer and marked trace checks")


def marked_gauge():
    # On a periodic two-dimensional Z2 torus the plaquette variables have
    # a single even-parity constraint. Check this on the 2x2 edge complex.
    edge_cases = defaultdict(int)
    for bits in product([0, 1], repeat=8):
        def link(x, y, i):
            return bits[2*((x % 2)*2+(y % 2))+i]
        face = tuple((link(x, y, 0)+link(x+1, y, 1)+link(x, y+1, 0)+link(x, y, 1)) % 2
                     for x, y in product(range(2), repeat=2))
        edge_cases[face] += 1
    assert len(edge_cases) == 8 and set(edge_cases.values()) == {32}
    assert all(sum(case) % 2 == 0 for case in edge_cases)
    # 4x4: every subset of single-plaquette marks, two one-sided events.
    def mass(n, k, bit, b):
        return sum(comb(n-k, j)*b**(n-j-bit*k)
                   for j in range(n-k+1) if (j+bit*k) % 2 == 0)
    count = 0
    for b, bit in product([2, 3, 5], range(2)):
        z, zall = mass(16, 0, bit, b), mass(16, 16, bit, b)
        assert Q(zall, 2**15) <= Q(mass(4, 4, bit, b), 2**3)**4
        for k in range(17):
            assert mass(16, k, bit, b)**16 <= zall**k*z**(16-k)
            count += comb(16, k)
    print("ED8–11    ", count, "two-dimensional Z2 subset checks using parity symmetry")


def thresholds():
    count = 0
    for _ in range(256):
        X = [Q(RNG.randint(-100, 100), 7) for _ in range(16)]
        t = Q(RNG.randint(1, 30), 11)
        m = sum(X, Q(0))/16
        assert 16*max(m-t, 0) <= 48*t*(m > t)+sum(max(x-4*t, 0) for x in X)
        count += 1
    for j in range(20):
        B, u, A = Q(89), Q(13, 37), Q(17, 3)
        t = u/(12*A)
        weight = Q(3, 4)*Q(1, 4)**j
        uj = u*4**j
        vj = B/(uj*uj)
        assert 9*A*t*uj*vj/weight == B
        assert sum(Q(3, 4)*Q(1, 4)**i for i in range(j))+Q(1, 4)**j == 1
        assert t/(Q(1, 4)**j) == uj/(12*A)
        count += 1
    for ell in range(40, 161, 4):
        L, beta, B = 2**ell, ell, ell**4
        target_sq = Q(1, L*beta**2)
        H = 1
        while Q(16*B, H**4) > target_sq:
            H *= 2
        assert H**4 < 256*B*L*beta**2
        assert target_sq/16 < Q(16*B, H**4) <= target_sq
        assert L**4*Q(16*B, H**4) <= Q(L**3, beta**2)
        count += 1
    assert (9/32)**2 < exp(-2)
    print("ED13–54   ", count, "positive-part, layer, and exact work-volume checks")


def currents():
    count = 0
    # Discrete weighted divergence with zero mean on a four-point space.
    prob = [Q(i, 10) for i in (1, 2, 3, 4)]
    mean = lambda x: sum(p*a for p, a in zip(prob, x))
    b, c, h = [2, 4, -2, 1], [3, -2, 1, 4], [-1, 1, 1, -1]
    dw, dr = [1, 1, -1, 0], [4, -2, 4, -3]
    assert mean(dw) == mean(dr) == 0
    for r in range(1, 5):
        norm = signal = c2 = dr2 = Q(0)
        for sample in product(range(4), repeat=r+1):
            i, tail = sample[0], sample[1:]
            p = prob[i]
            for j in tail:
                p *= prob[j]
            avg = lambda x: Q(sum(x[j] for j in tail), r)
            g = avg(c)*dw[i]-b[i]*avg(dr)
            assert avg(c)*b[i]-avg([b[i]*x for x in c]) == 0
            signal += p*(h[i]-mean(h))*g
            norm += p*g*g
            c2 += p*avg(c)**2
            dr2 += p*avg(dr)**2
            count += 1
        assert signal == mean(c)*mean([x*y for x, y in zip(h, dw)])
        assert c2 == mean(c)**2 + (mean([x*x for x in c])-mean(c)**2)/r
        assert dr2 == mean([x*x for x in dr])/r
        assert norm <= 2*(c2*mean([x*x for x in dw])+dr2*mean([x*x for x in b]))
    print("ED55–75   ", count, "rational crossed currents and neutral-work checks")


def poly_product(f, g):
    out = defaultdict(Q)
    for (i, j), a in f.items():
        for (k, l), b in g.items():
            out[i+k, j+l] += a*b
    return dict(out)


def direction(f, a, b):
    # b*d_t - a*d_u, tangent to a*t + b*u.
    out = defaultdict(Q)
    for (i, j), c in f.items():
        if i:
            out[i-1, j] += c*i*b
        if j:
            out[i, j-1] -= c*j*a
    return dict(out)


def polygon_band(poly, a, b, cut):
    out = []
    for x, y in zip(poly, poly[1:]+poly[:1]):
        z = a*x[0]+b*x[1]-cut
        w = a*y[0]+b*y[1]-cut
        if z <= 0:
            out.append(x)
        if z*w < 0:
            out.append(tuple(xx+z*(yy-xx)/(z-w) for xx, yy in zip(x, y)))
    return out


def polygon_integral(poly, f):
    # Exact Green formula: integrate in t, then integrate F(t,u) du over edges.
    total = Q(0)
    for (x, y), (X, Y) in zip(poly, poly[1:]+poly[:1]):
        if Y == y:
            continue
        for (i, j), c in f.items():
            for p in range(i+2):
                P = comb(i+1, p)*x**(i+1-p)*(X-x)**p
                for q in range(j+1):
                    R = comb(j, q)*y**(j-q)*(Y-y)**q
                    total += c*P*R*(Y-y)/((i+1)*(p+q+1))
    return total


def square():
    unit = [(Q(i), Q(j)) for i, j in ((0, 0), (1, 0), (1, 1), (0, 1))]
    # Nonconstant positive Jacobians times test amplitudes vanishing at endpoints.
    J1 = {(1, 0): 1, (2, 0): Q(-2, 3), (3, 0): Q(-1, 3)}
    J2 = {(0, 1): 1, (0, 2): Q(-5, 4), (0, 3): Q(1, 4)}
    P = poly_product(J1, J2)
    count = informative = 0
    for a, b in [(2, 3), (-3, 2), (-1, -2), (1, 0), (0, 2)]:
        area = Q(0)
        shift = {(1, 0): a, (0, 1): b}
        assert all(v == 0 for v in direction(shift, a, b).values())
        S = {k: -v for k, v in direction(P, a, b).items()}
        for l in range(-6, 7):
            poly = polygon_band(unit, a, b, Q(2*l+1, 2))
            poly = polygon_band(poly, -a, -b, Q(1-2*l, 2))
            A = polygon_integral(poly, {(0, 0): Q(1)})
            if not A:
                continue
            assert A > 0
            area += A
            g = {(2, 0): 1, (1, 1): Q(l, 7), (0, 3): Q(3, 2)}
            left = polygon_integral(poly, poly_product(S, g))
            right = polygon_integral(poly, poly_product(P, direction(g, a, b)))
            assert left == right
            informative += left != 0
            count += 1
        assert area == 1
    assert informative >= 15
    print("ED90–95   ", count, "exact polygonal layer integrations,", informative, "nonzero")


def obstacle(y, a):
    # Enumerate contact signs. A certified optimum is piecewise affine
    # between contacts and constant beyond the first and last contact.
    n = len(y)-1
    if max(y)-min(y) <= 2*a:
        z = [(max(y)+min(y))/2]*(n+1)
        return Q(0), z
    for status in product([-1, 0, 1], repeat=n+1):
        contact = [i for i, b in enumerate(status) if b]
        if len(contact) < 2:
            continue
        z = [None]*(n+1)
        for i in contact:
            z[i] = y[i]+a*status[i]
        for i in range(contact[0]):
            z[i] = z[contact[0]]
        for i in range(contact[-1]+1, n+1):
            z[i] = z[contact[-1]]
        for i, j in zip(contact, contact[1:]):
            for t in range(i+1, j):
                z[t] = (z[i]*(j-t)+z[j]*(t-i))/(j-i)
        if any(abs(x-u) > a for x, u in zip(z, y)):
            continue
        p = [(u-x)*n for x, u in zip(z, z[1:])]
        normal = [u-v for u, v in zip([0]+p, p+[0])]
        if any(u*b > 0 or (not b and u) for u, b in zip(normal, status)):
            continue
        primal = sum(t*t/n for t in p)
        dual = 2*sum(t*(b-x) for t, b, x in zip(p, y[1:], y))
        dual -= sum(t*t/n for t in p)+2*a*sum(abs(t) for t in normal)
        assert primal == dual
        return primal, z
    raise AssertionError("No certified active set")


def speed():
    count = 0
    for _ in range(35):
        y = [Q(RNG.randint(-16, 16), 5) for _ in range(5)]
        a = Q(RNG.randint(1, 8), 10)
        E, z = obstacle(y, a)
        coarse = obstacle(y[::2], a)[0]
        fine0 = sum(4*(x-u)**2 for x, u in zip(y, y[1:]))
        assert 0 <= coarse <= E <= fine0
        assert all(abs(u-v) <= a for u, v in zip(y, z))
        assert obstacle(y[::-1], a)[0] == E
        assert obstacle([2*v+7 for v in y], 2*a)[0] == 4*E
        count += 1
    for h in (4, 11, 37, 1000):
        y = [Q(i*h, 4) for i in range(5)]
        ramp, _ = obstacle(y, Q(1))
        spike, _ = obstacle([Q(0), Q(h), Q(0), Q(0), Q(0)], Q(1))
        assert ramp == (h-2)**2 and spike == 8*ramp
        count += 1
    print("ED97–116  ", count, "exact obstacle certificates, reflection, and spike checks")



def translations():
    # A genuinely four-dimensional unit coarse torus with two unobserved
    # copies, and one read copy. Translation is applied to each whole vector.
    G = list(product(range(2), repeat=4))
    def add(x, y):
        return tuple(a ^ b for a, b in zip(x, y))
    e = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    p = [{x: RNG.randint(-7, 9) for x in G} for _ in range(3)]
    vec = []
    for q in p:
        F = {(x, u): q[x]-q[add(x, e[u])] for x in G for u in range(4)}
        assert all(sum(F[x, i] for x in G) == 0 for i in range(4))
        vec.append(F)
    diag = sum(sum(t*t for t in F.values()) for F in vec)
    vals = []
    for y, z in product(G, repeat=2):
        v = sum((vec[0][x, u]+vec[1][add(x, y), u]+vec[2][add(x, z), u])**2
                for x in G for u in range(4))
        vals.append(v)
    assert sum(vals) == len(vals)*diag and len(set(vals)) >= 30
    count = 0
    for s in range(2, 101):
        for k in range(2, s+1):
            n = k+s
            if n % 2:
                continue
            assert Q(n-1, s) <= 2
            assert Q((n-1)*s*(s-1)*k, s*s*(s-1)**2) <= Q(4*k, s)
            assert Q((n-1)*s*(s-1)*k, s**4) <= Q(2*k, s)
            count += 1
    print("ED122–126 ", len(vals), "independent translation pairs,", count, "partner counts")


def exponential_sums():
    # Signed Bernoulli errors correlated with the integrand in ED128.
    worst = 0
    for J in [1, 2, 4, 9, 25, 64, 121, 256, 513]:
        for offset in [0, 1/J, 2]:
            mass = weighted = gsum = 0.
            for i in range(J+1):
                S = 2*i-J
                p = comb(J, i)/(2**J)
                e = exp(S*S/(64*J))
                mass += p*e
                weighted += p*e*(S+J*offset)**2
                gsum += p*e*(2*J+S)
            ratio = weighted/(J*(1+offset**2)+J**2*offset**2)
            worst = max(worst, mass, ratio, gsum/(2*J))
    assert 1 < worst < 1.1
    print(f"ED128–132 27 correlated Bernoulli sums, maximum ratio {worst:.9f}")


def carriers():
    # y(t)=a*(2t-1). Five-point Newton-Cotes quadrature is exact through
    # degree five. No simulated flow or sampled lattice is used here.
    grid = [(Q(i, 4), Q(p, 90)) for i, p in enumerate([7, 32, 12, 32, 7])]
    assert all(sum(p*t**d for t, p in grid) == Q(1, d+1) for d in range(6))
    V, c = 7, 23
    law = [(1, Q(1, 6)), (3, Q(1, 3)), (7, Q(1, 2))]
    rows = []
    for a, w in law:
        C = V+4*a*a
        for t, p in grid:
            H = 2*a*a*t*(1-t)/(c+C)
            R = -a*(1-2*t)/(c+C)
            u = a*t*(1-t)/(c+C)
            rows.append((p*w, H, R, u))
    p = sum(w*Q(a*a, 3*(c+V+4*a*a)) for a, w in law)
    assert sum(w*H for w, H, R, u in rows) == p
    assert sum(w*R for w, H, R, u in rows) == 0
    assert sum(w*(H*H+c*R*R+c*u*u) for w, H, R, u in rows) <= 2*p
    norm_R = sum(w*R*R for w, H, R, u in rows)
    norm_H = sum(w*H*H for w, H, R, u in rows)
    I = sum(w*(-6*(1-2*t))*(2*t-1) for t, w in grid)
    assert I == 2
    count = 0
    for J in [1, 2, 3]:
        loss = r2 = h2 = Q(0)
        for sample in product(rows, repeat=J):
            prob, H, R = Q(1), Q(0), Q(0)
            for w, hh, rr, _ in sample:
                prob *= w
                H += hh
                R += rr
            r2 += prob*R*R
            h2 += prob*H*H
            for t, w in grid:
                xi, R0, f = 6*t*(1-t), -6*(1-2*t), 2*t-1
                source = R0*H-xi*4*R
                loss += prob*w*source*f*I/(1+J*p)
                count += 1
        assert loss == I*I*J*p/(1+J*p)
        assert r2 == J*norm_R
        assert h2 == J*norm_H + J*(J-1)*p*p
    # Key order-statistic estimate, including ties and very different costs.
    for J in [1, 3, 8, 21, 100]:
        for K in [1, 2, 5]:
            support = [(Q(i, 21), Q(3+i%3), Q(3**(i//2))) for i in range(1, 7)]
            q = sum(mu for mu, A, C in support if C <= K*J*A)
            lower = Q(0)
            for mu, A, C in support:
                z = J*sum(p*a/(C+c) for p, a, c in support)
                lower += mu*z/(1+z)
            assert lower >= q*q/(2*(1+2*K))
    print("ED133–138 ", count, "exact joint integrations and 15 tied-quantile tests")


def logsum(x):
    return max(0., x)+log1p(exp(-abs(x)))


def stop_windows():
    # Every complete partition of the equal time mesh, for a nonconstant
    # cubic product. Exact integrals are recomputed in local coordinates.
    def primitive(t):
        return t+t**2/2-t**3/3+t**4/4
    n = 8
    count = 0
    for mask in range(2**(n-1)):
        knots = [0]+[i for i in range(1, n) if mask & (1 << (i-1))]+[n]
        total = local_variance = Q(0)
        b = [1 if (i*5+mask) % 8 < 3 else -1 for i in range(n)]
        for i, j in zip(knots, knots[1:]):
            a, l = Q(i, n), Q(j-i, n)
            # Simpson gives the exact integral of this cubic.
            probe = lambda t: 1+t-t**2+t**3
            mean = (probe(a)+4*probe(a+l/2)+probe(a+l))/6
            assert l*mean == primitive(a+l)-primitive(a)
            total += l*mean
            avg = Q(sum(b[i:j]), j-i)
            var = Q(sum((x-avg)**2 for x in b[i:j]), j-i)
            # Unnormalized primitive of the centered binary observable.
            residuals = [avg-x for x in b[i:j]]
            assert sum(residuals) == 0
            assert -sum(d*x for d, x in zip(residuals, b[i:j]))/(j-i) == var
            assert 1-avg*avg == var
            local_variance += l*var
        assert total == primitive(Q(1))
        assert 0 <= local_variance <= 1-Q(sum(b), n)**2
        count += 1
    # Greedy Vitali selection in finite interval families. Include endpoint
    # overlaps and ties. The union is discretized in unit half-open segments.
    intervals = [(i, j) for i in range(4) for j in range(i+1, 5)]
    for bits in range(1 << len(intervals)):
        subset = [I for i, I in enumerate(intervals) if bits & (1 << i)]
        chosen, union, enlarged = [], set(), set()
        for a, b in sorted(subset, key=lambda I: I[0]-I[1]):
            union.update(range(a, b))
            if any(a <= y and x <= b for x, y in chosen):
                continue
            chosen.append((a, b))
            enlarged.update(range(2*a-b, 2*b-a))
        assert union <= enlarged and len(union) <= 3*sum(b-a for a, b in chosen)
        count += 1
    print("ED139–150 ", count, "complete partitions and interval-family checks")


def wilson_star():
    # Open four-dimensional star: the six positive plaquettes at the origin
    # have independent Haar holonomies after conditioning on the root edges.
    # The probability Haar trace coordinate has even Catalan moments.
    def moment(d):
        if d % 2:
            return Q(0)
        j = d//2
        return Q(comb(2*j, j), (j+1)*4**j)

    def multiply(I, J):
        corners = [x*y for x in I for y in J]
        return min(corners), max(corners)

    def star(beta, order, degree):
        # Truncate e^(beta*x) with |x| <= 1. The coefficient tail is bounded
        # by a geometric series from degree+1 onwards, for every raw moment.
        w = [Q(1)]
        for j in range(1, degree+2):
            w.append(w[-1]*beta/j)
        tail = w[-1]/(1-beta/(degree+2))
        raw = []
        for i in range(order+1):
            a = sum(c*moment(i+j) for j, c in enumerate(w[:-1]))
            assert a > tail
            raw.append((a-tail, a+tail))
        z, Z = raw[0]
        dist = [(Q(1), Q(1))]+[(a/Z, b/z) for a, b in raw[1:]]
        def add(X, Y):
            out = []
            for d in range(order+1):
                pairs = [multiply(X[i], Y[d-i]) for i in range(d+1)]
                out.append(tuple(sum(comb(d, i)*v[j] for i, v in enumerate(pairs))
                                 for j in (0, 1)))
            return out
        signed = [(a, b) if i % 2 == 0 else (-b, -a)
                  for i, (a, b) in enumerate(dist)]
        pair = add(dist, signed)
        # Exact symmetry makes all odd moments zero.
        for d in range(1, order+1, 2):
            assert pair[d][0] <= 0 <= pair[d][1]
            pair[d] = (Q(0), Q(0))
        block = pair
        for _ in range(5):
            block = add(block, pair)
        return [(beta**d*a, beta**d*b) for d, (a, b) in enumerate(block)]

    raw = star(Q(4), 8, 52)
    tighter = star(Q(4), 8, 66)
    text = []
    for d in (2, 4, 6, 8):
        lo, hi = raw[d]
        l2, h2 = tighter[d]
        assert 0 < lo <= l2 <= h2 <= hi
        scale = 10**10
        left, right = int(scale*lo), int(scale*hi)+1
        assert right-left == 1 and Q(left, scale) <= l2 <= h2 <= Q(right, scale)
        text.append(left)
    assert raw[4][0] >= raw[2][1]**2
    assert text == [141001619330, 6383089871563, 509099859940935, 59533044162771285]
    print("SU2 star   floor(10^10 times paired moments 2,4,6,8)", text)


def phase_tables():
    # Rademacher phases remove cross-copy contributions even at zero
    # coordinate separation. Work with integer complex pairs.
    count = 0
    for k in range(2, 9):
        for _ in range(5):
            z = [(RNG.randint(-20, 20), RNG.randint(-20, 20)) for _ in range(k)]
            diagonal = sum(x*x+y*y for x, y in z)
            full = 0
            for signs in product((-1, 1), repeat=k):
                real = sum(ss*x for ss, (x, y) in zip(signs, z))
                imag = sum(ss*y for ss, (x, y) in zip(signs, z))
                full += real*real+imag*imag
                count += 1
            assert full == 2**k*diagonal
    # Exact finite Parseval with four-point roots on all four axes.
    coords = list(product(range(4), repeat=4))
    roots = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    for _ in range(4):
        v = [RNG.randint(-5, 5) for x in coords]
        total = 0
        for freq in coords:
            real = imag = 0
            for u, x in zip(v, coords):
                a, b = roots[sum(i*j for i, j in zip(freq, x)) % 4]
                real += a*u
                imag += b*u
            total += real*real+imag*imag
        assert total == len(coords)*sum(t*t for t in v)
    # Separate zero-mode testing can fail to keep the good sign.
    f_dot_u, f_dot_b = (1, -2), (3, 1)
    signed = [-sum(f_dot_u)*u*b for u, b in zip(f_dot_u, f_dot_b)]
    assert sum(signed) > 0 and -sum(f_dot_u)**2*sum(f_dot_b) < 0
    print("ED151–160 ", count, "independent signs, 4 exact Fourier tables, zero-mode witness")


def diagnostics():
    # Scalar two-level addition; beta is a fixed base point of each family.
    ratios = []
    for k in [16, 32, 64, 96, 128]:
        beta, V = float(k), float(2**(4*k))
        t, w = 2**(-k/2)/beta, beta**-2
        z = V*w*t
        for q in (0., z/2):
            delta = (logsum(-q-z)+logsum(-q+z)-2*logsum(-q))/V
            assert delta > 0.49*w*t
            if q:
                assert log(V*w*w)-q < -1000
        ratios.append(delta/(t*t))
    assert ratios[-1] > 1.e14 and all(x < y for x, y in zip(ratios, ratios[1:]))
    # Maxwell cumulants and dispersion in fixed-shape / elongated limits.
    energies = []
    n = 32768
    for i in [1, 2, 4, 8, 16, 32, 64]:
        y = 2*n*asinh(sin(pi/(i*n)))
        assert abs(y-2*pi/i) < 1.e-7
        energies.append(y)
    assert energies[-1] < .1 and energies[0] > 6
    for colors, L, t in product([1, 3], [8, 16, 32], [1/16, 1/32, 1/256]):
        x = -3*colors*(1-1/L**4)*log1p(-t*t)/2
        assert 0 < x < 2*colors*t*t
    assert abs(8*sin(pi/4)**2-4) < 1.e-14
    assert 2-40*Q(1, 20) == 0
    # Tight balances of the preceding NR round.
    r, d, g = Q(473, 1000), Q(464, 1000), Q(54, 1000)
    assert 2*d-r+g == 2*d-3*r+1 == Q(1, 2)+r-d == Q(509, 1000)
    print(f"Diagnostics rare-phase ratio {ratios[-1]:.6g}, Maxwell YE "
          f"{energies[0]:.6f} to {energies[-1]:.6f}, NR balance 0.509")


def audit():
    tags, links = [], 0
    for path in ROOT.glob("*.md"):
        raw = path.read_text()
        tags.extend(map(int, re.findall(r"\\tag\{ED(\d+)\}", raw)))
        assert raw.count(r"\[") == raw.count(r"\]"), path.name
        assert raw.count(r"\(") == raw.count(r"\)"), path.name
        for link in re.findall(r"\]\(([^)]+)\)", raw):
            assert (ROOT / link.split("#")[0]).is_file(), (path.name, link)
            links += 1
    assert sorted(tags) == list(range(1, 161)), sorted(tags)
    src = (ROOT/"Audit.lean").read_text()
    assert not re.search(r"\b(axiom|admit|sorry|unsafe|native_decide)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.MULTILINE)
    listed = re.findall(r"^#print axioms Drift175\.(\w+)", src, re.MULTILINE)
    assert len(names) == len(set(names)) and names == listed
    print(f"ED1–160    unique equation numbers, {links} local links, {len(names)} Lean declarations")


def lean():
    core = ROOT.parents[3]/"VerifiedCore"
    release = (core/"lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("No local read-only Mathlib cache")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    result = subprocess.run(["elan", "run", release, "lean", "-j2",
                             "-DwarningAsError=true", "Audit.lean"],
                            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, env=env)
    if result.returncode:
        print(result.stdout)
        result.check_returncode()
    deps = re.findall(r"'Drift175\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((name, "") for name in re.findall(
        r"'Drift175\.(\w+)' does not depend on any axioms", result.stdout))
    names = re.findall(r"^theorem (\w+)", (ROOT/"Audit.lean").read_text(), re.MULTILINE)
    assert sorted(name for name, _ in deps) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in deps)
    print(f"Lean 4.32.0 {len(names)} finite scalar lemmas, warnings as errors, axioms checked")


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    for check in [transfers, marked_gauge, thresholds, currents, square, speed, translations,
                  exponential_sums, carriers, stop_windows, phase_tables, wilson_star, diagnostics, audit]:
        check()
    if args.lean:
        lean()


if __name__ == "__main__":
    main()
