#!/usr/bin/env python3
"""Deterministic, standard-library checks of NA. No production samples."""
import argparse
from collections import defaultdict
from cmath import exp as zexp, phase
from fractions import Fraction as Q
from itertools import combinations, product
from math import asinh, comb, cos, exp, log, pi, prod, sin, sqrt, tanh
import os
from pathlib import Path
from random import Random
import re
import subprocess

HERE = Path(__file__).resolve().parent
RNG = Random(1930319)
STEPS = ((1, 0), (0, 1), (0, 0), (0, 0))


def ends(e):
    t, x, d = e
    u, v = STEPS[d]
    return (t, x), (t+u, x+v)


def face(t, x, i, j):
    ti, xi = STEPS[i]
    tj, xj = STEPS[j]
    return ((t, x, i), (t+ti, x+xi, j), (t+tj, x+xj, i), (t, x, j))


def geometry():
    # Projection to (t,x) retains the direction of each y or z edge.
    examined = hit = partial = shared = gaps = interiors = 0
    for L0, L1, left, right in product((-6, -3), (3, 6), (-9, -4), (4, 9)):
        def state(e):
            vertices = ends(e)
            inside = all(L0 <= t <= L1 and left <= x <= right for t, x in vertices)
            if not inside:
                return 0
            if any(L0 < t < L1 and left < x < right for t, x in vertices):
                return 1
            horiz = any(all(t == q for t, _ in vertices) for q in (L0, L1))
            vert = any(all(x == q for _, x in vertices) for q in (left, right))
            assert horiz or vert
            return 2 if horiz else 3
        for t, x, (i, j) in product(range(L0-2, L1+2), range(left-2, right+2),
                                    combinations(range(4), 2)):
            sample = face(t, x, i, j)
            tags = [state(e) for e in sample]
            examined += 1
            if 1 in tags:
                assert 0 not in tags
                hit += 1
        # With an untruncated row there are active edges outside the rectangle.
        assert state((0, right+3, 2)) == 0
        partial += 1

    for b, m, p in product((1, 2, 4), (2, 3), (1, 2, 4)):
        bands = []
        for side, j in product((-1, 1), range(m)):
            start = 8+j*(b+3)*4
            bands.append(sorted(side*(start+4*q) for q in range(b+2)))
        for pair in combinations(bands, 2):
            a, bnd = sorted(pair)
            assert a[-1]+8 <= bnd[0]
        times = sorted(t for band in bands for t in band)
        X = [side*(8+16*l) for side, l in product((-1, 1), range(p))]
        lo, hi = min(X), max(X)
        cuts = {(t, x, d) for t, x, d in product(times, range(lo, hi+1), (1, 2, 3))
                if x < hi or d != 1}
        walls = {(t, x, d) for t, x, d in product(range(min(times), max(times)+1), X, (0, 2, 3))
                 if t < max(times) or d != 0}
        def near(e):
            return [z for z in X if min(abs(x-z) for _, x in ends(e)) <= 2]
        public = {e for e in cuts if near(e)}
        for e in public:
            z, = near(e)
            assert max(abs(x-z) for _, x in ends(e)) <= 3
        common = walls & cuts
        assert common <= public and len(common) == 2*len(times)*len(X)
        shared += len(common)
        active, B = cuts-public, walls-public
        assert active.isdisjoint(B)
        for e in active:
            assert min(abs(x-z) for _, x in ends(e) for z in X) >= 3
            gaps += 1
        sampled = set()
        for band in bands:
            block = {e for e in B if all(band[0] <= t <= band[-1] for t, _ in ends(e))}
            assert sampled.isdisjoint(block)
            sampled |= block
            for l in range(p):
                r = 8+16*l
                for e in active:
                    t, x, _ = e
                    if t in band[1:-1] and all(-r <= y <= r for _, y in ends(e)):
                        assert -r < x < r and t != band[0] and t != band[-1]
                        interiors += 1
        assert sampled < B
    print("NA3–7     ", examined, "projected faces,", hit, "internal contacts,", shared,
          "common edges,", gaps, "gaps,", interiors, "row restrictions,", partial, "overruns")


def law(n):
    v = [RNG.randrange(1, 20) for _ in range(n)]
    return [Q(x, sum(v)) for x in v]


def weights():
    cnt = 0
    for q in (2, 4, 6, 8):
        for n in (2, 4, 8):
            for _ in range(6):
                a = law(q)
                b = a[::-1]
                K = [law(n) for _ in range(q//2)]
                K += [r[::-1] for r in K[::-1]]
                p = [sum(a[j]*K[j][x] for j in range(q)) for x in range(n)]
                d = sum(abs(x-y) for x, y in zip(p, p[::-1]))/2
                V = sum((a[j]-b[j])*(a[k]-b[k])*min(K[j][x], K[k][x])
                        for j, k, x in product(range(q), range(q), range(n)))
                direct = Q()
                for x in range(n):
                    nodes = sorted({Q()} | {row[x] for row in K})
                    for l, u in zip(nodes, nodes[1:]):
                        level = sum(a[j]-b[j] for j in range(q) if K[j][x] > l)
                        direct += (u-l)*level**2
                assert V == direct >= 0
                for L in (Q(1, 4), Q(1), Q(3, 2), Q(4)):
                    hi = sum((a[j]*K[j][x] for j, x in product(range(q), range(n))
                              if K[j][x] > L*p[x]), Q())
                    opp = sum((b[j]*K[j][x] for j, x in product(range(q), range(n))
                               if K[j][x] > L*p[-x-1]), Q())
                    assert hi == opp and max(Q(), 2*d-2*hi)**2 <= 2*L*V
                    cnt += 1
    print("NA8–9     ", cnt, "threshold overlap and paired centre tails")


class Table:
    """Integer masses. Each conditional density is a rational ratio of marginals."""
    def __init__(self, masses):
        self.data = masses
        self.indices = {}

    def mass(self, w, ids):
        ids = tuple(sorted(set(ids)))
        if ids not in self.indices:
            out = defaultdict(int)
            for u, weight in self.data.items():
                out[tuple(u[k] for k in ids)] += weight
            self.indices[ids] = out
        return self.indices[ids][tuple(w[k] for k in ids)]

    def cond(self, w, v, c):
        return Q(self.mass(w, c+v), self.mass(w, c))

    def ratio(self, w, v, x, c):
        return self.cond(w, v, c+x)/self.cond(w, v, c)


def bayes():
    # S,B,D0,...,D(n-1),Y. D0 alone and the two common arguments screen Y.
    count = broken = 0
    for n in (2, 3, 4):
        for _ in range(9):
            S, B, D, Y = (0,), (1,), tuple(range(2, 2+n)), (2+n,)
            base = {u: RNG.randrange(1, 29) for u in product(range(2), repeat=n+2)}
            local = {u: RNG.randrange(1, 17) for u in product(range(2), repeat=3)}
            def joint(w):
                r = local[w[:3]]
                return base[w[:-1]]*(r if w[-1] else 17-r)
            P = Table({w: joint(w) for w in product(range(2), repeat=n+3)})
            for w in P.data:
                J = P.ratio(w, D, B, S)
                H = [P.ratio(w, Y, (j,)+B, S) for j in D]
                exact = P.ratio(w, Y, D+B, S)
                assert H[0] == exact
                broken += int(H[-1] != exact)
                r = P.ratio(w, Y, B, S)
                L = P.cond(w, D, S)/prod(P.cond(w, (j,), S) for j in D)
                left = P.cond(w, D, S+B+Y)/prod(P.cond(w, (j,), S+B+Y) for j in D)
                singles = prod(P.ratio(w, (j,), B, S) for j in D)
                assert left == J * L * r**(n-1) / (singles*prod(H[1:]))
                count += 1
    assert broken > 0
    print("NA10–12   ", count, "screened atoms,", broken, "wrong outer anchors detected")


def local_rectangles():
    # Public S, end faces F0,F1, outer pair V0,V1, inner pair W0,W1,
    # two active coordinates per row (A0,A1,I0,I1), and exterior O.
    # For an inner rectangle I depends only on its own W,F,S. For an outer
    # rectangle (A,I) depends only on its own V,F,S via the hidden W.
    total = evidence = 0
    S, F, V, W, A, I, O = (0,), (1, 2), (3, 4), (5, 6), (7, 8), (9, 10), (11,)
    columns, R, D = W+V, A+I+F, A+I
    def factors():
        return {u: RNG.randrange(1, 9) for u in product((0, 1), repeat=3)}
    def bit(table, args, x):
        r = table[args]
        return r if x else 9-r
    base = {u: RNG.randrange(1, 49) for u in product((0, 1), repeat=6)}
    inn, out, hidden = factors(), factors(), factors()
    def mass(w):
        t = base[w[:5]+w[-1:]]
        for j in range(2):
            a = w[0], w[F[j]], w[V[j]]
            b = w[0], w[F[j]], w[W[j]]
            t *= bit(hidden, a, w[W[j]])*bit(out, a, w[A[j]])*bit(inn, b, w[I[j]])
        return t
    P = Table({w: mass(w) for w in product((0, 1), repeat=12)})
    accum = [Q() for _ in range(8)]
    for w, weight in P.data.items():
        baseline = P.cond(w, columns, S)
        L = baseline/prod(P.cond(w, B, S) for B in (W, V))
        Lh = P.cond(w, columns, S+R)/prod(P.cond(w, B, S+R) for B in (W, V))
        assert P.ratio(w, R, columns, S) == Lh/L*prod(P.ratio(w, R, B, S) for B in (W, V))
        assert P.ratio(w, R, columns, S+O)/P.ratio(w, R, columns, S) == (
            P.ratio(w, R, O, S+columns)/P.ratio(w, R, O, S))
        for j, (B, T, rem) in enumerate(((W, I, A), (V, D, ()))):
            cond_local = Q(1)
            for a in range(2):
                args = w[0], w[F[a]], w[B[a]]
                if j == 0:
                    phi = Q(bit(inn, args, w[I[a]]), 9)
                else:
                    phi = Q(bit(out, args, w[A[a]]), 9)*sum(
                        Q(bit(hidden, args, h)*bit(inn, args[:2]+(h,), w[I[a]]), 81)
                        for h in (0, 1))
                cond_local *= phi
            assert cond_local == P.cond(w, T, S+B+F) == P.cond(w, T, S+B+F+O)
            alpha = prod(P.cond(w, (d,), S) for d in T)
            score = cond_local/alpha
            J = P.ratio(w, T, B+O, S)
            lift = P.ratio(w, T, F, S+B+O)
            residual = P.cond(w, T, S)/alpha
            assert score == J*lift*residual
            mid = P.ratio(w, T, B, S+F)
            assert mid == score/(P.cond(w, T, S+F)/alpha)
            before = P.ratio(w, F, B, S)
            extra = P.ratio(w, rem, B, S+F+T)
            assert P.ratio(w, R, B, S) == before*mid*extra
            for z, ratio in enumerate((score, before, extra, lift)):
                accum[4*j+z] += weight/ratio
            evidence += int(P.cond(w, T, S+F)/alpha != 1)
            total += 1
    assert all(v == sum(P.data.values()) for v in accum) and evidence
    print("NA13–20   ", total, "positive two-band atoms with hidden walls,", len(accum),
          "normalizations,", evidence, "nontrivial denominator replacements")


def subsets():
    cnt = tails = 0
    for m in range(2, 8):
        for k in range(1, min(4, m)+1):
            for w in product(range(2), repeat=m):
                low = sum(w)
                can_fail = any(all(w[a] for a in ids) for ids in combinations(range(m), k))
                assert (low >= k) == can_fail
                cnt += 1
    for m, k, a in product((4, 8, 16, 32, 64, 128), (1, 2, 4, 8), range(1, 16)):
        q = Q(a, 16)
        mu = m*q
        if mu < 2*k:
            continue
        fail = sum(comb(m, j)*q**j*(1-q)**(m-j) for j in range(k))
        assert 1-(1-fail)**2 <= 2*fail <= 8/mu
        tails += 1
    for n in (4, 8, 16, 64, 256):
        # m=n^4, k=n^2, η=1/n. A strict contradiction to two low subsets.
        m, k, U, s = n**4, n**2, n**12, n**6
        for b in range(1, 9):
            assert 2*k*(Q(b, 2)-Q(1, n))*U < (b*k-1)*U-12*b*k*s
            assert 2*k*n*n/m == 2
            assert b*m*m*U == b*n**20
    # Mixture without a per-label lower bound leaves only 1/2 rate.
    assert sum(Q(1, 2)*x**64 for x in (0, 1)) == Q(1, 2)
    pairs = hidden = 0
    # b=4. All equal-size subsets are tested using their exact minimal scores.
    # The largest entries may not compensate for two sides of strictly positive loss.
    rows = []
    for z in product((-3, 0, 1, 2, 9), repeat=4):
        lo = tuple(min(sum(s) for s in combinations(z, k)) for k in range(1, 5))
        loss = sum(min(2, max(0, 2-x)) for x in z)
        rows.append((lo, loss, sum(x < 2 for x in z)))
    for (a, x, u), (b, y, v) in product(rows, repeat=2):
        if min(x, y) > 2:
            k = min(u, v)
            assert k and a[k-1]+b[k-1] < 4*k-2
            hidden += int(a[-1]+b[-1] >= 4*len(a)-2)
        elif all(s+t >= 4*k-2 for k, (s, t) in enumerate(zip(a, b), 1)):
            assert x <= 2 or y <= 2
        pairs += 1
    assert pairs == 5**8 and hidden
    print("NA15–17   ", cnt, "subset patterns,", tails, "exact binomial bounds,",
          pairs, "loss pairs,", hidden, "missed by full subsets")


def caps():
    # T changes the exterior distribution. R inside the enlarged frame
    # depends on the cap, original column and extension, not on T.
    T, C, G, V, E, R = ((j,) for j in range(6))
    cnt = diff = 0
    for seed in range(1, 5):
        base = {}
        for w in product((0, 1), repeat=6):
            t, c, g, v, e, r = w
            side = 1+seed*t+3*(v == t)+2*(g == t)+e*(1+c+t)
            inner = 1+seed*(v == r)+2*(g == r)+3*(e == r)+c*r
            base[w] = side*inner
        P = Table(base)
        S = Table({w: n*(1+5*w[0]) for w, n in base.items()})
        for L in (P, S):
            charge = Q()
            for w, n in S.data.items():
                capped = S.ratio(w, R, V+E, T+C+G)
                old = S.ratio(w, R, V, T+C)
                assert capped == old*S.ratio(w, R, G+E, T+C+V)/S.ratio(w, R, G, T+C)
                inc = P.cond(w, R, T+C+G)/L.cond(w, R, C+G)
                assert L.ratio(w, R, V+E, C+G) == capped*inc
                charge += n/inc
                diff += P.cond(w, R, C+G) != S.cond(w, R, C+G)
                cnt += 1
            assert charge == sum(S.data.values())
    assert diff
    print("NA20      ", cnt, "cap projections under ordinary and selected laws,", diff,
          "unequal outer marginals")


def masks():
    count = 0
    for p, q in product((2, 3), (2, 3, 5)):
        alpha = Q(1, 1024)
        full = q**p
        for w in product(range(q), repeat=p+1):
            A, B = w[0], w[1:]
            F = tuple((x-A) % q for x in B)
            assert all((x-a) % q == A for x, a in zip(B, F))
            # F is given. Conditioned on A, B is determined on this main branch.
            # With independent contamination all entries are positive.
            hit = (1-alpha)*full+alpha
            each = (1-alpha)*q+alpha
            same = (1-alpha)*q**(p-1)+alpha
            joint = hit/same
            cond_corr = hit/each**p
            assert joint == each**p*cond_corr/same and joint <= q
            assert hit > each and same > 1 and joint < each**p
            assert Q(full, q**(p-1)) == q
            count += 1
    print("NA19      ", count, "endpoint masks and strictly positive contamination")


def mirror():
    d = Q(1, 512)
    slots = moved = 0
    for H, scale, size in product((d/128, d/256, d/1024), (1, 2, 5, 31), (1, 2, 4)):
        gap, B0 = H/scale, H*size
        a = gap/8
        left, wall, right = Q(), (H-gap)/2, H
        v0 = 4*(H+B0)
        for v, s, t in product((v0, 2*v0, -v0, -2*v0), (-a, Q(), B0/4, B0),
                               (-a, Q(), B0/2, B0)):
            pad = gap/32
            intervals = sorted(((left-s-pad, wall-s+pad),
                                (wall+gap-pad, right+pad),
                                (v+left-t-pad, v+wall-t+pad),
                                (v+wall+gap-pad, v+right+pad)))
            circ = intervals + [(intervals[0][0]+1, intervals[0][1]+1)]
            holes = [b[0]-a0[1] for a0, b in zip(circ, circ[1:])]
            assert min(holes) >= gap/2
            assert sum(holes)+sum(r-l for l, r in intervals) == 1
            slots += 1
        for u, w, sign, t, x in product((-d, Q(), d), (-d, Q(), d), (-1, 1),
                                          (-Q(1, 32), Q(1, 32)), (-B0, H+a)):
            dt, dx = u-w, u+w
            assert dt+dx == 2*u and dt-dx == -2*w
            projected = Q(1, 2)-t+dt+sign*(x+dx)
            assert Q(3, 8) < projected < Q(5, 8)
            moved += 1
    # The unshifted Gram is positive. Shift before squaring can have either sign.
    v = (1, -1, 1, -1)
    assert sum(x*x for x in v) == 4
    assert sum(v[j]*v[(j+1) % 4] for j in range(4)) == -4
    # The affine part in each variable can be large yet is fixed by 3 real points.
    nodes = (Q(-1), Q(0), Q(1))
    for a, b, c, d0 in product(range(-2, 3), repeat=4):
        def P(x, y):
            return a+b*x+c*y+d0*x*y
        x = Q(7, 11)
        y = sum(P(z, z)*prod((x-u)/(z-u) for u in nodes if u != z) for z in nodes)
        assert y == P(x, x)
    print("NA22–26   ", slots, "four-slot orders,", moved,
          "diagonal translations, 625 affine corrections")


def complex_bounds():
    checks = lens = 0
    for j in range(1, 64):
        x = j/256
        assert 2*x/(1+x*x) <= 2*x
        for k in range(-95, 96):
            z = zexp(1j*k*pi/192)
            assert (2*z/(1+z*z)).real >= 1-1.e-12
            z = 1j*k/96
            assert abs((2*z/(1+z*z)).real) < 1.e-14
            assert abs((x*x-z*z).imag) < 1.e-14
            checks += 1
    # Inverse disc map and tapered widths. Values in these checks are chosen
    # for the elementary angle relations alone, not numerical physical constants.
    C1, C2 = 2, 6
    d1 = 1.e-7
    for H, k, j in product((1.e-13, 1.e-10, 1.e-4, 1.e-3),
                            range(-48, 49), range(12)):
        power = 1-C2*H
        w = (2.**(-j))*zexp(1j*pi*k/96)
        z = d1*w**power/(1+w**(power/2))
        assert abs(phase(z)) < pi/2-C1*(H+sqrt(abs(z)))
        b = max(H, sqrt(abs(z)))
        D = b+H/16
        assert abs(phase(D-z)) <= 4*sqrt(abs(z))
        xi = z/(D-z)
        assert xi.real > 0 and abs(D*xi/(1+xi)-z) < 1.e-20
        lens += 1
    # Rational lower comparison for each positive logarithm in the slit potential.
    for n, j in product(range(1, 65), range(25)):
        w, t = Q(n, 1024), Q(1, 8)+Q(j, 576)
        a, b = (w+t)*(1-t*w), (t-w)*(1+t*w)
        assert a-b == 2*w*(1-t**2)
        assert 2*(a-b)/(a+b) > 10*w
    # Basic finite Fourier test of the integral and mirrored norm bound.
    dr = 1/64
    for omega in (-10, -5, -1, 0, 1, 5, 10):
        for x in (-1., 0., 2.):
            def gaussian(y):
                return exp(-(y-x)**2)*zexp(-1j*omega*y)
            value = dr*sum(gaussian(j*dr) for j in range(-768, 769))
            exact = sqrt(pi)*exp(-omega**2/4)*zexp(-1j*omega*x)
            assert abs(value-exact) < 1.e-12
    print("NA26–30   ", checks, "half-disc checks,", lens,
          "tapered coordinates, 1600 slit ratios, 21 Fourier integrals")


def barrier():
    examples = 0
    for n in (1, 2, 3, 5, 8, 16, 27, 64):
        for j in range(17):
            v = Q(j, 16)
            upper = sum(comb(2*n-1, k)*v**k*(1-v)**(2*n-1-k)
                        for k in range(n, 2*n))
            if v >= Q(1, 2):
                assert Q(1, 2) <= upper <= 1
            else:
                assert 0 <= upper < Q(1, 2)
            assert upper <= (9*v)**n
            examples += 1
    for a, p in product(range(1, 8), range(2, 50)):
        U = 2*a*p**4
        assert a*p**3-U//p == -a*p**3
    # Complex argument uses |1-exp(-z/g)|<=2 and counts every binomial term.
    for n, x, y in product((2, 8, 27), (0.1, 0.5, 2., 3., 5.), (0., 1., 3., 4.)):
        z = zexp(-x-1j*y)
        f = sum(comb(2*n-1, k)*z**k*(1-z)**(2*n-1-k) for k in range(n, 2*n))
        assert abs(f) <= (9*exp(-x))**n*(1+1.e-12)
    print("NA21,31   ", examples, "binomial values, 336 power balances, 60 complex bounds")


def scales():
    C = 0
    for j, ratio in product(range(3, 13), (1, 4, 64)):
        n = 2**j
        N = ratio*n
        d = 4*sin(pi/N)**2
        E = 2*n*asinh(sin(pi/N))
        R = (2/d)/sum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2) for k in range(n))
        if ratio == 1:
            assert E < 2*pi and R <= 2/3
        if ratio == 64:
            assert E < .1 and R > .99
        if j >= 6:
            assert 4*sin(pi/n)**2 < 1/log(n)
        C += 1
    v, w = 1/tanh(pi/32), 1/tanh(3*pi/32)
    x = 4*v*w/(v+w)**2
    assert 0 < x**3 < x < 1
    assert Q(4, 3)**3 == Q(64, 27) and 2-40*Q(1, 20) == 0
    assert 4*pi < 32 and 0 < tanh(1)**100 < 1.e-10
    assert abs(8*sin(pi/4)**2-4) < 1.e-12
    for a, b, u, v in product(range(1, 6), repeat=4):
        assert (a*u+b*v)*(a*u**3+b*v**3)-(a*u*u+b*v*v)**2 == a*b*u*v*(u-v)**2
        assert (a+b)*(a*u*u+b*v*v)-(a*u+b*v)**2 == a*b*(u-v)**2
    print("Physical   ", C, "Maxwell shapes, compact U(1), critical and UV tests, 625 two-mode sums")


def audit():
    text = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NA(\d+)\}", text)
    assert list(map(int, tags)) == list(range(1, 32))
    links = re.findall(r"\]\(([^)]+)\)", text)
    assert all((HERE/p).is_file() for p in links)
    assert text.count(r"\[") == text.count(r"\]") == len(tags)
    assert text.count(r"\(") == text.count(r"\)")
    source = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert names == re.findall(r"^#print axioms (\w+)", source, re.M)
    assert len(names) == len(set(names)) and len(names) >= 60
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque)\b", source)
    print("Audit      ", len(tags), "equations,", len(links), "links,", len(names), "theorems")
    return names


def lean(names):
    core = HERE.parents[3]/"VerifiedCore"
    tc = (core/"lean-toolchain").read_text().strip()
    assert tc == "leanprover/lean4:v4.32.0"
    libs = sorted((core/".lake"/"packages").glob("*/.lake/build/lib/lean"))
    assert any("mathlib" in str(p) for p in libs)
    result = subprocess.run(["elan", "run", tc, "lean", "-j1", "-DwarningAsError=true", "Audit.lean"],
                            cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout)
    result.check_returncode()
    deps = re.findall(r"'Arc193\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(r"'Arc193\.(\w+)' does not depend on any axioms", result.stdout))
    assert sorted(n for n, _ in deps) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in deps) and "warning:" not in result.stdout
    print("Lean       4.32.0, standard axioms only, zero warnings")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    names = audit()
    geometry()
    weights()
    bayes()
    local_rectangles()
    subsets()
    caps()
    masks()
    mirror()
    complex_bounds()
    barrier()
    scales()
    if args.lean:
        lean(names)

