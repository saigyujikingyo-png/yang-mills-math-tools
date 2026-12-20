#!/usr/bin/env python3
"""Finite NE checks, deterministic. Standard library only. No production sampling."""
import argparse
from cmath import exp as zexp
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, cos, exp, log, pi, prod, sin, sqrt, tanh
from pathlib import Path
from random import Random
import os
import re
import subprocess

HERE = Path(__file__).resolve().parent
rng = Random(1922203)


def tv(p, q):
    return sum(abs(a-b) for a, b in zip(p, q))/2


def norm(a):
    den = sum(a)
    return tuple(F(x, den) for x in a)


def law(n):
    return norm(tuple(rng.randrange(1, 25) for _ in range(n)))


def frame_geometry():
    n = 0
    for w, j, sig in product([F(1, 16), F(1, 31), F(1, 64)], (1, 2, 4, 17, 64), (-1, 1)):
        g = w/j
        b, theta = 7*w/4, g/(16*w)
        a = b*theta
        assert g-2*a == 25*g/32 and F(1, 2)-4*w-2*b >= F(1, 32)
        assert 5*b/8-w == 3*w/32
        for z in (F(3), F(31, 10), F(7, 2), F(4)):
            assert F(11, 16) <= (z-theta)/(1+z) <= F(13, 16)
        shifts = (-a, -a/2, F(0), 5*b/8, 7*b/8, b)
        for t, x, s, r in product((-w/2, F(0), w/2), (-3*w/2, F(0), 3*w/2),
                                  shifts, shifts):
            moved = t-s + sig*(x-sig*s)
            tangent = sig*(x-sig*s)-(t-s)
            shadow = F(1, 2)-(t-r)+sig*(x-sig*r)
            assert moved == t+sig*x-2*s and tangent == sig*x-t
            assert shadow == F(1, 2)-t+sig*x
            assert -F(1, 4) < t-s < F(1, 4)
            assert -2*w-2*b <= moved <= 2*w+2*a
            assert F(1, 2)-2*w <= shadow <= F(1, 2)+2*w
            assert F(1, 32) <= shadow-moved <= F(31, 32)
            n += 1
    print("NE9–16    ", n, "exact mirror positions and normal shifts")


def slot_geometry():
    # Normal/tangential coordinates on the actual two-torus. Closing only
    # the normal coordinate would identify distinct vertices.
    L = 96
    total = 0
    for sig in (-1, 1):
        def decode(d, z):
            assert (d-z) % 2 == 0
            return ((d-z)//2 % L, sig*((d+z)//2) % L)
        images = set()
        for t, x in product(range(L), repeat=2):
            d, z = t+sig*x, sig*x-t
            k, u = divmod(d, L)
            v = (z-k*L) % (2*L)
            assert decode(u, v) == decode(u+L, v+L) == (t, x)
            assert decode(u+L, v) != (t, x)
            images.add((u, v))
            total += 1
        assert len(images) == L**2

    # Off-grid centres, enclosing slots rounded to even layers. The second
    # gap must contain a common seam for *every* allowed first displacement.
    L = 2**25
    step = F(2, L)
    layouts = 0
    for w, divisor, sig in product((F(1, 16), F(1, 29), F(1, 63)),
                                   (1, 2, 7, 31, 127), (-1, 1)):
        g = w/divisor
        b, a, pad = 7*w/4, 7*g/64, g/16
        assert F(16, L) < g/128
        t0, x0 = F(1, 3*L), F(1, 5*L)
        offset = t0+sig*x0
        def down(x):
            return ((x+offset)//step)*step-offset
        def up(x):
            return -((-(x+offset))//step)*step-offset
        s1 = -((-5*b/8)//step)*step
        s2 = (7*b/8//step)*step
        assert s2-s1 >= 7*b/32 and s1-w-2*w/64 >= w/16
        assert s1+b/32 < 11*b/16 and 13*b/16 < s2-b/32
        shifts = (-(a//step)*step, F(0), s1, s2, (b//step)*step)
        for hi in (-2*w, -w, F(0), w, 2*w-g):
            lo, start = -2*w, hi+g
            c, d = down(start-pad), up(F(1, 2)+2*w+pad)
            assert c <= start <= 2*w <= d
            assert c <= F(1, 2)-2*w-2*t0 <= F(1, 2)+2*w-2*t0 <= d
            seam = (d+1+down(lo-pad)-2*b)/2
            for shift in shifts:
                u, v = down(lo-pad)-2*shift, up(hi+pad)-2*shift
                assert u <= lo-2*shift <= hi-2*shift <= v
                assert all((z+offset) % step == 0 for z in (u, v, c, d))
                assert c-v > g/4 and 1+u-d > g/4
                assert d < seam < 1+u
                assert (v-u)+(c-v)+(d-c)+(1+u-d) == 1
                layouts += 1
    print("NE9–12    ", total, "torus vertices with seam,", layouts, "rounded slot layouts")


# Projected t,x coordinates. y,z remain two distinct edge directions.
STEP = ((1, 0), (0, 1), (0, 0), (0, 0))


def add(u, v):
    return (u[0]+v[0], u[1]+v[1])


def edge(t, x, k):
    u = (t, x)
    return (u, add(u, STEP[k]), k)


def basic_face(t, x, i, j):
    p = (t, x)
    return (edge(t, x, i), edge(*add(p, STEP[i]), j),
            edge(*add(p, STEP[j]), i), edge(t, x, j))


def tilted_dlr():
    # Translation in y,z does not change these masks. The direction is retained.
    all_faces = hit = outer = corner = bad_tangent = time_crossings = 0
    types = set()
    for sig in (-1, 1):
        def measure(e):
            a, b, _ = e
            va, vb = a[0]+sig*a[1], b[0]+sig*b[1]
            return max(abs(a[0]), abs(b[0])), max(abs(va), abs(vb)), va == vb
        rmax, smax = 5, 8
        for t, x in product(range(-rmax-2, rmax+2), range(-rmax-smax-2, rmax+smax+2)):
            for i, j in combinations(range(4), 2):
                face = basic_face(t, x, i, j)
                coords = tuple(map(measure, face))
                for r, s in product((2, 3, 4, 5), (3, 5, 7, 8)):
                    all_faces += 1
                    inside = [a < r and b < s for a, b, _ in coords]
                    if not any(inside):
                        continue
                    hit += 1
                    types.add((sig, i, j))
                    for k, (a, b, tangent) in enumerate(coords):
                        assert a <= r and b <= s
                        h = a == r and b <= smax
                        v = b == s and a <= rmax
                        assert inside[k] == (not (h or v))
                        if inside[k]:
                            assert not any(a == r2 for r2 in range(r, rmax+1))
                            assert not any(b == s2 for s2 in range(s, smax+1))
                            continue
                        outer += 1
                        corner += h and v
                        if v and not h and not tangent:
                            bad_tangent += 1
                            time_crossings += face[k][2] == 0
    assert len(types) == 12 and min(corner, bad_tangent, time_crossings) > 0
    print("NE29      ", all_faces, "face layouts,", hit, "touch interior,",
          outer, "boundary incidences,", corner, "shared incidences,",
          time_crossings, "time links missed by tangent-only slant")


def time_band_geometry():
    # H_j includes inward-normal time links. A single static slice omits them.
    bands = links = all_edges = 0
    for sig, gap in product((-1, 1), (16, 20, 30)):
        radii = [gap*j for j in range(2, 7)]
        vmax = 2*radii[-1]
        half = 2*((gap+15)//16)
        assert F(gap, 8) <= half <= F(gap, 4)
        centres = sorted(s*r for s in (-1, 1) for r in radii)
        assert min(y-x-2*half for x, y in zip(centres, centres[1:])) >= F(gap, 2)
        bands += len(centres)
        for centre in centres:
            by_axis = [0]*4
            for t, x, k in product((centre-1, centre),
                                   range(-vmax-radii[-1]-1, vmax+radii[-1]+1), range(4)):
                a, b, _ = edge(t, x, k)
                if max(abs(a[0]), abs(b[0])) != abs(centre):
                    continue
                if max(abs(p[0]+sig*p[1]) for p in (a, b)) > vmax:
                    continue
                assert all(centre-half <= p[0] <= centre+half for p in (a, b))
                if k == 0:
                    assert min(abs(a[0]), abs(b[0])) == abs(centre)-1
                    links += 1
                by_axis[k] += 1
                all_edges += 1
            assert all(by_axis)
    print("NE30      ", bands, "time bands,", all_edges, "edges,", links,
          "entering time links omitted by static slices")


def crossing_windows():
    # Retain the enlarged v bands only inside R_mp. A public segment may
    # enter a smaller frame, but extra outer-wall edges never enter it.
    layouts = cells = extra_inside = 0
    spacing, pad = 16, 2
    for sig, m, p in product((-1, 1), (1, 3), (1, 2, 3)):
        rows = [12+8*j for j in range(m)]
        cols = [20+spacing*l for l in range(p)]
        R, S = rows[-1], cols[-1]
        H = {r: set() for r in rows}
        V = {s: set() for s in cols}
        def v(x):
            return abs(x[0]+sig*x[1])
        def bounds(e):
            a, b, _ = e
            return max(abs(a[0]), abs(b[0])), max(v(a), v(b))
        for t, x, k in product(range(-R, R+1), range(-S-R, S+R+1), range(4)):
            e = edge(t, x, k)
            a, b = bounds(e)
            if a in H and b <= S:
                H[a].add(e)
            if b in V and a <= R:
                V[b].add(e)
        C = {(r, s): {e for e in H[r] if min(abs(v(x)-s) for x in e[:2]) <= pad}
             for r, s in product(rows, cols)}
        public = set.union(*C.values())
        assert sum(map(len, C.values())) == len(public)
        A = set.union(*H.values())-public
        B = set.union(*V.values())-public
        assert A.isdisjoint(B) and A and B
        assert all(min(abs(v(x)-s) for x in e[:2]) > pad for e in A for s in cols)
        for s in cols:
            widened = (V[s]-public) | set.union(*(C[r, s] for r in rows))
            assert V[s] <= widened
            assert all(abs(v(x)-s) <= pad+1 and abs(x[0]) <= R and v(x) <= S
                       for e in widened for x in e[:2])
        assert spacing-2*(pad+1) >= spacing//2
        for (r, s), piece in C.items():
            assert piece and (H[r] & V[s]) <= piece
            given = public | (H[r]-public) | (V[s]-public)
            assert H[r] | V[s] <= given
            assert all(a >= r or b >= s for a, b in map(bounds, (H[R] | V[S])-given))
            has_inner = any(a < r and b < s for a, b in map(bounds, public))
            # Even in the first column, its own widened band contains
            # an edge at v = s_1-pad on the innermost horizontal wall.
            if r > rows[0]:
                witness = edge(rows[0], sig*(cols[0]-pad-rows[0]), 2)
                assert witness in C[rows[0], cols[0]]
                assert bounds(witness) == (rows[0], cols[0]-pad)
            assert has_inner == (r > rows[0])
            extra_inside += has_inner
            cells += 1
        layouts += 1
    print("NE29–30   ", layouts, "widened grids,", cells, "wall pairs,",
          extra_inside, "pairs with public edges in the strict interior")


def cracks():
    signs = (lambda t, x: t, lambda t, x: x, lambda t, x: t+x, lambda t, x: t-x)
    total = elbows = 0
    for q, g in product(range(1, 6), range(1, 4)):
        R = 3*q+2*g+2
        D = set()
        for t in range(-R, R+1):
            for side in (-R, R):
                D.update(edge(t, side, k) for k in (2, 3))
                D.update(edge(side, t, k) for k in (2, 3))
                if t < R:
                    D.add(edge(t, side, 0))
                    D.add(edge(side, t, 1))
        # A corner y or z edge occurs only once.
        assert len(D) == 24*R
        patches = []
        for j, f in enumerate(signs):
            cutoff = (1+(j >= 2))*q+g
            arms = [{e for e in D if min(sign*f(*p) for p in e[:2]) >= cutoff}
                    for sign in (-1, 1)]
            assert arms[0].isdisjoint(arms[1])
            patch = D - arms[0] - arms[1]
            assert patch and all(patch.isdisjoint(old) for old in patches)
            patches.append(patch)
            if j >= 2:
                for arm in arms:
                    for ax in (0, 1):
                        vals = {p[ax] for e in arm for p in e[:2]}
                        assert set(range(-q, q+1)) <= vals
                    assert {e[2] for e in arm} == set(range(4))
                    points = {p for e in arm for p in e[:2]}
                    # Nonloop t,x edges connect exactly one chain.
                    assert len(points) == 1+sum(e[2] in (0, 1) for e in arm)
                    elbows += 1
            total += len(D)
        # Full adjacent walls block both diagonal gaps and both axial gaps.
        two = {e for e in D if all(p[0] == R or p[1] == -R for p in e[:2])}
        for f in signs:
            v = {f(*p) for e in two for p in e[:2]}
            assert min(v) <= 0 <= max(v)
        # The three-sided example has overlapping t and x projections.
        three = ({(t, -3*R) for t in range(-R, R+1)} |
                 {(R, x) for x in range(-3*R, R//2+1)} |
                 {(-R, x) for x in range(-3*R, (-3*R)//2+1)})
        assert max(x-t for t, x in three) <= -F(R, 2)
        assert min(t for t, _ in three) < 0 < max(t for t, _ in three)
        assert min(x for _, x in three) < 0 < max(x for _, x in three)
    print("NE4       ", total, "wall-edge checks,", elbows, "intact connected elbows")


def half_bridge():
    # Non-symmetric link records, with edge reversal q -> 1-q.
    W = (((3, 1), (2, 2)), ((3, 2), (1, 2)))
    assert all(W[q][a][b] == W[1-q][b][a] for a, b, q in product(range(2), repeat=3))
    halves = []
    for word in product(range(2), repeat=7):
        x, link = word[:4], word[4:]
        mass = prod(W[link[j]][x[j]][x[j+1]] for j in range(3))
        rev = tuple(1-q for q in reversed(link))
        assert mass == prod(W[rev[j]][x[3-j]][x[2-j]] for j in range(3))
        tag = 2*x[1]+x[2]
        data = tuple((x[(j+2) % 4]+x[j]+link[j]) % 2 for j in range(3))
        halves.append(((x[0], x[-1]), mass, tag, data, link))
    H, P, V, Ftable = (defaultdict(int) for _ in range(4))
    for wall, mass, tag, data, link in halves:
        H[wall, tag] += mass
        P[wall] += mass
        for j in range(3):
            V[wall, j] += mass*data[j]
            Ftable[wall, j] += mass*link[j]
    z = sum(a*a for a in P.values())
    gram = defaultdict(int)
    tagged = defaultdict(int)
    prior = defaultdict(int)
    wrong = defaultdict(int)
    for left, right in product(halves, repeat=2):
        u, m, _, data, link = left
        v, n, i, mirror, key = right
        if u != v:
            continue
        prior[i] += m*n
        for j in range(3):
            tagged[i, j] += m*n*data[j]
            for k in range(3):
                gram[j, k] += m*n*data[j]*mirror[k]
                wrong[j, k] += m*n*link[j]*(1-key[k])
    assert sum(prior.values()) == z
    for i in range(4):
        assert 0 < sum(H[w, i]**2 for w in P) <= prior[i]
        for j in range(3):
            assert F(tagged[i, j], prior[i]) == F(sum(V[w, j]*H[w, i] for w in P), prior[i])
    for j, k in product(range(3), repeat=2):
        assert gram[j, k] == sum(V[w, j]*V[w, k] for w in P)
    assert any(wrong[j, j] != sum(Ftable[w, j]**2 for w in P) for j in range(3))
    print("NE10–14   ", len(halves), "oriented paths,", len(gram), "Gram checks,",
          len(tagged), "complement-mask checks, omission of link reversal detected")


def shift_rows():
    # A symmetric coupling has exactly equal tag priors. Each row may
    # choose its own event, while the tag shift must be common to all rows.
    checked = 0
    for n in (3, 5, 8):
        for _ in range(12):
            joint = {(i, j, z): F(1+(i == j)*(i+3)**2+z+(i+j)%3)
                     for i, j, z in product(range(n), range(n), range(4))}
            den = sum(joint.values())
            left, right, prior = defaultdict(F), defaultdict(F), defaultdict(F)
            mismatch = F()
            for (i, j, z), mass in joint.items():
                value = (z+i+2*j) % 4
                left[i, value] += mass/den
                right[j, value] += mass/den
                prior[i] += mass/den
                mismatch += (i != j)*mass/den
            errors = []
            for i in range(n):
                assert sum(right[i, z] for z in range(4)) == prior[i]
                errors.append(tv([left[i, z]/prior[i] for z in range(4)],
                                 [right[i, z]/prior[i] for z in range(4)]))
            assert sum(prior[i]*errors[i] for i in range(n)) <= mismatch
            assert min(prior.values())*sum(errors) <= mismatch
            checked += n
    # A tiny row can change completely at tiny total probability cost.
    eps = F(1, 10**6)
    before = ((1-2*eps, eps), (eps, F(0)))
    after = ((1-eps, F(0)), (F(0), eps))
    assert tuple(map(sum, before)) == tuple(map(sum, after)) == (1-eps, eps)
    assert tv(before[1], after[1])/eps == 1
    assert sum(tv(u, v) for u, v in zip(before, after)) == 2*eps
    print("NE14–15   ", checked, "tag rows, rare-row amplification detected")


def tilted_gap_kernel():
    # Two silent transfer gaps. A state is observed on each bank.
    # The half-period permutation on the second gap is exact at integer length.
    # Derivatives are with respect to log(eta) times the sliding coordinate.
    eta = F(1, 2)
    def gap(n, x, y):
        return (1+(-1)**(x+y)*eta**n)/2
    def excited(n, x, y):
        return (-1)**(x+y)*eta**n/2
    count = 0
    for a, b, seam in product(range(5, 10), range(5, 10), (0, 1)):
        # Paths in the two fixed slots are retained with all their middle symbols.
        def atoms(s):
            r, t = a+2*s, b-2*s
            assert min(r, t) > 0
            for x, i, y, z, j, u in product((0, 1), repeat=6):
                weight = gap(1, x, i)*gap(1, i, y)*gap(1, z, j)*gap(1, j, u)
                P, Q = gap(r, y, z), gap(t, u, x ^ seam)
                dp, dq = excited(r, y, z), excited(t, u, x ^ seam)
                derivative = 4*weight*(dp*Q+P*dq-2*dp*dq)
                yield weight*P*Q, derivative
        rows = [tuple(atoms(s)) for s in range(-2, 3)]
        for step, row in enumerate(rows):
            aa, bb = a+2*(step-2), b-2*(step-2)
            assert sum(v for v, _ in row) == 1+(-1)**seam*eta**(a+b+4)
            assert sum(d for _, d in row) == 0
            bound = 4*(eta**aa + eta**bb + 2*eta**(aa+bb))
            assert sum(abs(d) for _, d in row) <= bound
        # Discrete second difference is a fixed multiple of the exact second derivative.
        for step in (1, 2, 3):
            for (past, _), (v, d), (future, _) in zip(*rows[step-1:step+2]):
                assert past-2*v+future == (eta**2+eta**(-2)-2)*d/4
                count += 1
    print("NE11–13   ", count, "exact spectral atoms, both seam choices")


def logistic(theta, z):
    u = theta*zexp(z)
    return (u-theta)/(1+u)


def residual(s):
    left, right = 5/8, 7/8
    a = 4*(right-s)
    functions = (lambda z: 1+5*z, lambda z: zexp(-1+2*z),
                 lambda z: zexp(-2-3*z), lambda z: z*z)
    return tuple(f(s)-a*f(left)-(1-a)*f(right) for f in functions)


def vnorm(v):
    return sqrt(sum(abs(x)**2 for x in v))


def fourier():
    aliases = nodes = tested = 0
    aliaserror = latticeerror = 0.
    for M in (7, 10, 13):
        N = 2*M*M+1
        h = 2*M/N
        idx = list(range(-M*M, M*M+1))
        z = [j*h for j in idx]
        freq = [k*pi/M for k in idx]
        roots = [[zexp(-1j*w*x) for x in z] for w in freq]
        for w, row in zip(freq, roots):
            lhs = sum(u*exp(-x*x) for u, x in zip(row, z))/N
            rhs = sqrt(pi)/(2*M)*sum(exp(-((w+2*pi*k/h)**2)/4) for k in range(-4, 5))
            aliaserror = max(aliaserror, abs(lhs-rhs))
            assert abs(lhs-rhs) < 5.e-15
            aliases += 1
        for theta in (1/16, 1/64, 1/256):
            for x, y in product(z, [-pi/2, -1.1, -.1, 0., .1, 1.1, pi/2]):
                s = logistic(theta, x+1j*y)
                assert abs(s-(1-theta)/2) <= (1+theta)/2 + 2.e-15
                tested += 1
            R = [residual(logistic(theta, x)) for x in z]
            value = [[exp(-x*x)*b for b in r] for x, r in zip(z, R)]
            coeffs = [[sum(u*v[i] for u, v in zip(row, value))/N for i in range(4)]
                      for row in roots]
            for w, row in zip(freq, coeffs):
                assert abs(row[0]) < 1.e-14
                # A single complex slot gives this real-vector bound by taking a square root.
                assert vnorm(row) <= 1.e3/M*exp(-pi*abs(w)/4)+3.e-14
            for j, x in enumerate(z):
                back = [sum(zexp(1j*w*x)*u[i] for w, u in zip(freq, coeffs))
                        for i in range(4)]
                e = vnorm([a-b for a, b in zip(back, value[j])])
                assert e < 2.e-13
                latticeerror = max(latticeerror, e)
                nodes += 1
            ell = log(1/theta)
            nu = 2+1/(1+ell)
            assert 3**nu < 14 < 15 < 4**nu
            assert pi/4-pi/(2*nu) > 0
            z0 = theta**nu
            assert z0 >= theta**2/exp(1)
            lower = log((15+z0)/(15-z0))/8
            assert lower >= theta**2/180
            assert (log(30)+1+log(2))/8 < 1
    print("NE16–24   ", tested, "disk values,", aliases, "Gaussian sums,",
          nodes, "vector inversions, errors %.2g / %.2g" % (aliaserror, latticeerror))


def joint_tests():
    # A genuinely dependent joint distribution, and unrestricted conditioning.
    checked = 0
    for _ in range(100):
        # T,C,Y each have two letters, D can be larger than C.
        entries = list(product(range(2), repeat=4))
        raw = law(len(entries))
        p = dict(zip(entries, raw))
        t, tc, ty, tcy, pred = (defaultdict(F) for _ in range(5))
        for (a, c, y, d), v in p.items():
            t[a] += v
            tc[a, c] += v
            ty[a, y] += v
            tcy[a, c, y] += v
        for a, c in tc:
            for y, v in enumerate(law(2)):
                pred[a, c, y] = v
        kernel = {k: tc[k[:2]]*ty[k[0], k[2]]/t[k[0]] for k in tcy}
        err = tv([tcy[k] for k in tcy], [kernel[k] for k in tcy])
        for threshold in (F(5, 4), F(2), F(4), F(8)):
            def passes(k):
                return pred[k]*t[k[0]] > threshold*ty[k[0], k[2]]
            assert sum(v for k, v in tcy.items() if passes(k)) <= 1/threshold+err
            checked += 1
        # The mixture over a discrete message pays its posterior probability.
        for a, c in tc:
            weights = law(3)
            predictors = [law(2) for _ in range(3)]
            mixture = [sum(u*r[j] for u, r in zip(weights, predictors)) for j in range(2)]
            assert sum(mixture) == 1
            for h, y in product(range(3), range(2)):
                k = p[a, c, y, 1]/sum(p[a, c, j, 1] for j in range(2))
                assert weights[h]*predictors[h][y] <= mixture[y]
                billed = -log(float(weights[h])) + max(0, log(float(k/predictors[h][y])))
                assert billed+1.e-14 >= log(float(k/mixture[y]))
                checked += 1
    print("NE25–27   ", checked, "finite prediction and message tests")


def shares():
    count = 0
    for size in (2, 3, 4, 5, 7):
        for eps in (F(1, 8), F(1, 3)):
            # The independently attached opposite noise shares do not change these marginals.
            full = defaultdict(F)
            collapsed = [defaultdict(F) for _ in range(4)]
            for y, a, b, c, d in product(range(size), repeat=5):
                bits = (a, b, c, d)
                hit = (sum(bits)-y) % size == 0
                p = ((1-eps)*hit+eps/size)/size**4
                assert p > 0
                full[bits, y] += p
                for j in range(4):
                    collapsed[j][bits[:j]+bits[j+1:], y] += p
                count += 1
            assert sum(full.values()) == 1
            assert all(set(m.values()) == {F(1, size**4)} for m in collapsed)
            prob = sum(v for (bits, y), v in full.items()
                       if size**5*v == (1-eps)*size+eps)
            assert prob == 1-eps+eps/size
            assert tv(full.values(), [F(1, size**5)]*len(full)) == (1-eps)*(1-F(1, size))
    print("NE limits ", count, "strictly positive share atoms, all four cuts blind")


def triangular_dlr():
    tested = hits = crossing = corner = 0
    q, g, R, rmax = 2, 1, 18, 10
    c = 2*q+g
    B, arms, all_far = set(), defaultdict(set), set()
    for t, x in product(range(-R-2, rmax+2), repeat=2):
        for i, j in combinations(range(4), 2):
            face = basic_face(t, x, i, j)
            measures = [(max(a[0], b[0]), max(a[1], b[1]), min(sum(a), sum(b)))
                        for a, b, _ in face]
            for r in range(q+1, rmax+1):
                tested += 1
                interior = [max(u, v) < r and d > -c for u, v, d in measures]
                if not any(interior):
                    continue
                hits += 1
                for e, (a, b, d), inside in zip(face, measures, interior):
                    assert max(a, b) <= r and d >= -c
                    base = d == -c and max(a, b) <= rmax
                    moving = max(a, b) == r and d > -c
                    assert int(base)+int(moving)+int(inside) == 1
                    if base:
                        B.add(e)
                        crossing += sum(e[0]) != sum(e[1])
                    if moving:
                        arms[r].add(e)
                        corner += a == b == r
                    if inside:
                        assert all(max(a, b) != j for j in range(r, rmax+1))
    # Some corner edges are in the report even when they do not touch an internal face.
    for t, x in product(range(-R-2, rmax+2), repeat=2):
        for j in range(4):
            e = edge(t, x, j)
            r = max(max(a) for a in e[:2])
            mind = min(map(sum, e[:2]))
            if q < r <= rmax and mind > -c:
                arms[r].add(e)
                corner += t == x == r and j in (2, 3)
            if r <= rmax and mind == -c:
                B.add(e)
    assert len(B) > 0 and hits > 0 and crossing > 0 and corner > 0
    for r in range(q+1, rmax+1):
        for v in range(-R, r+1):
            for a in (-R, r):
                for z in (2, 3):
                    all_far.update(e for e in (edge(v, a, z), edge(a, v, z))
                                   if max(map(sum, e[:2])) <= -c)
                if v < r:
                    all_far.update(e for e in (edge(v, a, 0), edge(a, v, 1))
                                   if max(map(sum, e[:2])) <= -c)
        assert B.isdisjoint(arms[r]) and arms[r]
        assert all(arms[r].isdisjoint(arms[k]) for k in arms if k != r)
        assert all(max(map(sum, e[:2])) <= -c for e in all_far)
        assert {e[2] for e in arms[r]} == set(range(4))
        assert all(edge(x, -R, 0) in all_far for x in range(-R, r))
        assert all(edge(-R, x, 1) in all_far for x in range(-R, r))
    print("NE32–33   ", tested, "triangle faces,", hits, "touch interior,",
          crossing, "base crossings,", corner, "corner incidences,", len(all_far), "retained edges")


def scan():
    # p(Y,A1,...,Ak | T,B) is a strictly positive Markov chain here.
    checked = prefixes = 0
    for k in range(2, 7):
        for _ in range(4):
            p0 = law(2)
            step = [[law(2), law(2)] for _ in range(k)]
            def mass(path):
                return p0[path[0]]*prod(step[j][a][b] for j, (a, b) in enumerate(zip(path, path[1:])))
            words = list(product(range(2), repeat=k+1))
            table = {w: mass(w) for w in words}
            assert sum(table.values()) == 1
            one, joint = defaultdict(F), defaultdict(F)
            amarg = defaultdict(F)
            for w, val in table.items():
                for j in range(1, k+1):
                    one[j, w[j]] += val
                    joint[j, w[0], w[j]] += val
                    amarg[w[1:j+1]] += val
            def likelihood(w, j):
                return joint[j, w[0], w[j]]/(one[j, w[j]]*p0[w[0]])
            def d(w, j):
                return amarg[w[1:j+1]]/prod(one[n, w[n]] for n in range(1, j+1))
            def z(w, j):
                return prod(likelihood(w, n) for n in range(2, j+1))/d(w, j)
            for j in range(1, k):
                for word in product(range(2), repeat=j+1):
                    assert z(word, 1) == 1
                    assert sum(step[j][word[-1]][a]*z(word+(a,), j+1) for a in (0, 1)) == z(word, j)
                    prefixes += 1
            for epsilon in (F(1, 3), F(3, 4)):
                pdrop = pmax = F()
                high = F(5, 4)
                for w, v in table.items():
                    initial = likelihood(w, k) > high
                    dropped = min(likelihood(w, j) for j in range(1, k+1)) < epsilon*high
                    large = max(z(w, j) for j in range(1, k+1)) > 1/epsilon
                    if initial and dropped:
                        pdrop += v
                    if large:
                        pmax += v
                    if initial and not dropped and not large:
                        for j in range(2, k+1):
                            assert d(w, j) >= epsilon*(epsilon*high)**(j-1)
                    checked += 1
                assert pdrop <= epsilon and pmax <= epsilon
    print("NE34–35   ", prefixes, "conditional martingale identities,", checked, "first crossings")


def scales():
    assert F(1, 3)+F(1, 5)+1 == F(23, 15)
    assert F(1, 3)+F(1, 5)+1+F(2, 3) == F(11, 5)
    for p, c, C in product(range(1, 50), range(1, 9), range(1, 10)):
        U = F(2*C*p**5, c)
        assert C*p**3-c*U/p**2 == -C*p**3
    for j in range(3, 13):
        n = 2**j
        for ratio in (1, 8, 64):
            m = n*ratio
            d = 4*sin(pi/m)**2
            e = 2*n*asinh(sin(pi/m))
            visibility = (2/d)/sum((1+cos(pi*k/2))/(d+4*sin(pi*k/n)**2)
                                   for k in range(n))
            if ratio == 1:
                assert e < 2*pi and visibility <= 2/3
            if ratio == 64:
                assert e < .1 and visibility > .99
        if j >= 6:
            assert 4*sin(pi/n)**2 < 1/log(n)
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    assert 0 < (4*v1*v3/(v1+v3)**2)**3 < 4*v1*v3/(v1+v3)**2 < 1
    assert F(4, 3)**3 == F(64, 27) and 2-40*F(1, 20) == 0
    assert 4*pi < 32 and 0 < tanh(1)**100 < 1.e-10
    for a, b, u, v in product(range(1, 6), repeat=4):
        assert (a*u+b*v)*(a*u**3+b*v**3)-(a*u*u+b*v*v)**2 == a*b*u*v*(u-v)**2
        assert (a+b)*(a*u*u+b*v*v)-(a*u+b*v)**2 == a*b*(u-v)**2
    print("NE30–31   ", 3528, "exact exponent balances, 30 Maxwell shapes, 625 two-mode tests")


def audit():
    text = (HERE/"README.md").read_text()
    tags = re.findall(r"\\tag\{NE(\d+)\}", text)
    assert list(map(int, tags)) == list(range(1, 36))
    links = re.findall(r"\]\(([^)]+)\)", text)
    assert all((HERE/p).is_file() for p in links)
    assert text.count(r"\[") == text.count(r"\]") == len(tags)+1
    assert text.count(r"\(") == text.count(r"\)")
    source = (HERE/"Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert names == re.findall(r"^#print axioms (\w+)", source, re.M)
    assert not re.search(r"\b(sorry|admit|unsafe|axiom|opaque)\b", source)
    print("Audit     ", len(tags), "displays,", len(links), "links,", len(names), "statements")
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
    deps = re.findall(r"'Elbow192\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(r"'Elbow192\.(\w+)' does not depend on any axioms", result.stdout))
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
    frame_geometry()
    slot_geometry()
    tilted_dlr()
    time_band_geometry()
    crossing_windows()
    cracks()
    half_bridge()
    shift_rows()
    tilted_gap_kernel()
    fourier()
    joint_tests()
    shares()
    triangular_dlr()
    scan()
    scales()
    if args.lean:
        lean(names)
