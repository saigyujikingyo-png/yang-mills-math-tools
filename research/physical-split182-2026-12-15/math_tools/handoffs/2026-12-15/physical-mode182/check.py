"""Deterministic finite checks for DMO1–70. No production trajectories."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import asinh, exp, log, pi, sin, sqrt, tanh
import os
from pathlib import Path
import re
import subprocess
import sys

for env in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
RESIDUALS = Counter()


def close(section, x, y, tol=2e-10):
    x, y = np.asarray(x), np.asarray(y)
    err = np.max(np.abs(x - y)) / max(1., float(np.max(np.abs(y))))
    assert np.isfinite(err) and err < tol, (section, x, y, err)
    RESIDUALS[section] = max(RESIDUALS[section], float(err))


def le(x, y):
    assert np.all(np.asarray(x) <= np.asarray(y) + 1.e-9 * (1 + np.abs(y))), (x, y)


def metadata():
    src = (HERE / "README.md").read_text()
    tags = re.findall(r"\\tag\{DMO(\d+)\}", src)
    assert list(map(int, tags)) == list(range(1, 71))
    assert not re.search(r"[\x00-\x09\x0b-\x1f]", src)
    assert src.count("~~~") % 2 == 0
    for name in re.findall(r"\]\(([^ #)]+\.(?:md|py|lean))(?:#[^)]*)?\)", src):
        assert (HERE / name).is_file(), name
    for left, right in ((r"\[", r"\]"), (r"\(", r"\)")):
        assert src.count(left) == src.count(right)
        for expr in re.findall(re.escape(left) + "(.*?)" + re.escape(right), src, re.S):
            assert expr.count("{") == expr.count("}"), expr
    for scope in set(re.findall(r"\\begin\{(\w+)\}", src)):
        assert src.count(r"\begin{" + scope + "}") == src.count(r"\end{" + scope + "}")
    print("Text       70 ordered equations, paired delimiters, valid local links")


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    toolchain = (core / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs, "Local Mathlib cache required"
    f = HERE / "Audit.lean"
    source = f.read_text()
    assert not re.search(r"\b(?:admit|sorry|axiom|sorryAx|unsafe|set_option)\b", source)
    names = sorted(re.findall(r"^theorem (\w+)", source, re.M))
    assert len(names) == len(set(names)) == 70
    cmd = ["elan", "run", toolchain, "lean", "-j2", "-DwarningAsError=true", str(f)]
    proc = subprocess.run(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))))
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    printed = re.findall(r"'Mode182\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    printed += [(n, "") for n in re.findall(
        r"'Mode182\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert names == sorted(n for n, _ in printed), proc.stdout
    for n, deps in printed:
        assert not deps or set(deps.split(", ")) <= {
            "propext", "Classical.choice", "Quot.sound"}, (n, deps)
    print("Lean       70 declarations checked using cached 4.32.0, standard axioms only")


def mul(a, b):
    # Explicit Hamilton product, last coordinate index 0 is the scalar.
    a0, x, y, z = np.moveaxis(a, -1, 0)
    b0, u, v, w = np.moveaxis(b, -1, 0)
    return np.stack((a0*b0-x*u-y*v-z*w, a0*u+x*b0+y*w-z*v,
                     a0*v+y*b0+z*u-x*w, a0*w+z*b0+x*v-y*u), axis=-1)


def surface():
    L = 8
    shape = (L,)*4
    axes = tuple(range(4))
    neg = np.array([1, -1, -1, -1])
    a = np.arange(4*4*L**4).reshape(*shape, 4, 4)
    field = np.cos(.137*(a+1)) + np.sin(.11*(a+8)**1.03)
    field /= np.linalg.norm(field, axis=-1, keepdims=True)
    coords = np.indices(shape)
    t, s = coords[:2]

    def cells(u):
        faces = {}
        total = np.zeros(shape)
        for i, j in combinations(axes, 2):
            v, w = u[..., i, :], u[..., j, :]
            p = mul(mul(v, np.roll(w, -1, axis=i)),
                    mul(np.roll(v, -1, axis=j)*neg, w*neg))
            cost = 1-p[..., 0]
            faces[i, j] = cost
            k, m = sorted(set(axes)-{i, j})
            half = (cost + np.roll(cost, -1, axis=k))/2
            total += (half + np.roll(half, -1, axis=m))/2
        return total, faces

    def reflect(u, axis, center):
        out = np.take(u, (2*center-np.arange(L)) % L, axis=axis)
        out[..., axis, :] = np.roll(out[..., axis, :], -1, axis=axis)*neg
        return out

    x, faces = cells(field)
    close("Wilson", x.sum(), sum(face.sum() for face in faces.values()))
    for axis in axes:
        sl = tuple(i for i in axes if i != axis)
        transverse = sum(f.sum(axis=sl) for plane, f in faces.items() if axis not in plane)
        crossing = sum(f.sum(axis=sl) for plane, f in faces.items() if axis in plane)
        close("Wilson", x.sum(axis=sl), crossing+(transverse+np.roll(transverse, -1))/2)
        for center in range(L//2):
            reflected = reflect(field, axis, center)
            close("Wilson", cells(reflected)[0],
                  np.take(x, (2*center-1-np.arange(L)) % L, axis=axis))
            close("Wilson", reflect(reflected, axis, center), field)

    # Vertices on a mirror are fixed. The reflected normal link reverses.
    full = np.ones(shape, dtype=bool)
    plus, minus = (t+2) % 8 < 4, (t-3) % 8 < 4
    inside, outside = plus & ((s+2) % 8 < 4), (t-3) % 8 < 2
    cuts = ((0, 6, full, plus), (1, 6, plus, inside),
            (0, 3, full, minus), (0, 5, minus, outside))
    halfchecks = 0
    for axis, center, parent, child in cuts:
        other = np.take(child, (2*center-1-np.arange(L)) % L, axis=axis)
        assert np.array_equal(child | other, parent) and not (child & other).any()
        close("Wilson", x[parent].mean(), (x[child].mean()+x[other].mean())/2)
        side = (coords[axis]-center) % L
        mirror = reflect(field, axis, center)
        sym = field.copy()
        for mu in axes:
            copy = side >= 4 if mu == axis else side > 4
            sym[..., mu, :][copy] = mirror[..., mu, :][copy]
        close("Wilson", reflect(sym, axis, center), sym)
        # Two reflected, non-touching active links from the same SU(2) field.
        idx = tuple(np.argwhere(child & (side != 0) & (side != 4))[0])
        mu = (axis+1) % 4
        twin = list(idx)
        twin[axis] = (2*center-idx[axis]) % L
        twin = tuple(twin)
        q8 = np.concatenate((np.eye(4), -np.eye(4)))
        # Test continuously embedded quaternion choices, no group approximation.
        ref = cells(sym)[0]
        base = ref.sum()
        updates = []
        for a0 in q8:
            u = sym.copy()
            u[(*idx, mu)] = a0
            first = cells(u)[0]
            updates.append([first.sum()-base, first[child].mean()])
            close("Wilson", first[other].mean(), ref[other].mean())
        for i, j in product((0, 2, 5, 7), repeat=2):
            u = sym.copy()
            u[(*idx, mu)] = q8[i]
            u[(*twin, mu)] = q8[j]
            y = cells(u)[0]
            close("Wilson", y.sum()-base, updates[i][0]+updates[j][0])
            close("Wilson", y[child].mean(), updates[i][1])
            close("Wilson", y[other].mean(), updates[j][1])
            close("Wilson", y[parent].mean(), (updates[i][1]+updates[j][1])/2)
            halfchecks += 1
    # A time edge strictly inside I has unit weight on all six incident faces.
    for box in (inside, outside):
        candidates = np.argwhere(box & np.roll(box, 1, axis=1) & np.roll(box, -1, axis=1))
        pt = tuple(candidates[0])
        differences = []
        for q in q8:
            u = field.copy()
            u[(*pt, 0)] = q
            y = cells(u)[0]
            differences.append(y.sum()-x.sum())
            close("Wilson", (y-x)[box].sum(), differences[-1])
        close("Wilson", np.array(differences[:4])+differences[4:],
              np.repeat(differences[0]+differences[4], 4))

    for n in range(32, 257, 8):
        a = np.arange(n)
        dist = np.minimum(a, n-a)
        ih = (a+n//4) % n < n//2
        oh = (a-3*n//8) % n < n//4
        assert dist[ih].max() <= n//4 < (9*n)//32
        assert dist[oh].min() >= 3*n//8 > (11*n)//32
    print("Wilson     8^4, 24576 faces, 16 mirrors,", halfchecks,
          "reflected link pairs, 29 larger geometries")


def laplace(a):
    return 2*a-np.roll(a, 1)-np.roll(a, -1)


def modes():
    total = 0
    for L in (8, 16, 24, 32, 40, 56, 64, 104, 128, 256):
        j = np.arange(L)
        phase = 2*pi*(j+.5)/L
        sign = np.where(j < L//2, 1., -1.)
        d = np.zeros(L)
        d[0], d[-1] = 1., -1.
        G = -j*(L-j)/(2*L)
        G -= G.mean()
        close("Green", laplace(G), (j == 0)-1/L)
        le(np.abs(G).sum(), L**2/8)
        q = np.zeros(L)
        c1 = sign*np.cos(phase)
        for y, k, value in ((sign, 1, 2/(L*sin(pi/L))),
                            (c1, 2, (1/sin(pi/L)+1/sin(3*pi/L))/L)):
            coeff = np.mean(y*np.exp(-1j*k*phase))
            close("modes", abs(coeff), value)
            projection = sum(np.roll(y, t)*np.exp(2j*pi*k*t/L) for t in range(L))/L
            close("modes", projection, coeff*np.exp(1j*k*phase))
        for r in (1, 2):
            f = sign*np.cos(r*phase)
            lam = 4*sin(pi*r/L)**2
            c = np.cos(pi*r/L)
            close("Green", laplace(f)-lam*f, 2*c*(d-(-1)**r*np.roll(d, L//2)))
            convolved = np.fft.ifft(np.fft.fft(f)*np.fft.fft(G)).real
            q += (f-lam*convolved)/(4*c)
        for m in range(L+1):
            out = q-np.roll(q, m)
            close("Green", out, (j < m)-m/L)
            total += 1
        weight = 2*((j+L//4) % L < L//2)-4*((j-3*L//8) % L < L//4)
        close("modes", np.mean(weight*np.exp(1j*phase)), (2+2*sqrt(2))/(L*sin(pi/L)))
    print("Modes      10 periods,", total, "exact-shape step reconstructions, 20 projections")


def positive_ring():
    # Positive reversible two-state paths, including a nonzero mean.
    L = 8
    paths = np.array(list(product(range(2), repeat=L)), dtype=int)
    second = np.roll(paths, -1, axis=1)
    phase = 2*pi*(np.arange(L)+.5)/L
    sign = np.where(np.arange(L) < L//2, 1, -1)
    count = 0
    for p in ((2, 1, 2), (8, 3, 5), (7, 2, 1), (11, 4, 13)):
        a, b, c = p
        assert a*c > b*b
        K = np.array([[a, b], [b, c]], dtype=float)
        prob = K[paths, second].prod(axis=1)
        close("reflection", prob.sum(), np.trace(np.linalg.matrix_power(K, L)))
        prob /= prob.sum()
        for h in (np.array([[3, 2], [2, 7]]), np.array([[-1, 4], [4, -3]])):
            w = h[paths, second]
            for r in range(4):
                u = w*np.cos(r*phase)
                diff, both = u@sign, u.sum(axis=1)
                for t in (0., .3, 1., 2., 5., 10.):
                    for k in (1, 2, 3):
                        le(prob @ np.maximum(abs(diff)/2-t, 0)**k,
                           prob @ np.maximum(abs(both)-t, 0)**k)
                        count += 1
                for i, j in product(range(2), repeat=2):
                    mask = (paths[:, 0] == i) & (paths[:, L//2] == j)
                    pp = prob[mask]/prob[mask].sum()
                    left = np.round(u[mask, :L//2].sum(1), 9)
                    right = np.round(u[mask, L//2:].sum(1), 9)
                    close("reflection", pp@left, pp@right, 2e-8)
                    close("reflection", pp@(left*right), (pp@left)*(pp@right), 2e-8)
    print("Reflection 4 reversible positive rings, 256 paths each,", count, "convex tests")


def tilted_edges():
    nodes, weights = np.polynomial.legendre.leggauss(144)
    theta = pi*(1+nodes)/2
    sinw = weights*np.sin(theta)**2
    tests = 0
    for a in (0.1, 1., 3., 7., 21., 60.):
        w = a*(1-np.cos(theta))
        for d in (.75, .875, 1., 1.125, 1.25):
            # Compare tilt on a sphere with the normalized scaled q_{d a}.
            m1 = np.dot(w, sinw*np.exp(-d*w))/np.dot(sinw, np.exp(-d*w))
            k = d*a*(1-np.cos(theta))
            m2 = np.dot(k, sinw*np.exp(-k))/(d*np.dot(sinw, np.exp(-k)))
            close("Haar", m1, m2)
            # Integrate the derivative of exp(-d*w) [w(2a-w)]^(3/2).
            p = sinw*np.exp(-d*w)
            close("Haar", np.dot(p, 3*(a-w)-d*w*(2*a-w))/p.sum(), 0.)
            # Direct density quadrature, with w, not theta, as observable.
            if a >= 3:
                ratio = np.exp(-np.array([1., 1.5, 2.]))
                ratio *= np.sqrt(np.array([1., 1.5, 2.])*(2*a-np.array([1., 1.5, 2.])))
                ratio /= a*a*(pi/2)*np.dot(sinw, np.exp(-w))
                le(exp(-2)/2, ratio)
            tests += 1
    # Independent numerical convolution. Opposite tilt ratios cancel even
    # after non-identical root parameters are mixed in the convolution.
    z = np.arange(1025)/64
    p = np.ones(1)
    for a in (3., 4., 6., 8.):
        dens = np.exp(-z)*np.sqrt(np.maximum(0., z*(2*a-z)))
        p = np.convolve(p, dens/dens.sum())
    idx = np.arange(len(p))
    cnt = 0
    for tilt in (-.25, -.125, .125, .25):
        q = np.ones(1)
        for a in (3., 4., 6., 8.):
            dens = np.exp(-(1-tilt)*z)*np.sqrt(np.maximum(0., z*(2*a-z)))
            q = np.convolve(q, dens/dens.sum())
        scaled = p*np.exp(tilt*idx/64)
        close("Haar", q, scaled/scaled.sum())
        for i in (140, 270, 410, 590, 800, 1050):
            for gap in (1, 17, 32, 64):
                close("Haar", p[i-gap]*p[i+gap]/p[i]**2, q[i-gap]*q[i+gap]/q[i]**2)
                cnt += 1
    for m in range(2, 1000):
        le((sqrt(7*pi/m)+2/(m-1))/pi, 4/sqrt(m))
    print("Haar      ", tests, "tilts,", cnt, "opposite-density ratios, 998 uniform-sum bounds")


def normalized(weights):
    s = sum(weights)
    return tuple(F(x, s) for x in weights)


def average_two(p):
    ans = Counter()
    for (x, u), (y, v) in product(p.items(), repeat=2):
        assert (x+y) % 2 == 0
        ans[(x+y)//2] += u*v
    assert sum(ans.values()) == 1
    return ans


def marks_and_folds():
    # A lattice surrogate for the *logic* of DMO6–18. In the counting version
    # each diagonal pair contributes p_i^2 exactly to the mean at i.
    tests, propagation, overlaps = 0, 0, 0
    for seed in range(20):
        M, n = 2+seed % 4, 4+seed % 5
        prior = normalized([20+((seed+2*i) % 5) for i in range(M)])
        a = max(prior)
        leaf = [dict(zip(range(0, 4*n, 4), normalized([
            1+((j+1)**2+seed*(i+1)+3*j*i) % 9 + 17*(j == (i+seed) % n)
            for j in range(n)]))) for i in range(M)]
        half = [average_two(p) for p in leaf]
        root = [average_two(p) for p in half]
        grid = list(range(4*(n-1)+1))
        rng = range(M)
        mode = {u: max(rng, key=lambda i: prior[i]*root[i][u]) for u in grid}
        delta, Q = F(0), F(1)
        for u in grid:
            post = [prior[i]*root[i][u] for i in rng]
            delta += sum(post)-max(post)
            Q -= sum(x*x for x in post)/sum(post)
        assert delta <= Q <= 2*delta
        for width in (1, 3, 6, 15, 39):
            bins = [grid[j:j+width] for j in range(0, len(grid), width)]
            base, mid, end = [], [], []
            for D in bins:
                errors = []
                for group in (root, half, leaf):
                    errors.append(sum(prior[i]*p for i in rng for u, p in group[i].items()
                                      if u in D and mode[u] != i))
                base.append(errors[0])
                mid.append(errors[1])
                end.append(errors[2])
                for k, (child, parent) in enumerate(((half, root), (leaf, half))):
                    for j in rng:
                        f = {u: p for u, p in child[j].items() if u in D and mode[u] != j}
                        p, q = sum(f.values()), sum(x*x for x in f.values())
                        z = sum(parent[j][u] for u in D if mode[u] != j)
                        hits = [u for u in D if mode[u] == j]
                        cost = sum(w*f.get(2*u-v, 0) for u in hits for v, w in f.items())
                        assert q <= z and p*p <= z+cost and cost <= len(hits)*q
                        assert p*p <= z*(1+len(hits))
                        tests += 1
                    assert errors[k+1]**2 <= (1+a*len(D))*errors[k]
                    propagation += 1
            assert sum(base) == delta
            assert sum(v**2 for v in mid) <= (1+a*width)*delta
            assert sum(v**4 for v in end) <= (1+a*width)**3*delta
        # DMO48–52. Evaluate the transported submeasure with the original
        # common mark, then compare it with the two unweighted TV budgets.
        weighted, plain = Counter(), Counter()
        for j in rng:
            old = {u: min(root[j][u], half[j][u]) for u in grid}
            new = {u: min(leaf[j].get(u, 0), old[u]) for u in grid}
            w = {u: new[u]/p for u, p in leaf[j].items()}
            assert sum(new.values()) <= sum(old.values())
            for u in grid:
                assert new[u] <= old[u] <= root[j][u]
            d1 = 1-sum(old.values())
            d2 = 1-sum(min(leaf[j].get(u, 0), half[j][u]) for u in grid)
            assert 1-sum(new.values()) <= d1+d2
            for (u, p), (v, q) in product(leaf[j].items(), repeat=2):
                raw = prior[j]*p*q
                key = (u, v, j)
                weighted[key] += raw*min(w[u], w[v])
                plain[key] += raw
        err = sum(p for (u, v, j), p in weighted.items() if mode[u] != j or mode[v] != j)
        assert err <= 2*delta
        overlaps += check_pair(weighted, prior, mode, (1, M))
        overlaps += check_pair(plain, prior, mode, (1, M))
    print("Folds     ", tests, "exact midpoint estimates,", propagation,
          "averaged error bounds,", overlaps, "table comparisons")


def hvalue(P, k):
    return sum(min(a*b, k*P.get((u, y), 0)*P.get((x, v), 0))
               for (u, v), a in P.items() for (x, y), b in P.items())


def check_pair(joint, prior, mode, roots):
    m, h, P = Counter(), Counter(), Counter()
    for (u, v, j), p in joint.items():
        i, k = mode[u], mode[v]
        P[u, v] += p
        h[i, k] += p
        if i == j == k:
            m[j] += p
    s, good = sum(P.values()), sum(m.values())
    err = s-good
    assert all(m[i] <= prior[i] for i in m)
    assert sum(p for (i, j), p in h.items() if i != j) <= err
    sq, a = sum(p*p for p in m.values()), max(prior)
    for r in roots:
        k = r*r
        exact = hvalue(P, k)
        tagged = hvalue(h, k)
        assert exact <= tagged <= s*s
        full = sum(min(m[i]*m[j], k*h[i, j]*h[j, i])
                   for i in m for j in m if i != j)
        assert full <= r*a*err
        assert tagged <= s*s-good*good+sq+full
        assert exact <= 2*s*err+sq+r*a*err
    return len(roots)


def exact_tables():
    # Irregular positive joint label tables. The true label is deliberately
    # not a function of either report, including on the retained rectangles.
    tests = restricted = grouped = 0
    for b in range(36):
        n, M = 3+b % 4, 2+b % 3
        D = range(n)
        mode = {i: (i*i+3*i+b*i+2*b) % M for i in D}
        raw = {(i, j, a): 1+((2+i)*(3+j)*(a+b+1)+b*b+3*i) % 11 +
               (50+b)*(mode[i] == mode[j] == a) for i, j, a in product(D, D, range(M))}
        mass = sum(raw.values())
        p = {key: F(v, mass) for key, v in raw.items()}
        prior = [sum(z for (_, _, j), z in p.items() if j == a) for a in range(M)]
        tests += check_pair(p, prior, mode, (1, M, 2*M, 10*M))
        for h in (1, 2, n-1):
            part = {key: v for key, v in p.items() if max(key[:2]) < h}
            restricted += check_pair(part, prior, mode, (1, M))
        for r in (1, M, 3*M):
            k = r*r
            # Apply DMO23–25 with a disjoint first-coordinate partition and
            # its sevenfold enlargement on the whole integer line.
            P = {(i, j): sum(p[i, j, a] for a in range(M)) for i, j in product(D, repeat=2)}
            curve = hvalue(P, k)
            cost = F(0)
            p_gap = sum(v for (i, j), v in P.items() if abs(i-j) > 1)
            pi0 = sum(v*v for v in prior)
            total_s = total_e4 = total_min = F(0)
            for c in D:
                sub = {key: v for key, v in p.items()
                       if abs(key[0]-c) <= 3 and abs(key[1]-c) <= 3}
                s = sum(sub.values())
                e = sum(z for (i, j, a), z in sub.items() if not mode[i] == mode[j] == a)
                y = r*max(prior)*e
                m = min(s*s, y)
                assert m**7 <= s**6*y**4
                assert m**3 <= s**2*y**2
                cost += 2*s*e+m
                total_s += s
                total_e4 += e**4
                total_min += m
            assert total_min**7 <= total_s**6*(r*max(prior))**4*total_e4
            assert total_s <= 7
            assert curve <= pi0 + 2*p_gap + k*p_gap**2 + cost
            grouped += 1
    print("Exchange  ", tests, "full,", restricted, "restricted and", grouped,
          "sevenfold grouped rational comparisons")


def full_code():
    # DMO53–54 with M=2, r=1. Continuous independent remainders are
    # unnecessary for the integer parity and independence computations.
    total, ambiguous = 0, 0
    J = Counter()
    rows = list(product((0, 1), repeat=3))
    for mark in range(2):
        local = Counter()
        for bits in product(rows, repeat=4):
            public, private = (9, 1) if mark == 0 else (1, 9)
            values = [[public*c+private*a, public*c+private*b] for a, b, c in bits]
            x = sum(sum(row) for row in values)
            u, v = values[0][0]+values[1][0], sum(values[2])
            J[u, v] += 1
            local[u] += 1
            decoded = [j for j, digit in enumerate((x % 9, x//9)) if digit % 2]
            assert not decoded or decoded == [mark]
            ambiguous += not decoded
            total += 1
        if mark:
            assert local == prev
        prev = local
    left, right = Counter(), Counter()
    for (u, v), n in J.items():
        left[u] += n
        right[v] += n
    assert all(J[u, v]*total == left[u]*right[v] for u in left for v in right)
    assert hvalue(J, 1) == total*total and 2*ambiguous == total
    cases = 0
    for d, n in ((2, 4), (2, 5), (3, 3), (3, 4), (3, 5), (4, 3)):
        sets = defaultdict(list)
        for v in product(range(d), repeat=n):
            sets[sum(x*x for x in v)].append(sum(x*(4*d)**i for i, x in enumerate(v)))
        code = max(sets.values(), key=len)
        assert len(code)*(1+n*(d-1)**2) >= d**n
        pairs = Counter(x+y for x, y in product(code, repeat=2))
        assert sum(pairs[2*z] for z in code) == len(code)
        assert sum(p*pairs[4*z-u] for z in code for u, p in pairs.items()) == len(code)
        cases += 1
    print("Controls  ", total, "marked parity configurations,", cases, "integer sphere codes")


def cubes():
    # Exact finite geometry and translation identities. The synthetic law
    # y_c = A/V + R_c/sqrt(V) has A uniform in {-a,a} and independent
    # Rademacher R_c. No assumption is made that this is a gauge field.
    count = phases = pressures = 0
    for L, m in ((8, 1), (16, 2), (24, 3), (24, 2)):
        shape, V = (L,)*4, L**4
        f = m**4/V
        axis = np.arange(L)
        dist = np.minimum(axis, L-axis)
        overlap = np.ones(shape, dtype=int)
        far = np.zeros(shape, dtype=bool)
        for j in range(4):
            pos = tuple(-1 if k == j else 1 for k in range(4))
            overlap *= np.maximum(0, m-dist.reshape(pos))
            far |= dist.reshape(pos) >= 2*m
        a0 = axis.reshape(-1, 1, 1, 1)
        cos0 = np.cos(2*pi*a0/L)
        coeff = f*sin(pi*m/L)/(m*sin(pi/L))
        assert np.all(overlap[far] == 0)
        assert np.count_nonzero(~far) <= 256*f*V
        le(0., cos0.ravel()[dist < 2*m])
        # Direct convolution on a nonstationary test array followed by
        # uniform random translation and comparison to the Fourier identity.
        indices = np.arange(V).reshape(shape)
        y = np.cos(indices**.53) + np.sin(2*pi*a0/L)
        box = y.copy()
        for d in range(4):
            box = sum(np.roll(box, -i, axis=d) for i in range(m))
        cent = box-box.mean()
        cov = np.fft.ifftn(np.abs(np.fft.fftn(cent))**2).real/V
        first = np.sum(y*np.exp(2j*pi*a0/L))
        close("cubes", np.mean(cov*cos0), coeff**2*abs(first)**2)
        for amplitude in (0., 3., 99.):
            covariance = overlap/V+(amplitude*f)**2
            close("cubes", covariance[far], (amplitude*f)**2)
            close("cubes", np.mean(covariance*cos0), coeff**2)
            d2 = 2*f
            le(coeff**2, 256*f*d2/2)
            for t in (.125, 1., 4., 23.):
                phase_cov = np.cos(t/L**2)**(2*(m**4-overlap))
                term = np.mean(cos0*phase_cov)
                le(term, 256*f*t*t*d2/2)
                phases += 1
            for lam in (.125, 1., 2., 7.):
                def logcosh(v):
                    return np.logaddexp(v, -v)-log(2)
                P = 2*(V*logcosh(lam/L**2)+logcosh(amplitude*lam))
                small = 2*(m**4*logcosh(lam/L**2)+logcosh(f*amplitude*lam))
                le(small, f*P)
                fourth = ((f*amplitude)**4+6*f*(f*amplitude)**2+
                          (3*m**8-2*m**4)/V**2)
                le(lam**4*fourth, 24*exp(small))
                pressures += 1
            count += 1
    for q in range(8, 81):
        for w in (0, 1, q*q, 2*q**3, 10**8):
            t = F(q**4, q*q+w)
            assert t*t+t*w <= q**4 and q*q/t == 1+F(w, q*q)
    print("Cubes     ", count, "translated covariance profiles,", phases,
          "phase tests,", pressures, "pressure tests, 365 exact budgets")


def physical():
    L = 8
    coords = np.indices((L,)*4)
    theta = np.sin(np.arange(L**4*4).reshape(L, L, L, L, 4)*.17)
    def abelian(p):
        return np.stack([np.cos(p[..., i]+np.roll(p[..., j], -1, axis=i)
                                -np.roll(p[..., i], -1, axis=j)-p[..., j])
                         for i, j in combinations(range(4), 2)])
    base = abelian(theta)
    for i in range(4):
        shifted = theta.copy()
        shifted[..., i] += .17
        close("U1", base, abelian(shifted))
        assert abs(np.exp(1j*.17*L)-1) > 1
    v1, v3 = 1/tanh(pi/32), 1/tanh(3*pi/32)
    for nc in (1, 3):
        assert 0 < (4*v1*v3/(v1+v3)**2)**nc < 1
        assert F(3*nc*(L**4-1), 2*L**4) < F(3*nc, 2)
        for N in (1024, 4096, 16384):
            # a_lat=1/N with longitudinal extent x_b=N.
            E = 2*N*asinh(sin(pi/N**2))
            close("longitudinal", E*N, 2*pi, 1e-10)
            le(2*E, 4*pi/N)
            assert 0 < 8*sin(pi/N**2)**2 < 1/(N**3)
            assert 4*sin(pi/N)**2*log(N) < .001
            assert F(8, N) <= F(1, 128) and F(1, N) < F(1, 1000)
    assert F(4, 3)**3 == F(64, 27) and 2-40*F(1, 20) == 0
    q = exp(-.5)
    close("conformal", (1+3*q)*(1+3*q**3)-(1+3*q*q)**2, 3*q*(1-q)**2)
    for k in (1, L//4):
        z = 2*pi*k*coords[0]/L
        close("UV", np.cos(z)**2+np.sin(z)**2, 1)
    close("UV", 8*sin(pi/4)**2, 4)
    print("Physical   4 U(1) shifts, Maxwell 1/3 colors, both orders, thermal/UV controls")


if __name__ == "__main__":
    assert len(sys.argv) == 1 or sys.argv[1:] == ["--lean"]
    metadata()
    surface()
    modes()
    positive_ring()
    tilted_edges()
    marks_and_folds()
    exact_tables()
    full_code()
    cubes()
    physical()
    print("Relative or absolute numerical residual by group")
    for section in sorted(RESIDUALS):
        print("  %-16s %.3g" % (section, RESIDUALS[section]))
    if "--lean" in sys.argv:
        lean()
