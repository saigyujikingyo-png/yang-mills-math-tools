"""Finite checks for SPL. No production sampling or external data."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import math
import os
import re
import subprocess
import sys

import numpy as np


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Read-only Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    source = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(source)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    names = re.findall(r"^theorem (\w+)", source.read_text(), re.MULTILINE)
    results = re.findall(r"'Spline246\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Spline246\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(names) == 50
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)



TOL = 4e-10


def near(x, y, message=""):
    err = np.max(np.abs(np.asarray(x) - y))
    assert err <= TOL * (1 + np.max(np.abs(y))), (message, err)


def mean(p, f):
    return np.sum(p * f)


def table(p):
    """Binary atoms indexed by bit string. Cache actual projected log laws."""
    atoms = np.arange(len(p))
    assert len(p) & (len(p) - 1) == 0 and p.min() > 0
    near(p.sum(), 1)
    cache = {}

    def mask(indices):
        return sum(1 << i for i in indices)

    def logp(indices):
        key = mask(indices)
        if key not in cache:
            z = atoms & key
            cache[key] = np.log(np.bincount(z, weights=p)[z])
        return cache[key]

    def info(a, b, c=frozenset()):
        assert (a & b) <= c
        return logp(a | b | c) + logp(c) - logp(a | c) - logp(b | c)

    def proj(f, indices):
        z = atoms & mask(indices)
        return (np.bincount(z, weights=p * f)[z] /
                np.bincount(z, weights=p)[z])

    return info, proj, logp


def round_chain(rng, last=4, period=10):
    """One observed bit per transition and either endpoint convention."""
    nbits = 2 * (last + 1) + last
    atoms = np.arange(1 << nbits)
    state = [(atoms >> (2 * h)) & 3 for h in range(last + 1)]
    site = lambda h: {2 * h, 2 * h + 1}
    edge = lambda h: 2 * (last + 1) + h

    def walk(i, j):
        return set(range(2 * i, 2 * j + 2)) | {edge(k) for k in range(i, j)}

    b = rng.uniform(0.01, 1, (4, 4)) ** 3
    b += np.diag(rng.uniform(0.1, 1.6, 4))
    S = b @ b.T
    S /= np.linalg.eigvalsh(S)[-1]
    powers = [np.linalg.matrix_power(S, k) for k in range(period + 1)]
    tr = np.array([np.trace(a) for a in powers])
    diag = np.sqrt(np.diag(powers[period]))
    share = rng.uniform(0.08, 0.92, (4, 4))
    share = 0.5 * (share + share.T)
    arc = np.ones_like(atoms, dtype=float)
    for i in range(last):
        x, y = state[i:i+2]
        obs = (atoms >> edge(i)) & 1
        arc *= S[x, y] * np.where(obs == 1, share[x, y], 1 - share[x, y])
    p = arc * powers[period-last][state[-1], state[0]] / tr[period]
    info, _, _ = table(p)
    G = np.zeros(period + 1)
    for j in range(1, period + 1):
        g = powers[j] * powers[period-j] / tr[period]
        G[j] = np.sum(g * np.log(powers[j]))
        near(g.sum(), 1)
    assert np.diff(G[1:], n=2).min() >= -TOL
    assert np.all(G[1:] >= G[-1] - TOL)
    assert np.all(G[1:] - G[-1] <= np.log(tr[1:] / tr[-1]) + TOL)
    r = (period - last) // 2
    slope = math.log(tr[r] / tr[-1]) / (period - last - r)
    assert np.all(-np.diff(G[period-last:]) <= slope + TOL)
    c0 = np.sqrt(np.diag(powers[period-last]))
    q0 = arc * c0[state[0]] * c0[state[last]]
    q0 /= q0.sum()
    marked = p * (0.02 + ((rng.integers(100, size=len(p)) % 9) == 0))
    marked /= marked.sum()
    bound = (marked / p).max() * tr[period-last] / tr[-1]
    assert np.max(marked / q0) <= bound + TOL
    _, pq0, _ = table(q0)
    for public in [False, True]:
        def report(i, j):
            left, right = (i, j + 1) if public else (i + 1, j)
            return {edge(k) for k in range(i, j)} | {2*k for k in range(left, right)}

        def score(i, j):
            return info(site(i), site(j), report(i, j))

        f = [0] + [mean(p, score(0, n)) for n in range(1, last+1)]
        g = [0]
        A, X = site(0), site(1)
        for n in range(1, last):
            F, Y = report(1, n+1), site(1+n)
            g.append(mean(p, info(A, F, X)))
            y = mean(p, info(A, Y, X))
            near(y, G[period-n-1] - G[period-n] + G[-1] - G[-2], "SPL4")
            assert g[-1] <= y + TOL <= slope + 2*TOL
            assert f[n+1] - f[n] <= slope + TOL
            for ell in range(1, n):
                assert f[n] - f[n+1] <= f[ell]/(n-ell) + 2*slope + TOL
        for n in range(1, last-1):
            Y, D = site(n+1), site(n+2)
            F = report(1, n+1)
            L = report(0, n+1) - F
            R = report(1, n+2) - F
            U, V = [L, A, X], [R, D, Y]
            corners = np.zeros_like(p)
            for i, j in product([0, 2], repeat=2):
                corners += info(U[i], V[j], F.union(*U[:i], *V[:j]))
            closure = info(A, D, X | Y)
            diff = score(1, n+1) + score(0, n+2) - score(0, n+1) - score(1, n+2)
            near(diff, corners + closure - info(L, D, Y | F) - info(A, R, X | F),
                 "pointwise circular correction")
            near(f[n] + f[n+2] - 2*f[n+1],
                 mean(p, corners + closure) - 2*(g[n+1]-g[n]), "SPL5")
            near(mean(p, closure),
                 G[period-n-2] + G[period-n] - 2*G[period-n-1], "SPL2")
        for n in range(1, last+1):
            for keep in [set(), site(0)]:
                first = pq0(marked / q0, walk(0, n))
                second = pq0(first, walk(n, last) | report(0, last) | keep)
                near(second, pq0(marked / q0, report(0, n) | site(n) | keep),
                     "SPL18 marked moving wall")
        # The one-step Hellinger comparison and both posterior martingales.
        def hell(a, b, c):
            return mean(p, np.expm1(-info(a, b, c)/2)**2)
        def costs(n, width):
            f0, f1 = report(0, n), report(0, n+width)
            return (hell(site(0), f1-f0, f0),
                    hell(site(0), site(n), f1 | site(n+width)))
        for width in range(1, last):
            al, bl = costs(last-width, width)
            for n in range(1, last-width+1):
                ash, bsh = costs(n, width)
                assert al <= 8*(ash + (last-width-n)*slope) + TOL
                assert bl <= 4*bsh + TOL
        _, project_p, logp = table(p)
        F = lambda n: report(0, n)
        Hn = lambda n: F(last) | walk(n, last)
        X0 = site(0)
        for n in range(1, last):
            aj, bj = costs(n, 1)
            cj = hell(X0, Hn(n), Hn(n+1))
            uj = info(X0, Hn(n), F(n) | site(n))
            assert mean(p, uj) <= (last-n)*slope + TOL
            assert bj <= 2*cj + 2*(last-n-1)*slope + TOL
            near(hell(X0, Hn(n), Hn(last)), costs(n, last-n)[1], "SPL20f")
        ends = []
        for sequence in [[F(j) for j in range(1, last+1)],
                         [Hn(j) for j in range(last, 0, -1)]]:
            base = logp(X0 | sequence[0]) - logp(sequence[0])
            M = [np.exp(base + logp(c) - logp(X0 | c)) for c in sequence]
            spent = 0
            for j, (m0, m1) in enumerate(zip(M, M[1:])):
                near(project_p(m1, X0 | sequence[j]), m0, "posterior martingale")
                cost = (1-np.sqrt(m1/m0))**2
                near(mean(p, cost), hell(X0, sequence[j+1], sequence[j]))
                spent += mean(p, np.sqrt(m0)*cost)
            near(spent, 2*(1-mean(p, np.sqrt(M[-1]))), "SPL20e")
            ends.append(-np.log(M[-1]))
        near(ends[0]+ends[1],
             score(0, 1) + info(X0, Hn(1), F(1) | site(1)) - score(0, last),
             "SPL20a terminal sum")
        event = (np.arange(4) % 2 == 1).astype(float)
        corr = [np.trace(np.diag(event) @ powers[j] @ np.diag(event)
                         @ powers[period-j])/tr[-1] for j in range(period+1)]
        near(min(corr), corr[period//2], "SPL20g half-period event")
        # The central arc has length one. Its entire field consists of the
        # two walls and its single observed transition.
        s, t = 1, 2
        C, whole = report(s, t), report(0, last)

        def boundary(i, j):
            a = powers[i] @ diag
            b = powers[last-j] @ diag
            return (powers[period-(j-i)][state[i], state[j]] /
                    (a[state[i]] * b[state[j]]))

        rstar = boundary(0, last) / boundary(s, t)
        q = p / rstar
        mu = q * np.exp(-score(s, t))
        _, project_q, _ = table(q)
        _, project, _ = table(mu)
        w = p / mu
        # SPL20h-i. Test the open-arm likelihood coarsenings directly.
        qinfo, _, _ = table(q)
        L0 = report(0, t) - C
        Rv = report(s, last) - C
        w0 = q/mu
        w1 = project(w0, C | site(0) | L0 | site(t))
        w2 = project(w0, whole | site(0) | site(last))
        near(np.log(w0/w1), qinfo(site(t), site(s), C | L0 | site(0)))
        near(np.log(w1/w2), qinfo(site(0) | L0, site(t), C | Rv | site(last)))
        near(project(w0, C | walk(t, last) | L0),
             np.exp(qinfo(site(t), L0, C)))
        near(project(w0, C | walk(0, s) | Rv),
             np.exp(qinfo(site(s), Rv, C)))
        eps = mean(p, np.log(rstar))
        extra = sum(np.sum(diag**2 * np.log((powers[k] @ diag) / diag) / tr[-1])
                    for k in [s, last - t])
        near(eps, G[period-last] - G[period-(t-s)] + extra, "SPL7")
        assert -TOL <= eps <= (last-t+s)*slope + TOL
        H = f[t-s] - f[last] + eps
        assert H >= -TOL
        L = lambda i: report(i, t) - C
        R = lambda j: report(s, j) - C
        for full in [walk(0, s) | whole, walk(t, last) | whole, whole]:
            assert mean(p, np.log(project(w, full))) <= H + TOL
        for i, j in product(range(s + 1), range(t, last + 1)):
            left = walk(0, i) | L(0)
            right = walk(j, last) | R(last)
            F = report(i, j)
            assert F == C | L(i) | R(j)
            rij = project_q(rstar, walk(i, j))
            near(rij, boundary(i, j) / boundary(s, t), "SPL7 projection")
            dij = project(w, C | left | right)
            joint = project(w, F | site(i) | site(j))
            near(joint, dij * rij / rstar, "SPL13 joint")
            ml = project(w, F | site(i))
            mr = project(w, F | site(j))
            m0 = project(w, F)
            near(score(i, j), np.log(joint*m0/ml/mr), "true marginal ratio")
            near(score(i, j) - score(s, t),
                 np.log(dij/w) + np.log(rij) + np.log(m0) - np.log(ml) - np.log(mr),
                 "SPL13")
            left1 = project(w, C | walk(i, s) | R(last))
            left2 = project(left1, C | left | R(last))
            near(ml, project(left2, C | walk(0, s) | R(j)), "three left projections")
            right1 = project(w, C | walk(t, j) | L(0))
            right2 = project(right1, C | right | L(0))
            near(mr, project(right2, C | walk(t, last) | L(i)), "three right projections")
            if i == 0 and j == last:
                ds = [mean(p, np.log(x)) for x in [w, joint, ml, mr, m0]]
                near(H, ds[0] - ds[1] + ds[2] + ds[3] - ds[4], "SPL9")
                assert ds[0] - ds[1] <= H + TOL
    return len(p)


def four_and_half(rng):
    p = np.exp(rng.uniform(-8, 8, 16))
    p /= p.sum()
    info, _, _ = table(p)
    x, y, f, g = ({j} for j in range(4))
    near(info(x, y, f | g), info(x, y, f) + info(x, y, g)
         + info(f, g, x | y) + info(f, g) - info(x, y)
         - info(f, g, x) - info(f, g, y), "SPL27")
    p = np.exp(rng.uniform(-9, 9, (3, 4, 5)))
    p /= p.sum()
    a = rng.uniform(0.01, 1, (3, 1, 5))
    b = rng.uniform(0.01, 1, (1, 4, 5))
    a /= a.sum(axis=0, keepdims=True)
    b /= b.sum(axis=1, keepdims=True)
    B = np.max(p/a/b, axis=(0, 1))
    z = p.sum(axis=(0, 1))
    expo = p*z/p.sum(axis=0, keepdims=True)/p.sum(axis=1, keepdims=True)
    lhs = np.sum(p * np.sqrt(expo))
    middle = np.sum(np.sqrt(z*B))
    weight = np.exp(rng.uniform(-3, 3, 5))
    rhs = math.sqrt(np.sum(z*weight) * np.sum(B/weight))
    assert 1 - TOL <= lhs <= middle + TOL <= rhs + 2*TOL


def forest(q, g, ny, nz):
    """Check one-link triangularity and no duplicated plaquettes on a periodic yz grid."""
    verts = list(product(range(ny), range(nz)))

    def step(v, a):
        y, z = v
        return ((y+1) % ny, z) if a == 1 else (y, (z+1) % nz)

    have, targets, faces = set(), set(), set()

    def edge(r, j, v, a):
        return (r, j, *v, a)

    def add(r, j, v, a, target):
        z = step(v, a)
        face = (r, j, *v, a)
        plaquette = {edge(r, j, v, 0), edge(r, j, z, 0),
                     edge(r, j, v, a), edge(r, j+1, v, a)}
        assert len(plaquette) == 4 and face not in faces
        assert plaquette - have == {target}
        have.add(target)
        targets.add(target)
        faces.add(face)

    for r in range(q):
        for v, a, j in product(verts, [1, 2], [0, g]):
            have.add(edge(r, j, v, a))
        for v, j in product(verts, range(g-1)):
            have.add(edge(r, j, v, 0))
        have.add(edge(r, g-1, (0, 0), 0))
        for j, v, a in product(range(g-1), verts, [1, 2]):
            add(r, j, v, a, edge(r, j+1, v, a))
        for y, z in verts[1:]:
            v, a = ((y-1, z), 1) if y else ((y, z-1), 2)
            add(r, g-1, v, a, edge(r, g-1, (y, z), 0))
    assert len(faces) == len(targets) == q*((2*g-1)*ny*nz-1)
    assert len(have) == q*(g + 2*(g+1))*ny*nz
    return len(faces)


def haar():
    """Radial S^3 quadrature with the normalized second-kind Chebyshev rule."""
    n = 1024
    theta = math.pi * np.arange(1, n+1) / (n+1)
    weight = 2*np.sin(theta)**2/(n+1)
    near(weight.sum(), 1)
    def z(d):
        return np.sum(weight * np.exp(-d*(1-np.cos(theta))))
    grid = np.geomspace(1e-7, 1000, 106)
    for b in grid:
        assert 1-TOL <= z(b/2)/z(6*b) <= 12**1.5 + TOL
    return len(grid)


def six():
    """Exact rational channel and unmasked conditional endpoint scores."""
    masses = [Fraction(1, 8), Fraction(3, 4), Fraction(1, 8)]
    for h in range(1, 17):
        theta = Fraction(h, 17)
        inc = {i: Fraction(0) for i in range(6)}
        for a, pa in zip([-1, 0, 1], masses):
            for b in [0, 1]:
                inc[(a+3*b) % 6] += pa*(1 + (-1)**b*theta)/2
        assert sum(inc.values()) == 1 and min(inc.values()) > 0
        eigen = [Fraction(1), Fraction(1, 2), Fraction(-1, 2),
                 Fraction(-1), Fraction(-1, 2), Fraction(1, 2)]
        for j in range(6):
            value = sum(inc[i]*eigen[(j*i) % 6] for i in range(6))
            target = (Fraction(3, 4) + eigen[j]/4) * theta**(j%2)
            assert value == target > 0
            if j:
                assert value <= Fraction(7, 8)
        for n in range(1, 5):
            # Aggregate all paths by residues and two private endpoint bits.
            law = {}
            for path in product(range(6), repeat=n+1):
                sequence = tuple(z % 3 for z in path)
                p = Fraction(1, 6)
                for a, b in zip(path, path[1:]):
                    p *= inc[(b-a) % 6]
                if sequence not in law:
                    law[sequence] = [Fraction(0)]*4
                law[sequence][2*(path[0]//3) + path[-1]//3] += p
            for f, values in law.items():
                total = sum(values)
                assert values[0]+values[1] == total/2
                assert values[0]+values[2] == total/2
                step = sum((b-a+1) % 3 - 1 for a, b in zip(f, f[1:]))
                for i, v in enumerate(values):
                    delta = f[-1] + 3*(i % 2) - f[0] - 3*(i//2) - step
                    assert delta % 3 == 0
                    sign = (-1)**((delta//3) % 2)
                    assert 4*v/total == 1 + sign*theta**n

    # In the product-mask model each one-sided report is independent of Z.
    for residues in product(range(3), repeat=4):
        seen = set()
        for mask in product(range(3), repeat=4):
            report = tuple((z-u) % 3 for z, u in zip(residues, mask))
            assert tuple((v+u) % 3 for v, u in zip(report, mask)) == residues
            seen.add(report)
        assert len(seen) == 3**4
    for k in [100, 10**3, 10**5, 10**10, 10**20]:
        value = []
        for sign in [-1, 1]:
            n = int(k * (1 + sign / math.sqrt(math.log(k))))
            rho = math.exp(-math.log(k)*n/(2*k))
            pos, neg = math.log1p(rho), math.log1p(-rho)
            # Algebraic rearrangement avoids subtracting nearly identical terms.
            mu = 0.5*k*(math.log1p(-rho**2) + rho*(pos-neg))
            var = k*(1-rho**2)*(pos-neg)**2/4
            assert abs(mu/(k*rho**2) - 0.5) < rho**2 + TOL
            assert abs(var/(k*rho**2) - 1.0) < rho**2 + TOL
            value.append(mu)
        assert value[0] > value[1]
        print(f"six-state ideal means k={k}: {value[0]:.6g}, {value[1]:.6g}")


def nested_checks(rng):
    """Finite stopping test including all orders of three nested projections."""
    events = 0
    rho = rng.uniform(0.1, 1, 256)
    rho /= rho.sum()
    w = np.exp(rng.uniform(-8, 8, len(rho)))
    w /= mean(rho, w)
    p = rho*w
    _, project, _ = table(rho)
    for dirs in product([-1, 1], repeat=3):
        values = []
        previous = w
        for j, direction in enumerate(dirs):
            order = rng.permutation(8)
            condition = [set(order[:i]) for i in range(9)][::direction]
            m = np.stack([project(previous, c) for c in condition]).min(axis=0)
            for thresh in np.geomspace(0.0001, 1, 18):
                assert mean(rho, previous*(m < thresh)) <= thresh + TOL
                events += 1
            previous = m
            if j == 0:
                values = [project(w, c) for c in condition]
            else:
                values = [project(v, c) for v, c in zip(values, condition)]
        supminus = -np.log(np.stack(values).min(axis=0))
        for t in np.linspace(1, 36, 73):
            threshold = math.exp(t/5)
            assert mean(p, supminus > t) <= 3/threshold + mean(p, w > threshold) + TOL
            events += 1
    return events


def polynomial_channel(rng):
    """Check the explicit positive cubature and the pinning covariance."""
    n = 768
    theta = math.pi * np.arange(1, n+1) / (n+1)
    cos = np.cos(theta)
    weight = 2*np.sin(theta)**2/(n+1)
    checks = 0
    for d in [1, 2, 3, 4, 5, 7, 8, 11, 16, 20, 24]:
        x, w = np.polynomial.legendre.leggauss(d//4 + 1)
        x, w = (1+x)/2, w/2
        ang = 2*math.pi*np.arange(d+1)/(d+1)
        nodes, masses = [], []
        for (r, wr), u, v in product(zip(x, w), ang, ang):
            nodes.append([math.sqrt(r)*math.cos(u), math.sqrt(r)*math.sin(u),
                          math.sqrt(1-r)*math.cos(v), math.sqrt(1-r)*math.sin(v)])
            masses.append(wr/(d+1)**2)
        assert len(nodes) == (d+1)**2*(d//4+1)
        nodes, masses = np.array(nodes), np.array(masses)
        near((nodes**2).sum(axis=1), 1)
        normalizer = mean(weight, (1+cos/4)**d)
        for _ in range(12):
            root = rng.normal(size=4)
            root /= np.linalg.norm(root)
            law = masses*(1 + np.sum(nodes*root, axis=1)/4)**d / normalizer
            near(law.sum(), 1, "SPL28a finite channel")
            assert law.min() > 0
            checks += 1
    # A fixed pin sets the first coordinate. Rotating the six-plaquette
    # field into the first two directions leaves two radial variables.
    t, wt = np.polynomial.legendre.leggauss(48)
    a, b = cos[:, None], np.sin(theta)[:, None]*t[None, :]
    tilts = 0
    for beta, angle in product([0.1, 0.25, 1, 3, 7], np.linspace(0, math.pi, 17)):
        d = math.ceil(1440*beta)
        loglaw = d*np.log1p(a/4) + 6*beta*(a*math.cos(angle)+b*math.sin(angle))
        law = np.exp(loglaw-loglaw.max()) * weight[:, None] * wt[None, :]
        law /= law.sum()
        var = 1 - mean(law, a)**2 - mean(law, b)**2
        assert -TOL <= var <= 40/d + TOL and 18*beta*var <= 0.5 + TOL
        tilts += 1
    return checks, tilts


def public_channel(rng):
    """SPL28g-j. Positive squared character kernel and two first moments."""
    number = 0
    for d in [1, 2, 3, 4, 7, 9, 12, 17]:
        r = 2*d+1
        x, w = np.polynomial.legendre.leggauss(r//4+1)
        x, w = (1+x)/2, w/2
        angles = 2*math.pi*np.arange(r+1)/(r+1)
        a, phi, psi = np.meshgrid(x, angles, angles, indexing="ij")
        nodes = np.stack([np.sqrt(a)*np.cos(phi), np.sqrt(a)*np.sin(phi),
                          np.sqrt(1-a)*np.cos(psi), np.sqrt(1-a)*np.sin(psi)],
                         axis=-1).reshape(-1, 4)
        weights = np.repeat(w/(r+1)**2, (r+1)**2)
        theta = math.pi/(d+2)
        coeff = math.sqrt(2/(d+2))*np.sin(theta*np.arange(1,d+2))
        near(np.sum(coeff**2), 1)
        near(np.sum(coeff[:-1]*coeff[1:]), math.cos(theta))
        tau = 1/(d+2)**2
        alpha = (1-tau)*math.cos(theta)
        assert 1-alpha**2 <= 12/(d+2)**2
        for _ in range(8):
            u = rng.normal(size=4)
            u /= np.linalg.norm(u)
            z = np.sum(nodes*u, axis=1)
            a0, a1 = np.ones_like(z), 2*z
            value = coeff[0]*a0 + coeff[1]*a1
            for k in range(2, d+1):
                a0, a1 = a1, 2*z*a1-a0
                value += coeff[k]*a1
            law = weights*((1-tau)*value**2 + tau)
            near(law.sum(), 1, "SPL28j mass")
            near(np.sum(nodes*law[:, None], axis=0), alpha*u, "SPL28j first moment")
            assert law.min() > 0
            number += 1
    return number


def public_scores(rng):
    # A,B depend on K only. The digitized public symbol uses F alone.
    a, b, k, f, t = ({j} for j in range(5))
    atoms = np.arange(32)
    def weight(indices):
        return np.exp(rng.uniform(-2, 2, 32)[atoms & sum(1 << j for j in indices)])
    p = weight(k | f) * weight(k | a | b) * weight(f | t)
    p /= p.sum()
    info, _, _ = table(p)
    first, second = info(a, f, t), info(a, f, t | b)
    near(info(a, b, t) - info(a, b, f), first-second, "SPL28h")
    assert max(mean(p, first), mean(p, second)) <= mean(p, info(k, f, t)) + TOL


def finite_wings(rng):
    """SPL28c-f on a positive law with a general closing factor."""
    c, u, v, l, h, x, y, a, b = ({j} for j in range(9))
    f = c | l | h
    atoms = np.arange(512)
    def factor(indices):
        return np.exp(rng.uniform(-1, 1, 512)[atoms & sum(1 << j for j in indices)])
    q = factor(c | u | v) * factor(c | u | l | x | a) * factor(c | v | h | y | b)
    q /= q.sum()
    p = q*factor(a | b | x | y)
    p /= p.sum()
    info, _, _ = table(p)
    score = info(x, y, f)
    noisy = info(a, b, f)
    loss = info(x, b, f | y) + info(a, y | b, f | x)
    gamma = info(a, y, f | b) + info(x, y | b, f | a)
    near(score+loss, noisy+gamma)
    shorter = info(u, v, c)
    extra = info(u | l | a, v | h | b, c) - shorter
    d = [info(l, v | h | b, c), info(u | a, h, c | l),
         info(a, v, f | b), info(u, b | v, f | a)]
    near(shorter + extra, noisy + sum(d), "SPL28d-e")
    near(mean(p, np.exp(-extra)), 1)
    assert -TOL <= mean(p, extra) <= mean(p, np.log(p/q)) + TOL
    near(loss + sum(d), shorter - score + extra + gamma, "SPL28f")


def main():
    if sys.argv[1:] not in [[], ["--lean"]]:
        raise SystemExit("usage: python3 check.py [--lean]")
    rng = np.random.default_rng(246)
    atoms = sum(round_chain(rng) for _ in range(12))
    print(f"{atoms} path atoms, each with two corner conventions (SPL2-10,13,18,20a-i)")
    for _ in range(96):
        four_and_half(rng)
    print("96 exact-form four-way and half-moment tables (floating point)")
    cases = list(product([1, 2], [1, 2, 3, 6, 11], [3, 5], [4, 7]))
    count = sum(forest(*case) for case in cases)
    print(f"{len(cases)} gap geometries, {count} triangular faces, {haar()} radial checks")
    print(f"{nested_checks(rng)} nested stopping checks")
    six()
    count, tilts = polynomial_channel(rng)
    print(f"{count} spherical quadrature laws, {tilts} posterior covariance tests")
    for _ in range(96):
        finite_wings(rng)
    print("96 band and endpoint information tables")
    for _ in range(96):
        public_scores(rng)
    print(f"96 public quantization tables and {public_channel(rng)} character cubature checks")
    if "--lean" in sys.argv:
        lean()
    print("SPL checks passed")


if __name__ == "__main__":
    main()

