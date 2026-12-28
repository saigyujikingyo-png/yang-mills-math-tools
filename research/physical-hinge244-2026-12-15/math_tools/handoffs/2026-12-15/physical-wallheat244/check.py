"""WHH finite checks, no field samples or writes. Optional local Lean pass."""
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
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("cached Mathlib required with --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)], env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(proc.stdout, end="")
    proc.check_returncode()
    records = re.findall(r"'WallHeat244\.(\w+)' depends on axioms: \[([^\]]+)\]",
                         proc.stdout)
    records += [(x, "") for x in re.findall(
        r"'WallHeat244\.(\w+)' does not depend on any axioms", proc.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert sorted(n for n, _ in records) == sorted(names) and len(names) == 24
    assert all(not used or set(used.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, used in records)
    print("Lean 4.32", len(records), "finite statements verified")


TOL = 3e-10
RNG = np.random.default_rng(24419)


def close(x, y):
    assert np.allclose(x, y, rtol=TOL, atol=TOL), np.max(np.abs(x-y))


def normalize(x, axis=None):
    return x/x.sum(axis=axis, keepdims=True)


def marginal(p, *coords):
    assert len(set(coords)) == len(coords)
    out = p.sum(axis=tuple(i for i in range(p.ndim) if i not in coords))
    return np.transpose(out, np.argsort(np.argsort(coords)))


def profile_entropy(w, h):
    # Rows of h need not have conditional mean one.
    mean = h @ w
    return (h*np.log(h)) @ w - mean*np.log(mean)


def q8_check():
    # Q8 is a subgroup of SU(2). Vertices 0 and 2 of a square are pinned.
    # The other two can be changed independently. Two open paths have fixed
    # external completions and the perimeter has its own plaquette factor.
    eye = np.eye(4, dtype=np.int64)
    q = np.vstack((eye, -eye))
    mul = np.empty((8, 8), dtype=np.int64)
    for i, a in enumerate(q):
        for j, b in enumerate(q):
            v = np.r_[a[0]*b[0]-a[1:]@b[1:],
                      a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]
            mul[i, j] = np.flatnonzero(np.all(q == v, axis=1)).item()
    inv = (mul == 0).argmax(1)
    real = q[:, 0]
    a, b, c, d = np.indices((8,)*4)
    u, v = mul[a, b], mul[c, d]
    idx = a*8+c
    assert len(np.unique(idx*64+8*u+v)) == 8**4
    for g, h in product(range(8), repeat=2):
        assert np.array_equal(mul[mul[a, inv[g]], mul[g, b]], u)
        assert np.array_equal(mul[mul[c, inv[h]], mul[h, d]], v)
    laws = []
    for z in range(8):
        weight = 2**(3 + real[mul[u, v]] + real[mul[inv[z], u]] + real[mul[z, v]])
        # Exact integer check of Haar forest and gauge-fixed entropy.
        counts = weight.sum(axis=(1, 3))
        assert np.all(counts == counts[0, 0])
        assert np.array_equal(weight, weight[0, :, 0, :][u, v])
        laws.append(normalize(weight))
    prior = normalize(np.arange(1., 9.))
    pz = np.asarray(laws)
    p = np.tensordot(prior, pz, axes=1)
    d_full = (pz*np.log(pz/p)).sum(axis=(1, 2, 3, 4))
    compact = pz[:, 0, :, 0, :]*64
    close(d_full, (compact*np.log(compact/(p[0, :, 0, :]*64))).sum(axis=(1, 2)))
    cap = (compact*np.log(compact*64)).sum(axis=(1, 2)).max()
    assert prior@np.exp(d_full-cap) <= 1+TOL

    def outputs(mu, channel):
        t = mu
        for _ in range(mu.ndim):
            t = np.tensordot(t, channel, axes=([0], [0]))
        return t

    for base in (2, 3, 5, 9):
        transition = normalize(base**(1+q@q.T), 1)
        tr = np.sum(outputs(p, transition**2)/outputs(p, transition))
        single = Fraction(8*(base**4+6*base**2+1), (base**2+6*base+1)**2)
        assert tr+TOL >= float(single**2) > 1
        close(np.sum(transition**2), float(single))
        # WHH3 on a compressed Haar forest, with a noncommuting projector.
        t = np.kron(transition, transition)
        dmat = t.T@t
        close(np.trace(dmat), float(single**2))
        w = RNG.normal(size=64)
        w -= w.mean()
        w /= np.linalg.norm(w)
        r = np.ones((64, 64))/64+np.outer(w, w)
        assert np.linalg.norm(r@dmat-dmat@r) > 1e-7
        for s in (.03, .4, 2., 8.):
            heat = r+math.exp(-s)*(np.eye(64)-r)
            assert np.trace(dmat@heat)+TOL >= math.exp(-s)*float(single**2)
    print("WHH2–3/6–9", 8**4, "Q8 configurations,", 8**2,
          "gauge pairs, 4 trace compressions, 16 heat floors")


def sphere():
    n = 180
    theta = np.arange(1, n+1)*math.pi/(n+1)
    z, w = np.cos(theta), 2*np.sin(theta)**2/(n+1)
    last_c = last_ratio = 0.
    for s in np.arange(1, 201)*.5:
        r = np.exp(s*(z-1))
        prob = normalize(w*r)
        cap = s*(prob@(z-1))-np.log(w@r)
        close(cap, prob@np.log(prob/w))
        ratio = (w@r**2)/(w@r)**2
        assert last_c < cap <= -np.log(w@r) and 1 < ratio > last_ratio
        last_c, last_ratio = cap, ratio
    count = 0
    for k in (1, 2, 3):
        v = (4*k)*(8*k)*(32*k)
        for h in range(1, 4*k):
            # Along each time line keep one root in each pinned row.
            parent = {t: t-1 for t in range(4*k) if t not in (0, h)}
            for t in parent:
                a = t
                while a in parent:
                    a = parent[a]
                assert a in (0, h)
            p = 2*(8*k)*(32*k)
            assert len(parent)*(8*k)*(32*k) == v-p
            assert 3*v-2*p-(v-p)+3*v-(v-1) == 4*v-p+1
            count += 1
    print("WHH7–9", count, "forest counts, 200 S3 quadrature checks")


def posterior_loss(joint, h, d):
    # joint[i, u] couples the current wall with a conditioning variable.
    w = joint.sum(axis=0)
    m = (h@joint)/w
    post = d-profile_entropy(w, m)
    # Recompute the conditional entropy with its own random normalization.
    direct = (((h*np.log(h))@joint) - w*m*np.log(m)).sum(axis=1)
    close(post, direct)
    return post, m


def entropy_table(p, paired):
    n = p.ndim-1
    mu = [marginal(p, i) for i in range(n+1)]
    g = {i: marginal(p, 0, i)/np.outer(mu[0], mu[i]) for i in range(1, n+1)}
    d = {i: profile_entropy(mu[i], g[i]) for i in range(1, n+1)}
    assert np.min(d[n]) > 1e-12
    # Finite lists test the recurrence algebra only. Scale A to this tiny table.
    a = np.min(d[n])/3.
    for b in (-.1, .1, .4, 1.):
        high = (mu[n]*g[n]*(np.log(g[n]) > b)).sum(axis=1)
        if b > 0:
            assert np.min(d[n]-b*high) >= -1/math.e
    w = mu[1]
    q = w*g[1]
    cap = np.max((q*np.log(q*len(w))).sum(axis=1))
    assert mu[0]@np.exp(d[1]-cap) <= 1+TOL
    b = cap+math.log(2)
    keep = d[1] <= b
    assert mu[0][keep].sum() >= .5-TOL
    # Pay at most once for the starting cap. The bound below also tests
    # profiles with a smaller input range than the full finite density list.
    start = min(b, d[1].max()+1e-8)
    budget = np.full(n+1, np.inf)
    budget[1] = start
    product_bound, nonlinear_sum = start, 0.
    bridges = colors = 0
    for i in range(1, n):
        noisy = np.exp(RNG.normal(size=(8, len(mu[i]))))
        trial = np.vstack((g[i], noisy/(noisy@mu[i])[:, None]))
        ds = profile_entropy(mu[i], trial)
        active = (ds >= a-TOL) & (ds <= budget[i]+TOL)
        assert np.all(active[:len(keep)][keep])
        for j in range(i+1, n+1):
            exact, predicted = posterior_loss(marginal(p, i, j), trial, ds)
            close(predicted[:len(keep)], g[j])
            close(exact[:len(keep)], d[i]-d[j])
            assert np.min(exact) >= -TOL
            for left in range(i):
                tri = marginal(p, i, left, j)
                bath, _ = posterior_loss(tri.reshape(len(mu[i]), -1), trial, ds)
                assert np.min(bath) >= -TOL and np.max(bath-exact) <= TOL
                bridges += 1
            # Now left=i-1. This is the nearest left boundary.
            if paired and j == i+1:
                positions = np.arange(len(mu[i]))
                for other in (positions//2, positions % 2):
                    color = np.eye(other.max()+1)[other]
                    t = (tri[..., None]*color[:, None, None, :]).reshape(len(mu[i]), -1)
                    cost, _ = posterior_loss(t, trial, ds)
                    assert np.min(cost) >= -TOL and np.max(cost-bath) <= TOL
                    colors += 1
            update = max(a, np.max((ds-bath)[active]))
            budget[j] = min(budget[j], update)
            assert d[j][keep].max() <= budget[j]+TOL
            if j == i+1:
                valid = (ds >= a) & (ds <= start+TOL)
                alpha = np.min(bath[valid]/ds[valid])
                product_bound *= (1-alpha)
                assert d[j][keep].max() <= product_bound+TOL
                psi = ds[active]*(1+np.log(ds[active]/a))
                rate = np.min(bath[active]/psi)
                nonlinear_sum += rate
                assert np.min(bath[active]-np.minimum(ds[active]-a, rate*psi)) >= -TOL
                right = math.log1p(math.log(start/a))-nonlinear_sum
                assert math.log1p(math.log(d[j][keep].max()/a)) <= right+TOL
    assert budget[n] <= product_bound+TOL
    return bridges, colors, budget[n]


def arc(sizes):
    factors = []
    for a, b in zip(sizes[:-1], sizes[1:]):
        weight = RNG.integers(2, 10, size=(a, b)).astype(float)
        weight += RNG.integers(12, 23)*np.eye(a, b)
        factors.append(weight)
    v = factors[0]
    for t in factors[1:]:
        v = v[..., None]*t
    return v


def mi_score(p):
    return np.log(p/np.outer(p.sum(1), p.sum(0)))


def marked_tables():
    # F chooses forward factors, return stays fixed. J retains rows 0 and 2.
    branches = np.array([.4, .6])
    count = singles = bridges = colors = choices = 0
    for _ in range(20):
        ret = arc((3, 2, 2, 2, 3))
        probs, moments = [], []
        # On the projection (F,X,Y,U) take a uniform comparison product.
        # U contains the whole three-step sequence of interior return walls.
        comparison = 1.
        for pf in branches:
            outward = arc((3, 3, 3, 3, 3))
            joint = (outward[:, :, None, :, None, :, None, :]
                     * ret[:, None, :, None, :, None, :, :])
            p = normalize(joint[[0, 2]])
            b, c, _ = entropy_table(p.reshape(2, 6, 6, 6, 3), True)
            bridges += b
            colors += c
            count += 1
            entire = marginal(p, 0, 2, 4, 6).reshape(2, -1)
            proj = pf*marginal(p, 0, 7, 2, 4, 6)
            comparison = max(comparison, 2*proj.size*proj.max())
            info = np.sum(entire*mi_score(entire))
            base = marginal(p, 0, 7)
            score = mi_score(base)
            tails, roots = [], []
            for pos in (2, 4, 6):
                q = marginal(p, 0, 1, 3, 5, 7, pos)
                wall = marginal(q, 5)
                z_l = marginal(q, 0, 5)
                i0 = mi_score(z_l)
                assert np.sum(z_l*i0) <= info+TOL
                z_t_l = marginal(q, 0, 4, 5)
                expected_log = np.zeros_like(base)
                event = 0.
                u1 = .25/(pf*z_l.sum(1))
                u2_sum = root_sum = 0.
                for r in range(2):
                    conditional = q[..., r]/wall[r]
                    # Given one return wall, the forward arm is Markov.
                    b, c, endpoint = entropy_table(conditional, False)
                    bridges += b
                    colors += c
                    singles += 1
                    end = z_t_l[:, :, r]/wall[r]
                    i1 = np.log(z_t_l[:, :, r]/base) - np.log(
                        z_t_l[:, :, r].sum(0)/base.sum(0))
                    close(mi_score(end), score+i1-i0[:, r, None])
                    expected_log += z_t_l[:, :, r]*np.exp(-i1)
                    # WHH25–26, with q(X,F)=1/4 and q_f(L)=1/2.
                    u2 = .5*np.exp(-i1)/wall[r]
                    ratio = np.exp(score-mi_score(end))
                    assert np.max(ratio-comparison*u1[:, None]*u2) <= TOL
                    u2_sum += np.sum(z_t_l[:, :, r]*u2)
                    root_sum += np.sum(z_t_l[:, :, r]*np.sqrt(ratio))
                    event += wall[r]*(endpoint <= .04)
                close(expected_log.sum(), 1.)
                close(u2_sum, 1.)
                close(pf*(z_l.sum(1)@u1), .5)
                roots.append(root_sum)
                tails.append(event)
            probs.append(tails)
            moments.append(roots)
        vals = np.asarray(probs)
        selected = np.argmax(vals, 1)
        adaptive = branches@vals[np.arange(2), selected]
        candidates = [branches@vals[np.arange(2), rule]
                      for rule in product(range(3), repeat=2)]
        close(adaptive, max(candidates))
        for rule in product(range(3), repeat=2):
            exponential = branches@np.asarray(moments)[np.arange(2), rule]
            assert exponential**2 <= comparison+TOL
        choices += len(candidates)
    print("WHH4–5/10–26", count, "marked arc pairs,", singles,
          "conditional single arms,", bridges, "bridge losses,", colors,
          "color losses,", choices, "position rules")


def rational():
    # Exact induction checks for clipped losses, including the floor case.
    checked = paths = 0
    for d in range(2, 55):
        for e in range(1, d+1):
            for ell in {0, (d-e)//2, d-e}:
                a = Fraction(ell, d)
                assert e <= d*(1-a)
                for rate in (Fraction(ell, d*d), Fraction(d-1, d*d), Fraction(1)):
                    if min(d-1, rate*d*d) <= ell:
                        assert e <= 1 or e <= d-rate*d*d
                        checked += 1
    for coeff in product(range(5), repeat=5):
        b, actual = Fraction(7), Fraction(7)
        for n in coeff:
            rate = Fraction(n, 4)
            actual *= (1-rate)*Fraction(2, 3)
            b *= 1-rate
            assert 0 <= actual <= b
        paths += 1
    print("WHH13/18–19", checked, "exact clipped cases,", paths, "exact paths")


if __name__ == "__main__":
    q8_check()
    sphere()
    marked_tables()
    rational()
    if "--lean" in sys.argv:
        lean()
