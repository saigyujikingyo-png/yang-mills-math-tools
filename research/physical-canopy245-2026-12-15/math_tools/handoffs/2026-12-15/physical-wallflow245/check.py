"""WFL finite checks, no field samples or writes. Optional local Lean pass."""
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
    core = Path(os.environ["VERIFIED_CORE"]) if "VERIFIED_CORE" in os.environ else here.parents[3] / "VerifiedCore"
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
    records = re.findall(r"'WallFlow245\.(\w+)' depends on axioms: \[([^\]]+)\]",
                         proc.stdout)
    records += [(x, "") for x in re.findall(
        r"'WallFlow245\.(\w+)' does not depend on any axioms", proc.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert sorted(n for n, _ in records) == sorted(names) and len(names) == 25
    assert all(not used or set(used.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, used in records)
    print("Lean 4.32", len(records), "finite statements verified")

EPS = 3e-10
RNG = np.random.default_rng(245031)


def close(x, y):
    assert np.allclose(x, y, atol=EPS, rtol=EPS), np.max(np.abs(x-y))


def norm(x, axis=None):
    return x / np.sum(x, axis=axis, keepdims=True)


def marginal(p, cols):
    removed = tuple(i for i in range(p.ndim) if i not in cols)
    return np.transpose(p.sum(axis=removed), np.argsort(np.argsort(cols)))


def gauge():
    # Two x paths of length two with one transverse edge between inner sites.
    basis = np.vstack((np.eye(4, dtype=int), -np.eye(4, dtype=int)))
    m = np.empty((8, 8), dtype=int)
    for i, a in enumerate(basis):
        for j, b in enumerate(basis):
            q = np.r_[a[0]*b[0]-a[1:]@b[1:],
                      a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])]
            m[i, j] = np.flatnonzero((basis == q).all(1)).item()
    iv = (m == 0).argmax(1)
    u, v, a, b, h = np.indices((8,)*5)
    e, f, z = m[u, v], m[a, b], m[m[u, h], iv[a]]
    assert len(np.unique(np.ravel_multi_index((u, a, e, f, z), (8,)*5))) == 8**5
    # Two plaquettes and external completions. Pin only the outer vertices.
    real = basis[:, 0]
    score = 4 + real[m[z, 1]] + real[m[m[iv[v], h], m[b, 2]]] + real[e] + real[f]
    law = 2**score
    compact = law[0, :, 0, :, :]
    assert np.array_equal(law, compact[e, f, z])
    assert np.all(law.sum((1, 3, 4)) == compact.sum())
    p, r = norm(law), norm(compact)
    close((p*np.log(p*p.size)).sum(), (r*np.log(r*r.size)).sum())
    for g, N in product(range(1, 51), (8, 64, 256)):
        assert 2*N*(g+2*(g-1)-(g-1)) == N*(4*g-2)
    print("WFL1–4", 8**5, "Q8 configurations, 150 forest counts")


def wall_choice():
    # X, G, E_left, E_right, Z, Y, U_0, U_1. Compare to three product
    # probabilities, defined before revealing the chosen return wall.
    def reduce(p, keep):
        return p.sum(axis=tuple(i for i in range(p.ndim) if i not in keep),
                     keepdims=True)

    def score(p, a, b, fixed):
        return np.log(reduce(p, (a, b, *fixed))*reduce(p, fixed) /
                      (reduce(p, (a, *fixed))*reduce(p, (b, *fixed))))

    def coeff(p, keep, first, other):
        return np.max(reduce(p, keep)/(reduce(p, first)*reduce(p, other)))

    count = 0
    e, f = (2, 3), (1, 2, 3)
    for _ in range(16):
        p = norm(RNG.integers(1, 30, (2,)*8))
        c0 = coeff(p, range(8), range(6), (6, 7))
        cg = coeff(p, (0, 2, 3, 4), (0, 2), (3, 4))
        cG = coeff(p, (0, 2, 3, 5, 6, 7), (0, 2, 6, 7), (3, 5))
        cost = np.sum(p*np.log(2*reduce(p, (0, *f, 4))/reduce(p, (0, *e, 4))))
        initial = np.sum(p*score(p, 0, 4, f))
        assert initial <= math.log(cg)+cost+EPS
        for choices in product(range(2), repeat=4):
            pick = np.array(choices).reshape((1, 1, 2, 2, 1, 1, 1))
            q = np.where(pick == 0, p.sum(7), p.sum(6))
            close(q.sum(), 1)
            assert np.sum(q*score(q, 0, 4, (*f, 6))) <= initial+math.log(c0)+EPS
            i, j = score(q, 0, 5, f), score(q, 0, 5, (*f, 6))
            gap = score(q, 0, 5, (*e, 6))
            close(score(q, 1, 5, (0, *e, 6)), j-gap+score(q, 1, 5, (*e, 6)))
            assert np.sum(q*np.exp((i-j)/2))**2 <= c0+EPS
            assert np.sum(q*np.exp(gap/2))**2 <= cG+EPS
            count += 1
    print("WFL1–8", count, "return-wall choices on 16 positive joint tables")


def redraw(cells, pi, mask):
    keep = [i for i in range(cells.shape[1]) if i not in mask]
    coords = cells[:, keep]
    same = (coords[:, None] == coords).all(-1)
    t = norm(same * pi, 1)
    close(pi@t, pi)
    close(t@t, t)
    close(pi[:, None]*t, t.T*pi)
    return t


def projections():
    # Coordinates of S are X and two intervals. The joint prior need not factor.
    cells = np.indices((4, 4, 4)).reshape(3, -1).T
    n = len(cells)
    count = words = 0
    for turn in range(12):
        pi = norm(RNG.integers(1, 10, n).astype(float))
        law = norm(RNG.integers(1, 18, (n, 4)).astype(float), 1)
        if turn == 0:
            pi = np.ones(n)/n
            law = .9999*np.eye(4)[cells.sum(1) % 4]+.0001/4
        phi = np.sqrt(law)
        rx, ra, rb, rab, rxa = [redraw(cells, pi, mask)
                                for mask in [(0,), (1,), (2,), (1, 2), (0, 1)]]
        close(ra@rab, rab)
        close(rab@ra, rab)
        # Pointwise chain with G=first interval, E=second interval.
        i = np.log(law/(rx@law))
        i0 = np.log((ra@law)/(rxa@law))
        j = np.log((rx@law)/(rxa@law))
        close(np.log(law/(ra@law)), i-i0+j)
        for kernel in (rx, ra, rb, rab):
            score = np.log(law/(kernel@law))
            val = pi@((kernel@phi)**2).sum(1)
            for t in (0., .5, 1., 2., 7.):
                bad = pi@(law*(score <= t)).sum(1)
                assert val <= 2*(bad+math.exp(-t))+EPS
                count += 1
        # The two varying weights see X only, outside either refreshed slot.
        w = .1+.2*cells[:, 0:1]
        t = .2*rx + w*ra + (.8-w)*rab
        close(t.sum(1), np.ones(n))
        close(pi@t, pi)
        close(pi[:, None]*t, t.T*pi)
        delta = sum(pi@((r@phi)**2).sum(1) for r in (rx, ra))
        if turn == 0:
            assert delta < .52
        for h in (rx, ra, rab, t):
            adj = pi@(phi*(h@phi)).sum(1)
            assert pi@((h@phi)**2).sum(1) <= adj+EPS <= delta+2*EPS
            for k in (rx, ra, rab, t):
                # A nonreversible middle and a long word.
                for middle in (rb, rb@ra, np.linalg.matrix_power(t@rb, 273)):
                    word = h@middle@k
                    avg = pi@(phi*(word@phi)).sum(1)
                    direct = ((pi[:, None]*word)*(phi@phi.T)).sum()
                    close(avg, direct)
                    assert avg <= delta+EPS
                    words += 1
    # Peeking at the discarded value does not preserve a uniform prior.
    u = np.indices((2, 2)).reshape(2, -1).T
    pr = np.ones(4)/4
    wrong = np.where(u[:, 0:1] == 0, redraw(u, pr, (0,)), redraw(u, pr, (1,)))
    close((pr@wrong)@u[:, 0], .75)
    print("WFL5–12", count, "projection tails,", words, "resampling words")


def triangle(g):
    return (g-1)**2/(2*(1+g))


def js(g):
    return (g*np.log(g)-(g+1)*np.log((g+1)/2))/2


def raw_bath(joint, g, h):
    # The joint is the reference one. h is the mean on a bath fibre.
    a = g[:, None]
    b = h[None, :]
    r = (a-1)/(a+1)-(b-1)/(b+1)
    gap = 2*(a-b)**2/((1+a)*(1+b)**2)
    close(gap, (1+a)*r**2/2)
    close(2/(1+a)-2/(1+b)+2*(a-b)/(1+b)**2, gap)
    res = np.array([(joint*(fn(a)-fn(b))).sum() for fn in (triangle, js)])
    close(res[0], (joint*gap).sum())
    return res


def chain_test():
    shots = bridges = 0
    for _ in range(16):
        p0 = norm(RNG.integers(1, 9, (4, 3)).astype(float), 1)
        k = [norm(RNG.integers(1, 8, (3, 3))+15*np.eye(3), 1) for _ in range(4)]
        p = p0
        for w in k:
            p = p[..., None]*w
        for first, second in ((0, 1), (2, 3), (1, None)):
            a = p[first]
            b = p[second] if second is not None else p.mean(0)
            n = b.ndim-1
            mu = [marginal(b, (i,)) for i in range(n+1)]
            g = [marginal(a, (i,))/mu[i] for i in range(n+1)]
            d = np.array([[mu[i]@fn(g[i]) for fn in (triangle, js)] for i in range(n+1)])
            affinity = mu[-1]@np.sqrt(g[-1])
            assert max(np.array([1., math.log(2)])-d[-1]) <= affinity+EPS
            close(1-d[-1, 0], mu[-1]@(2*g[-1]/(1+g[-1])))
            for t in (0., .4, 1.5):
                bad = (mu[-1]*g[-1]*(np.log(g[-1]) <= t)).sum()
                assert 1-d[-1, 0] <= 2*(bad+math.exp(-t))+EPS
            total = np.zeros(2)
            for i in range(n):
                for j in range(i+1, n+1):
                    q = marginal(b, (i, j))
                    h = g[i]@q/q.sum(0)
                    close(h, g[j])
                    loss = raw_bath(q, g[i], h)
                    close(loss, d[i]-d[j])
                    assert np.min(loss) >= -EPS
                    if j == i+1:
                        total += loss
                    for left in range(i):
                        joint = marginal(b, (i, left, j)).reshape(3, -1)
                        h = (g[i]@joint)/joint.sum(0)
                        local = raw_bath(joint, g[i], h)
                        assert np.min(local) >= -EPS and np.max(local-loss) <= EPS
                        bridges += 1
            close(total, d[0]-d[-1])
            assert total.max() <= affinity+EPS
            shots += 1
    print("WFL13–19", shots, "reachable posterior chains,", bridges, "bridge losses")


def crossing_test():
    # Paths of two 3-state chains, each edge has an independent hidden bit
    # conditional on its endpoints. Both distinguishable orders are retained.
    u, v = np.indices((3,)*8).reshape(2, 4, -1)
    cols = np.arange(u.shape[-1])
    name = 3*np.minimum(u, v)+np.maximum(u, v)
    strict = rules = 0
    for _ in range(10):
        raw = RNG.integers(1, 13, (3, 3, 3, 2)).astype(float)
        raw += 15*np.eye(3)[None, :, :, None]
        raw /= raw.sum((2, 3), keepdims=True)
        k = raw.sum(3)
        p, q = norm(RNG.integers(1, 12, (2, 3)).astype(float), 1)
        init = p[u[0]]*q[v[0]]
        other = q[u[0]]*p[v[0]]
        prefix = np.abs(init-other)/(init+other)
        plus, minus = init.copy(), other.copy()
        raw_move, weighted_move, summed_move = [], [], []
        for i, edge in enumerate(k):
            x, y, a, b = u[i], v[i], u[i+1], v[i+1]
            prob = edge[x, a]*edge[y, b]
            plus *= prob
            minus *= prob
            # Swap only the final wall, leaving raw hidden bits in place.
            direct = raw[i, x, a, :, None]*raw[i, y, b, None, :]
            cross = raw[i, x, b, :, None]*raw[i, y, a, None, :]
            close(direct.sum((1, 2)), prob)
            raw_move.append(np.minimum(direct, cross).sum((1, 2))/prob)
            # Orbit of simultaneous hidden-bit flips, with proposals depending
            # on the current raw values. Compare to first summing out both bits.
            def flip(z):
                return z[:, ::-1, ::-1]

            direct_sum = direct+flip(direct)
            cross_sum = cross+flip(cross)
            forward, backward = cross/cross_sum, direct/direct_sum
            stay = np.minimum(forward*direct, backward*cross)
            turn = np.minimum((1-forward)*direct, flip((1-backward)*cross))
            close(stay+turn, direct*np.minimum(1., cross_sum/direct_sum))
            weighted_move.append((stay+turn).sum((1, 2))/prob)
            summed_move.append(np.minimum(1., cross.sum((1, 2))/prob))
            assert (raw_move[-1] <= weighted_move[-1]+EPS).all()
            assert (weighted_move[-1] <= summed_move[-1]+EPS).all()
        avg = (plus+minus)/2
        close(avg.sum(), 1)
        endpoint = np.linalg.multi_dot([p, *k])
        alt = np.linalg.multi_dot([q, *k])
        aff2 = np.sqrt(endpoint*alt).sum()**2
        final = np.outer(endpoint, alt)
        budget = np.minimum(final, final.T).sum()
        assert budget <= aff2+EPS
        paths = [(0, 3), (0, 1, 3), (0, 2, 3), (0, 1, 2, 3)]
        gamma, moves, extra, summed, keys = [], [], [], [], []
        for path in paths:
            score = accept = accept2 = accept3 = np.ones(len(cols))
            code = name[0]*9+3*u[3]+v[3]
            for a, b in zip(path, path[1:]):
                block = np.eye(3)
                for l in range(a, b):
                    block = block@k[l]
                d = block[u[a], u[b]]*block[v[a], v[b]]
                c = block[u[a], v[b]]*block[v[a], u[b]]
                score = score * (np.abs(d-c)/(d+c))
                accept = accept * (1-raw_move[b-1])
                accept2 = accept2 * (1-weighted_move[b-1])
                accept3 = accept3 * (1-summed_move[b-1])
                if b != 3:
                    code = code*9+name[b]
            gamma.append(score)
            moves.append(accept)
            extra.append(accept2)
            summed.append(accept3)
            keys.append(code)
        for r in range(9):
            # First inspect only the endpoint multisets, then inspect one
            # internal multiset. No discarded wall is used in the branch.
            first = 1+(name[0]+name[3]+r) % 2
            second = (name[first, cols]+r) % 3 == 0
            use = np.where(second, 3, first)
            if r < 4:
                use = np.full(len(cols), r)
            prod = np.array(gamma)[use, cols]
            reject = np.array(moves)[use, cols]
            reject2 = np.array(extra)[use, cols]
            reject3 = np.array(summed)[use, cols]
            transcript = np.array(keys)[use, cols]+10000*use
            gp = np.bincount(transcript, plus)
            gm = np.bincount(transcript, minus)
            abs_sign = np.abs(gp[transcript]-gm[transcript])/(gp[transcript]+gm[transcript])
            close(abs_sign, prefix*prod)
            # Average over the actual hidden bits and all forgotten pairings.
            raw_cost, open_cost = avg@(1-reject), avg@(1-prod)
            assert raw_cost <= open_cost+EPS <= budget+2*EPS
            c2, c3 = avg@(1-reject2), avg@(1-reject3)
            assert raw_cost <= c2+EPS <= c3+2*EPS <= open_cost+3*EPS
            close(plus@(1-reject), raw_cost)
            assert avg@(1-abs_sign) <= budget+EPS
            strict += raw_cost < open_cost-1e-6
            rules += 1
    assert strict == rules
    print("WFL20–25", len(cols), "ordered path pairs per table,", rules,
          "fixed/adaptive cut rules,", strict, "strict raw bounds")


def reverse_tests():
    exact = 0
    for a, b, c, d in product(range(1, 8), repeat=4):
        x, y = Fraction(a, a+b), Fraction(c, c+d)
        parity = x*y+(1-x)*(1-y)
        assert 2*parity-1 == (2*x-1)*(2*y-1)
        m = [min(x, 1-x)*2, min(y, 1-y)*2]
        assert 1-math.prod(1-z for z in m) >= sum(m)/(1+sum(m))
        exact += 1
    # Rare public branch: every transition is uniform, hence all gamma=0.
    for l in (4, 8, 16, 32):
        n = l*l
        bad = Fraction(1, l)
        reset = Fraction(1, n**3)
        retain = (1-reset)**n
        assert retain >= 1-n*reset
        assert n*bad == l and 1-bad <= 1
        assert n*(retain+(1-retain)/n) >= n-1
    print("WFL20–26", exact, "exact rational cases, 4 rare branches")


def one_link():
    # Two independent evaluations of the Haar integral on S^3, one from
    # radial quadrature, the other from the even moments of one coordinate.
    theta = np.arange(1, 151)*math.pi/151
    z, w = np.cos(theta), 2*np.sin(theta)**2/151
    for _ in range(100):
        staples = RNG.normal(size=(6, 4))
        staples /= np.linalg.norm(staples, axis=1, keepdims=True)
        beta = RNG.uniform(0., 7.)
        s = beta*np.linalg.norm(staples.sum(0))
        assert s <= 6*beta+EPS
        series = term = 1.
        for l in range(1, 100):
            term *= (s/2)**2/(l*(l+1))
            series += term
        close(w@np.exp(s*z), series)
    print("WFL24b 100 single-link S3 quadratures and moment series")


if __name__ == "__main__":
    gauge()
    wall_choice()
    projections()
    chain_test()
    crossing_test()
    one_link()
    reverse_tests()
    if "--lean" in sys.argv:
        lean()
