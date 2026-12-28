"""Finite checks of MAT. No field samples, external data or writes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import os
import re
import subprocess
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np


def audit():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Mathlib cache required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)], text=True, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Matrix246\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Matrix246\.(\w+)' does not depend on any axioms", proc.stdout))
    names = re.findall(r"^theorem (\w+)", path.read_text(), re.MULTILINE)
    assert len(names) == len(set(names)) == 46
    assert sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, ax in results)
    print("Lean declarations", len(names))


def rectangles():
    """Exact block averages on the uniform product, normalized after summing."""
    rng = np.random.default_rng(24601)
    tests = 0
    for l, r in product(range(1, 5), repeat=2):
        rows, cols = 2**l, 2**r

        def sums(v, i, j):
            a, b = 2**i, 2**j
            t = v.reshape(a, rows // a, b, cols // b).sum(axis=(1, 3))
            return t.repeat(rows // a, 0).repeat(cols // b, 1)

        for _ in range(8):
            v = rng.integers(1, 33, (rows, cols))**4
            v *= rng.integers(0, 2, (rows, cols))
            v[0, 0] += 1
            total = int(v.sum())
            cells = [[sums(v, i, j) * 2**(i+j) for j in range(r+1)]
                     for i in range(l+1)]
            terminal = cells[-1][-1]
            zmin = np.min(cells, axis=(0, 1))
            for b in (2, 4, 8):
                # delta=1/b^2, tau=1/b and E, G as in MAT5.
                e = np.min(cells[-1], axis=0)*b <= total
                g = np.any([sums(e, i, r)*b >= (b-1)*(rows >> i)
                            for i in range(l+1)], axis=0)
                bad = zmin*b*b <= total
                assert np.all(g[e]) and np.all(g[bad])
                assert int(v[e].sum())*b <= total
                assert int((g & ~e).sum())*b <= g.size
                assert int(v[bad].sum())*b*b <= min(l+1, r+1)*total
                for k in (1, 2, 4, 8):
                    loss = int(v[bad & (terminal <= k*total)].sum())
                    assert (loss*b)**2 <= 4*k*total**2
                    tests += 1
    print("MAT3-7 integer rectangle and clipping tests", tests)


def projected_tables():
    """Laws of all hidden paths, coupled edge reports and their true marginals."""
    rng = np.random.default_rng(24602)
    n, a, b = 5, 2, 3
    shape = (2,) * (2*n+1)
    xyz = np.indices(shape)
    xs, ys = list(range(n+1)), list(range(n+1, 2*n+1))
    tested = 0
    max_residual = 0.
    for _ in range(12):
        p = rng.integers(1, 9, 2)[xyz[0]]
        for t in range(1, n+1):
            row = rng.integers(1, 20, (2, 2, 2))
            p = p*row[xyz[t-1], xyz[t], xyz[ys[t-1]]]
        p = p/p.sum()
        marg = {}

        def lp(indices):
            key = frozenset(indices)
            if key not in marg:
                removed = tuple(s for s in xs+ys if s not in key)
                marg[key] = np.log(p.sum(axis=removed, keepdims=True))
            return marg[key]

        def info(l, r, c):
            return lp(l+r+c)+lp(c)-lp(l+c)-lp(r+c)

        def close(l, r):
            nonlocal max_residual
            error = np.max(np.abs(l-r))
            max_residual = max(max_residual, float(error))
            assert error < 5.e-13

        c = ys[a:b]
        h, d, u, v, w, shared = [{} for _ in range(6)]
        menu = list(product(range(a+1), range(b, n+1)))
        for i, j in menu:
            left, right = xs[:i+1]+ys[:a], xs[j:]+ys[b:]
            lonly, ronly = ys[i:a], ys[b:j]
            h[i, j], d[i, j] = info(left, right, c), info(lonly, ronly, c)
            u[i, j], v[i, j] = info(left, ronly, c), info(lonly, right, c)
            w[i, j] = info([i], [j], ys[i:j])
            shared[i, j] = info([i], [j], ys)
        for key in menu:
            close(w[key], h[key]+d[key]-u[key]-v[key])
            i, j = key
            close(shared[key], h[key]+d[0, n]-u[i, n]-v[0, j])
            tested += p.size
        loss = np.sum(p*(w[a, b]-w[0, n]))
        for z in (h[a, b]-h[0, n], d[0, n], u[a, n], v[0, b]):
            assert -1.e-12 <= np.sum(p*z) <= loss+1.e-12
            close(np.sum(p*np.exp(-z)), 1)
        all_min = np.minimum.reduce([np.broadcast_to(shared[key], shape) for key in menu])
        z = shared[a, b] - shared[0, n]
        for u0 in (1.5, 3., 5., 8.):
            for v0 in (-.5, .2, .6, 1.):
                bad = (shared[0, n]-all_min >= u0) & (z <= v0)
                assert p[bad].sum() <= 2*np.exp((v0-u0)/2)+1.e-12
    print("MAT2,35,36 true path atoms x intervals", tested,
          "max log residual %.2g" % max_residual)


def marker_atoms(n):
    for s in range(1, n):
        for l, r in product(range(2**(s-1)), range(2**(n-s-1))):
            yield s, (2*l+1) << (n-s), (2*r+1) << s


def reverse_word(v, n):
    return int(format(v, "0%db" % n)[::-1], 2)


def markers():
    atoms, queries = 0, 0
    for n in range(2, 11):
        words = list(marker_atoms(n))
        total = len(words)
        assert total == (n-1)*2**(n-2)
        atoms += total
        for s in range(1, n):
            both = Counter((u >> (n-s), v >> s) for _, u, v in words)
            left = Counter(u >> (n-s) for _, u, _ in words)
            right = Counter(v >> s for _, _, v in words)
            for k, u, v in words:
                if k != s:
                    continue
                x, y = u >> (n-s), v >> s
                assert x % 2 == y % 2 == 1
                assert both[x, y] == 1
                assert left[x]*2**s == (n+1-s)*2**(n-2)
                assert right[y]*2**(n-s) == (s+1)*2**(n-2)
                assert F(total, left[x]*right[y]) == F(4*(n-1), (s+1)*(n+1-s))
                # On the cyclic payload, exactly the discarded tails are uniform.
                mask = ((1 << (n-s))-1) | (((1 << s)-1) << (2*n-s))
                payload = u | (reverse_word(v, n) << n)
                residual = payload & ~mask
                assert residual == (x << (n-s)) | (reverse_word(y, n-s) << n)
                assert F(2**(2*n), 2**n*total) == F(4, n-1)
                queries += 1
    print("MAT9-12,28 all marker atoms", atoms, "selected prefix ratios", queries)


def drift():
    cases, steps = 0, 0
    min_eig = 1.
    for n in range(3, 7):
        paths = []
        for s, u, v in marker_atoms(n):
            for g in range(2):
                path = [(g, u >> (n-i)) for i in range(n+1)]
                path += [(g, v >> i) for i in range(n+1)]
                paths.append(path + [(-1, -1)])
        counts = [Counter(col) for col in zip(*paths)]
        sizes = [len(c) for c in counts]
        h = sum(sizes)
        offsets = np.cumsum([0]+sizes)
        idx = [{x: int(offsets[l]+i) for i, x in enumerate(c)}
               for l, c in enumerate(counts)]
        for k in (11, h*(2*n+1)**6):
            p, z, r = (F(a, (k+1)**2) for a in (k*k, 1, 2*k))
            assert p+z+r == 1 and p == z*k*k and r*r == 4*p*z
            trace = r*h+z*sizes[0]+p
            assert 1 <= trace <= 1+(r+z)*h
            if k > 11:
                assert trace <= 1+F(3, (2*n+1)**6)
            mat = float(r)*np.eye(h)
            mat[np.arange(sizes[0]), np.arange(sizes[0])] += float(z)
            mat[-1, -1] += float(p)
            for l in range(len(counts)-1):
                edges = Counter((path[l], path[l+1]) for path in paths)
                for (x, y), c in edges.items():
                    i, j = idx[l][x], idx[l+1][y]
                    a, b = counts[l][x], counts[l+1][y]
                    assert a*p*F(c, a) == b*k*k*z*F(c, b)
                    mat[i, j] = mat[j, i] = float(r/2)*c/(a*b)**.5
                    steps += 1
            eig = np.linalg.eigvalsh(mat)
            min_eig = min(min_eig, float(eig[0]))
            assert eig[0] > -2.e-12 and abs(eig[-1]-1) < 2.e-12
            assert abs(eig.sum()-float(trace)) < 2.e-11
            cases += 1
    print("MAT14-18 drift matrices", cases, "exact balance pairs", steps,
          "smallest numerical eigenvalue %.3g" % min_eig)


class Proposal:
    """Integer proposal kernels, star probability 1/5 on the small examples."""

    def __init__(self, n, q):
        self.n = n
        self.q = q
        self.bits = 2*n
        self.d = 1 << self.bits
        self.p = q*self.d
        self.star = [(s, u | (reverse_word(v, n) << n))
                     for s, u, v in marker_atoms(n)]
        self.mass = len(self.star)

    def rotate(self, u, sign):
        if sign == 0:
            return u
        s = sign % self.bits
        return ((u << s) & (self.d-1)) | (u >> (self.bits-s))

    def rev(self, rec):
        c, h, s, a, b = rec
        return (h, c, -s, (-a) % self.q, self.rotate(b, -s))

    def move(self, u, rec, noise):
        _, _, s, a, b = rec
        g, z = divmod(u, self.d)
        return (g+a) % self.q * self.d + (self.rotate(z, s) ^ b ^ noise)

    def kernel(self, rec, nc, hold):
        rev = self.rev(rec)
        assert self.rev(rev) == rec
        ar = np.zeros((nc*self.p, nc*self.p), dtype=np.int64)
        for r in sorted({rec, rev}):
            c, h, s, _, _ = r
            if s:
                err = (0, 1 << (((s-1)//2) % self.bits))
                w = self.mass
            else:
                err = [z for _, z in self.star]
                w = 1
            for u in range(self.p):
                for noise in err:
                    v = self.move(u, r, noise)
                    ar[c*self.p+u, h*self.p+v] += w
        assert np.array_equal(ar, ar.T)
        if hold:
            ar += np.diag(ar.sum(axis=1))
        return ar


def orbit_checks():
    tests, shocks = 0, 0
    for n, q, nc in ((2, 2, 3), (3, 2, 2)):
        rule = Proposal(n, q)
        dim = nc*rule.p
        v = np.arange(dim) % 13 - 6
        sm = np.zeros((dim, dim), dtype=np.int64)
        for r in product(range(nc), range(nc), (-1, 0, 1), range(q), range(rule.d)):
            if r > rule.rev(r):
                continue
            a = rule.kernel(r, nc, False)
            sm += a
            k = a + np.diag(a.sum(axis=1))
            # The two expressions for the signless Laplacian are integral here.
            x, y = np.nonzero(a)
            form = int(v @ k @ v)
            assert form >= 0
            assert 2*form == int((a[x, y]*(v[x]+v[y])**2).sum())
            if r[0] != r[1]:
                assert not np.any(a.diagonal()) and np.max(a) > 0
                shocks += 1
            tests += 1
        assert np.all(sm == 5*rule.mass)
        assert np.array_equal(sm + np.diag(sm.sum(axis=1)),
                              5*rule.mass*(np.ones_like(sm)+dim*np.eye(dim, dtype=np.int64)))
    print("MAT20-23 exact report orbits", tests, "indefinite pure proposals", shocks)


def path_checks():
    """Use both endpoint marginals of actual products; no conditional sampling."""
    tests = 0
    for n, q in ((2, 8), (3, 2)):
        rule = Proposal(n, q)
        p = rule.p
        for s, noise in rule.star:
            for hold in (False, True):
                # Relative to the star, left increments +, right increments -.
                # Reverse the orientation of several reports as a check as well.
                sequence = [(int(not hold), -1)] + [(1, 1)]*(n-s)
                if hold:
                    sequence.append((0, -1))
                sequence.append((1, 0))
                if hold:
                    sequence.append((0, 1))
                sequence.extend([(1, 1)]*s + [(int(not hold), -1)])
                left, right = 1, len(sequence)-1
                blocks, records, colors = [], [], [0]
                for t, (jump, mode) in enumerate(sequence, 1):
                    rec = (0, 1, mode, (3*t+1) % q, (t*7+5) % rule.d)
                    records.append(rec)
                    # Each block acts on the two possible colors in this edge.
                    blocks.append(rule.kernel(rec if t % 2 else rule.rev(rec), 2, hold))
                    colors.append(int(jump))
                assert max(int(a.sum(axis=1).max()) for a in blocks)**len(blocks)*2*p < 2**63

                def contract(i, j):
                    out = blocks[i]
                    for t in range(i+1, j):
                        # The new source color is necessarily the previous
                        # actual target. This is the whole nonzero intersection.
                        k = colors[t]
                        out = out[:, k*p:(k+1)*p] @ blocks[t][:p, :]
                    return out

                full = contract(0, len(blocks))
                assert int(full.sum()) > 0
                g = (np.arange(2*p) % p)//rule.d
                assert len(set(int(full[:, g == x].sum()) for x in range(q))) == 1
                for row in full:
                    assert len(set(g[np.nonzero(row)])) <= 4
                segment = contract(left, right)
                before = blocks[0].sum(axis=0)
                after = blocks[-1].sum(axis=1)
                # Outer data and the two shared colors reweight this product.
                lweights = np.zeros(2*p, dtype=np.int64)
                rweights = np.zeros(2*p, dtype=np.int64)
                k = colors[left]
                lweights[:p] = before[k*p:(k+1)*p]
                k = colors[right]
                rweights[k*p:(k+1)*p] = after[:p]
                shared = segment*lweights[:, None]*rweights[None, :]
                assert int(shared.sum()) == int(full.sum())
                for start, mask in product((0, p//2, p-1), range(1 << n)):
                    value = start
                    pos = 0
                    for t in range(left+1, right+1):
                        if not colors[t]:
                            continue
                        rec = records[t-1]
                        z = noise if rec[2] == 0 else (mask >> pos) & 1
                        value = rule.move(value, rec, z)
                        pos += int(rec[2] != 0)
                    assert pos == n
                    end = colors[right]*p+value
                    for mat in (segment, shared):
                        num = int(mat[start, end])*int(mat.sum())
                        den = int(mat[start].sum())*int(mat[:, end].sum())
                        assert den > 0 and F(num, den) == F(4*q, n-1)
                        tests += 1
    print("MAT24-28 selected path ratios with local and shared reports", tests)


def walks():
    trials = 0
    for n in (4, 8, 12, 16, 24, 32):
        for b in range(n//4, 3*n//4+1):
            a = n-b
            cnt = [0]*(n+1)
            cnt[b] = 1
            time_sum = 0
            early_l = early_r = 0
            stop = 4*n*n
            for t in range(1, stop+1):
                time_sum = 2*(time_sum + sum(cnt[1:n]))
                nxt = [0]*(n+1)
                nxt[0], nxt[n] = 2*cnt[0], 2*cnt[n]
                for j in range(1, n):
                    nxt[j-1] += cnt[j]
                    nxt[j+1] += cnt[j]
                cnt = nxt
                if t <= n*n//512:
                    early_l, early_r = cnt[0] << (stop-t), cnt[n] << (stop-t)
                if t == 1 or t % n == 0:
                    assert sum(cnt) == 1 << t
                    assert sum((j-b)*v for j, v in enumerate(cnt)) == 0
                    assert sum((j-b)**2*v for j, v in enumerate(cnt)) == time_sum
            scale = 1 << stop
            assert time_sum <= a*b*scale
            assert 16*sum(cnt[1:n]) <= scale
            assert 32*(early_l+early_r) <= scale
            assert 32*min(cnt[0]-early_l, cnt[n]-early_r) >= 5*scale
            trials += 1
    print("MAT27 exact stopped walks", trials, "maximum horizon", stop)


def segment_only():
    tests = 0
    for n in range(2, 7):
        size = 2**n
        # An integer mixture of three independent copies and one reversal.
        cols = np.array([reverse_word(v, n) for v in range(size)])
        mass = 3 + size*(np.arange(size)[:, None] == cols[None, :])
        for s in range(2, n+1):
            reported = np.arange(size) >> (s-1)
            for t in range(s, n+1):
                left = np.arange(size) >> (n-t)
                coarse = np.zeros((1 << t, size), dtype=np.int64)
                np.add.at(coarse, left, mass)
                reduced = coarse.reshape(1 << t, -1, 1 << (s-1)).sum(axis=2)
                for u, v in product(range(size), repeat=2):
                    x = u ^ int(cols[v])
                    if x >> (n-s+1) and not ((x >> (n-t)) & ((1 << (t-s+1))-1)):
                        actual = F(int(coarse[left[u], v]) << (s-1),
                                   int(reduced[left[u], reported[v]]))
                        assert actual == F(3, 3+(1 << (t-s+1)))
                        tests += 1
    print("MAT39-40 rare reversal true segment ratios", tests)



def true_circle():
    """Actual circular and open laws on the same step and observation tensors."""
    rng = np.random.default_rng(24603)
    n, back, h, el = 5, 6, 2, 3
    a, b = 1, 4
    xs, ys = list(range(n+1)), list(range(n+1, 2*n+1))
    xyz = np.indices((2,)*(2*n+1))
    cases, cells = 0, 0
    worst = 0.

    def close(l, r):
        nonlocal worst
        error = float(np.max(np.abs(l-r)))
        worst = max(worst, error)
        assert error < 1.e-11

    for _ in range(16):
        x, y = rng.uniform(.8, 1.3, size=2)
        t = rng.uniform(.05, .45)
        mat = np.array([[x, t], [t, y]])
        mat /= np.linalg.eigvalsh(mat)[-1]
        powers = [np.linalg.matrix_power(mat, r) for r in range(n+back+1)]
        traces = [np.trace(z) for z in powers]
        c = np.sqrt(np.diag(powers[h]))
        norm = c @ powers[n] @ c
        gamma = norm / traces[-1]
        rho = gamma*c*c
        link = powers[el]/np.outer(c, c)
        assert np.max(link) <= 1+1.e-12
        obs = rng.integers(1, 20, (2, 2, 2)).astype(float)
        obs /= obs.sum(axis=-1, keepdims=True)
        raw = np.ones(xyz[0].shape)
        for step in range(n):
            raw *= (mat[:, :, None]*obs)[xyz[step], xyz[step+1], xyz[ys[step]]]
        p = raw*powers[back][xyz[0], xyz[n]]/traces[-1]
        q = raw*c[xyz[0]]*c[xyz[n]]/norm
        close(q.sum(), 1)
        close(p.sum(), 1)
        w = p/q
        close(w, (link @ np.diag(rho) @ link.T)[xyz[0], xyz[n]])

        def fields(prob):
            cache = {}

            def density(idx):
                key = tuple(sorted(set(idx)))
                if key not in cache:
                    axes = tuple(i for i in xs+ys if i not in key)
                    cache[key] = prob.sum(axis=axes, keepdims=True)
                return cache[key]

            def info(l, r, cond):
                return np.log((density(l+r+cond)*density(cond)) /
                              (density(l+cond)*density(r+cond)))
            return density, info

        dp, ip = fields(p)
        dq, iq = fields(q)

        def wt(idx):
            return dp(idx)/dq(idx)

        def project(value, idx):
            axes = tuple(i for i in xs+ys if i not in idx)
            return (q*value).sum(axis=axes, keepdims=True)/dq(idx)

        l, r = [], []
        dstar, vbound = np.zeros_like(q), np.zeros_like(q)
        for z in range(2):
            alpha, beta = link[xyz[0], z], link[xyz[n], z]
            left = [np.broadcast_to(project(alpha, ys+[i]), q.shape) for i in xs]
            right = [np.broadcast_to(project(beta, ys+[i]), q.shape) for i in xs]
            l.append(left)
            r.append(right)
            dstar += rho[z]*np.min(left, axis=0)*np.min(right, axis=0)
            vbound += rho[z]*(np.max(np.abs(left[:a+1]-alpha), axis=0)
                               + np.max(np.abs(right[b:]-beta), axis=0))
        for v in (.1, .3, .6):
            assert p[dstar <= v].sum() <= 3*rho.sum()**(2/3)*v**(1/3)+1.e-12
        for i in xs:
            for j in xs[i:]:
                joint = wt(ys+[i, j])
                close(joint, sum(rho[z]*l[z][i]*r[z][j] for z in range(2)))
                assert np.all(joint+1.e-12 >= dstar)
                if i == j:
                    continue
                pval, qval = ip([i], [j], ys), iq([i], [j], ys)
                close(pval-qval, np.log(joint*wt(ys)/(wt(ys+[i])*wt(ys+[j]))))
                hval = ip(xs[:i+1], xs[j:], ys)
                w1, w2 = wt(xs[:i+1]+ys), wt(xs[j:]+ys)
                close(hval-pval, np.log(w/joint)-np.log(w1/wt(ys+[i]))
                      - np.log(w2/wt(ys+[j])))
                if i <= a and j >= b:
                    for u0, v0 in ((w, joint), (w1, wt(ys+[i])), (w2, wt(ys+[j]))):
                        assert np.all(abs(u0-v0) <= vbound+1.e-12)
                cells += p.size

        def trace_drop(length):
            return (2*(traces[2*el]-traces[2*el+length])
                    + traces[h]-traces[h+2*length])

        for i in (a, n-b):
            diff = np.sum((link[xyz[0]]-link[xyz[i]])**2*rho, axis=-1)
            assert (q*diff).sum() <= gamma*np.sqrt(traces[h])*trace_drop(i)+1.e-12
            eval_norm = np.sqrt(np.diag(powers[h+2*i]))
            assert np.all(powers[i] @ c >= eval_norm-1.e-12)
        expected = 3*np.sqrt(rho.sum()*gamma*np.sqrt(traces[h]))
        expected *= np.sqrt(trace_drop(a))+np.sqrt(trace_drop(n-b))
        assert (q*vbound).sum() <= expected+1.e-12

        outer = ip([0], [n], ys)
        d = (p*(ip(xs[:a+1], xs[b:], ys)-outer)).sum()
        costs = [(p*ip([a], [b], cond)).sum() for cond in (ys, ys[a:b])]
        lm = np.log(traces[h]/traces[-1])/(back-h)

        def g(length):
            weight = powers[length]*powers[n+back-length].T/traces[-1]
            return np.sum(weight*np.log(powers[length]))

        for t in range(1, n):
            close((p*ip([0], [n], [t])).sum(),
                  g(back)+g(n+back)-g(back+t)-g(n+back-t))
        assert d >= -1.e-12
        assert d <= min(costs)-(p*outer).sum()+(a+n-b)*lm+1.e-12
        cases += 1
    print("MAT41-62 circular/open tables", cases, "true path atoms x intervals", cells,
          "max absolute residual %.2g" % worst)


def stationary_empty():
    # Two independent permutations, four signed letters, an actual word (+a,+b).
    d = 5
    all_perms = list(permutations(range(d)))
    inverses = {p: tuple(p.index(i) for i in range(d)) for p in all_perms}
    hits = Counter()
    words = [w for w in product(range(4), repeat=2) if len({s//2 for s in w}) < 2]
    for p, q in product(all_perms, repeat=2):
        letters = (p, inverses[p], q, inverses[q])
        target = q[p[0]]
        for a, b in words:
            hits[a, b] += int(letters[b][letters[a][0]] == target)
    assert all(hits[w]*d == len(all_perms)**2 for w in words)
    # On the five-cycle a two-letter simple path is its initial vertex u,
    # followed by two positive edges, or that same pair in reverse.
    # Use flip probability 1/4. There are 5*2^5=160 full states.
    bits = 2**d
    dim = d*bits
    micro = np.zeros((dim, dim), dtype=np.int64)
    for edge in range(d):
        prev = (edge-1) % d
        for x, y in product(range(bits), repeat=2):
            if (x ^ y) & (1 << prev):
                continue
            count = 1 if (x ^ y) & (1 << edge) else 3
            i, j = edge*bits+x, ((edge+1) % d)*bits+y
            micro[i, j] += count
            micro[j, i] += count
    norm = 2 * 4 * 2**(d-2)
    assert np.array_equal(micro.T, micro) and np.all(micro.sum(axis=1) == norm)
    square = micro @ micro
    tested = 0
    for start, sign in product(range(d), (-1, 1)):
        target = (start+2*sign) % d
        lane = start if sign == 1 else target
        for x, y in product(range(bits), repeat=2):
            i, j = start*bits+x, target*bits+y
            g = 1 if (x ^ y) & (1 << lane) else 3
            assert dim*int(square[i, j])*8 == norm**2*d*g
            tested += 1
    # Two overlapping length-four clockwise windows on a nine-cycle.
    # A lane sees copies on its own four edges and independent new bits elsewhere.
    joint = Counter()
    for rand in product(range(4), range(4), range(2), range(2), range(2), range(2)):
        rows = [(0, 0)]
        for t in range(6):
            x, y = rows[-1]
            x = x ^ int(rand[0] == 0) if t == 0 else x if t < 4 else rand[t-2]
            y = rand[4+t] if t < 2 else y ^ int(rand[1] == 0) if t == 2 else y
            rows.append((x, y))
        joint[rows[0][0]^rows[4][0], rows[2][1]^rows[6][1]] += 1
    assert [joint[j] for j in product(range(2), repeat=2)] == [144, 48, 48, 16]
    print("MAT64-70 omitted-generator comparisons", len(words)*len(all_perms)**2,
          "exact five-cycle endpoint scores", tested, "two-window paths", sum(joint.values()))

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The finite checks use assertions. Run without -O.")
    assert sys.argv[1:] in ([], ["--lean"])
    rectangles()
    projected_tables()
    markers()
    drift()
    orbit_checks()
    path_checks()
    walks()
    segment_only()
    true_circle()
    stationary_empty()
    if "--lean" in sys.argv:
        audit()
