"""Finite DS audits. Only read the local sources and frozen Lean libraries."""
from fractions import Fraction as F
from itertools import product, permutations, combinations
from math import (asinh, exp, factorial, isqrt, log, log1p, pi, prod, sin, sqrt)
import os
from pathlib import Path
import re
import subprocess
import sys

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs and any(p.parents[3].name == "mathlib" for p in libs)
    src = HERE / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(src)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(result.stdout, end="")
    result.check_returncode()
    deps = re.findall(r"'Assign210\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    deps.extend((n, "") for n in re.findall(
        r"'Assign210\.(\w+)' does not depend on any axioms", result.stdout))
    text = src.read_text()
    expected = re.findall(r"^theorem (\w+)", text, re.M)
    printed = re.findall(r"^#print axioms (\w+)", text, re.M)
    assert len(deps) == len(set(expected)) == 45
    assert sorted(n for n, _ in deps) == sorted(expected) == sorted(printed)
    assert not re.search(r"\b(?:sorry|admit|axiom)\b", text)
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean declarations and axiom lists", len(deps))


def close(a, b, tol=3.e-10):
    assert np.allclose(a, b, rtol=tol, atol=tol), (a, b)


def le(a, b):
    assert np.all(a <= b+3.e-10*(1+abs(b))), (a, b)


def document():
    doc = (HERE / "README.md").read_text()
    eqs = re.findall(r"\\tag\{DS(\d+[a-z]?)\}", doc)
    wanted = list(map(str, range(1, 13)))+["12a", "12b", "12c", "12d", "12e"]+list(map(str, range(13, 21)))+["20a"]+list(map(str, range(21, 32)))+["31a", "31b", "31c", "32", "33", "33a", "33b", "34", "35"]
    assert eqs == wanted, eqs
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}'),
                 (r'\begin{cases}', r'\end{cases}'), ('{', '}')):
        assert doc.count(a) == doc.count(b), (a, b, doc.count(a), doc.count(b))
    links = set(re.findall(r'\]\(([^)]+)\)', doc))
    assert all((HERE / path).is_file() for path in links), links
    index = (HERE.parent / "physical-readout210" / "INPUT.md").read_text()
    assert "../physical-assign210/README.md" in index
    assert doc.count(r"\[") == len(eqs)
    return len(eqs), len(links)


def normalized(x):
    return x/x.sum()


def permutations_with_weights(a):
    return {perm: prod(a[i, j] for i, j in enumerate(perm))
            for perm in permutations(range(len(a)))}


def permanent(a):
    return sum(permutations_with_weights(a).values())


def subsets(n):
    for r in range(n+1):
        yield from combinations(range(n), r)


def integer_matrix(rng, n):
    return np.vectorize(int, otypes=[object])(rng.integers(1, 8, size=(n, n)))


def posterior(rng):
    matrices = permutations_tested = tests = changes = different = 0
    for n in (2, 3, 4, 5):
        perms = list(permutations(range(n)))
        for _ in range(6):
            m, ext = integer_matrix(rng, n), integer_matrix(rng, n)
            row_scale = integer_matrix(rng, n)[:, 0]
            col_scale = integer_matrix(rng, n)[0]
            scale = np.outer(row_scale, col_scale)
            raw = permutations_with_weights(m)
            sep = permutations_with_weights(m*scale)
            for pi in perms:
                assert sep[pi] == raw[pi]*prod(row_scale)*prod(col_scale)
            # General positive exterior. Count partial assignments before averaging.
            q = m**4 * ext * scale
            weights = permutations_with_weights(q)
            z = sum(weights.values())
            post = {pi: F(weights[pi], z) for pi in perms}
            assert sum(post.values()) == 1
            changes += any(post[pi] != F(raw[pi]**4, sum(v**4 for v in raw.values()))
                           for pi in perms)
            edge = {}
            for i, j in product(range(n), repeat=2):
                minor = np.delete(np.delete(q, i, axis=0), j, axis=1)
                edge[i, j] = F(q[i, j]*permanent(minor), z)
                assert edge[i, j] == sum(post[pi] for pi in perms if pi[i] == j)
            scores = {pi: sum(edge[i, pi[i]] for i in range(n)) for pi in perms}
            for pi in perms:
                true_value = sum(weights[sigma]*sum(i == j for i, j in zip(pi, sigma))
                                 for sigma in perms)
                assert scores[pi] == F(true_value, z)
                permutations_tested += 1
            best_all = max(weights.values())
            different += all(scores[pi] < max(scores.values()) for pi in perms
                             if weights[pi] == best_all)
            sums = {pi: F(0) for pi in perms}
            for sel in subsets(n):
                sub = {col: permanent(m[np.ix_(sel, col)])
                       for col in combinations(range(n), len(sel))}
                value = 0
                for pi in perms:
                    col = tuple(sorted(pi[i] for i in sel))
                    top = factorial(len(sel))*prod(m[i, pi[i]] for i in sel)
                    u = F(top, sub[col])
                    value += u
                    sums[pi] += u
                    tests += 1
                assert value == factorial(n)
            u = {pi: sums[pi]/(2**n) for pi in perms}
            assert sum(u.values()) == factorial(n)
            for b in (1, 3, 9, 27):
                assert b*sum(u[pi] >= b for pi in perms) <= factorial(n)
                assert b*sum(post[pi] for pi in perms
                             if factorial(n)*post[pi]*b < u[pi]) <= 1
            le(sum(float(post[pi])*log(u[pi]) for pi in perms),
               sum(float(post[pi])*log(factorial(n)*post[pi]) for pi in perms))
            matrices += 1
    assert changes == matrices and different
    return matrices, permutations_tested, tests, changes, different


def sinkhorn(a):
    v = np.ones(len(a))
    for _ in range(10000):
        f = a*v
        b = f/f.sum(axis=1, keepdims=True)
        if np.max(np.abs(b.sum(axis=0)-1)) < 2.e-13:
            close(b.sum(0), 1)
            close(b.sum(1), 1)
            return b, v
        v /= b.sum(axis=0)
        v /= v.max()
    raise AssertionError("positive scaling did not converge")


def evidence(a):
    n = len(a)
    logweights = []
    costs = []
    best = None
    for sel in subsets(n):
        r = len(sel)
        if not r:
            logweights.append(0.)
            costs.append(0.)
            continue
        sub = a[np.ix_(sel, sel)]
        W = permutations_with_weights(sub)
        ll = log(factorial(r)*np.diag(sub).prod()/sum(W.values()))
        B, v = sinkhorn(sub)
        l = np.log(np.diag(B)*r).sum()
        T = np.log(np.diag(sub))[:, None]-np.log(sub)
        cost = r*log(r)+(B*(np.log(B)+T)).sum()
        close(l, cost)
        close(l+log(factorial(r))-r*log(r)-log(permanent(B)), ll)
        le(factorial(r)/(r**r), permanent(B))
        le(permanent(B), 1.)
        le(ll, l)
        le(l-r*log(r)+log(factorial(r)), ll)
        probs = np.array(list(W.values()))/sum(W.values())
        gaps = np.array([sum(T[i, j] for i, j in enumerate(p)) for p in W])
        close(log(factorial(r))+probs@(np.log(probs)+gaps), ll)
        for alt in (np.eye(r), np.full((r, r), 1/r), (B+np.eye(r))/2):
            keep = alt > 0
            other = r*log(r)+(alt[keep]*(np.log(alt[keep])+T[keep])).sum()
            le(l, other)
        value = r*log(n/r)+cost
        if best is None or best[0] < value:
            best = (value, sel, v)
        costs.append(value)
        logweights.append(ll)
    vv = np.full(n, 1.e-24)
    vv[list(best[1])] = best[2]
    score = np.maximum(0, np.log(n*np.diag(a)*vv/(a@vv))).sum()
    close(max(costs), score)
    ln = log(np.exp(logweights).mean())
    le(score-n*(1+log(2)), ln)
    le(ln, score)
    return score/n, ln, len(costs)-1, len(best[1])


def cycles(n):
    for size in range(2, n+1):
        for indices in combinations(range(n), size):
            for tail in permutations(indices[1:]):
                yield (indices[0],)+tail


def eligible(s, d):
    n = len(s)
    short = []
    for cyc in cycles(n):
        diff = sum(s[i, i]-s[i, j] for i, j in zip(cyc, cyc[1:]+cyc[:1]))
        if diff <= d*len(cyc):
            short.append(frozenset(cyc))
    best = max((sel for sel in subsets(n) if all(not c.issubset(sel) for c in short)),
               key=len)
    return best, short


def assignments(rng):
    counts = tested = partial = cyclechecks = mixed = 0
    for n in range(2, 7):
        for _ in range(9):
            a = np.exp(rng.normal(0, 1.2, (n, n)))
            s = np.log(a)
            G = rng.normal(0, 1, (n, 2))
            scaled = np.exp(s+G[:, 0, None]+G[None, :, 1])
            emp, ln, tests, nr = evidence(a)
            check = evidence(scaled)
            close((emp, ln), check[:2])
            tested += 2*tests
            partial += nr < n
            for d in (.05, .4, 1.0):
                best, short = eligible(s, d)
                assert len(eligible(np.log(scaled), d)[0]) == len(best)
                le(log(factorial(n))-(n-len(best))*log(n)-n*log(2)
                   -log1p((factorial(n)-1)*exp(-2*d)), ln)
                # Equivalent all-permutation test, including cycles of length > 2.
                true_size = 0
                for sel in subsets(n):
                    valid = True
                    for perm in permutations(sel):
                        cost = sum(s[i, i]-s[i, j] for i, j in zip(sel, perm))
                        moved = sum(i != j for i, j in zip(sel, perm))
                        if moved and cost <= d*moved:
                            valid = False
                        cyclechecks += 1
                    if valid:
                        true_size = max(true_size, len(sel))
                assert true_size == len(best)
                degree = [sum(i in c for c in short) for i in range(n)]
                price = [F(1, max(degree[i] for i in c)) for c in short]
                assert all(sum(z for z, c in zip(price, short) if i in c) <= 1
                           for i in range(n))
                assert len(best)+sum(price) <= n
                group = rng.integers(-1, 2, size=n)
                ub = (group == -1).sum()
                for g in (0, 1):
                    ix = np.where(group == g)[0]
                    ng = sum(s[i, i]+s[j, j]-s[i, j]-s[j, i] > 2*d
                             for i, j in combinations(ix, 2))
                    ub += min(len(ix), (1+sqrt(1+8*ng))/2)
                le(len(best), ub)
                mixed += bool(short and len(best) > 1)
            counts += 1
    assert partial and mixed
    return counts, tested, partial, cyclechecks, mixed


def population():
    # All samples of a fixed 2 by 2 true table, with two exterior conditions.
    f = np.array([[4., 1.], [2., 5.]])
    m = f**4
    joint = [np.outer([3., 1.], [5., 1.])*m, np.outer([1., 4.], [1., 6.])*m]
    pu = normalized(np.array([q.sum() for q in joint]))
    law = list(map(normalized, joint))
    p = normalized(sum(joint))
    close(p, pu[0]*law[0]+pu[1]*law[1])
    nu = p.sum(0)
    nu_alt = law[0].sum(0)
    states = list(product(range(2), repeat=2))
    samples = transferred = discriminators = auxiliary = resamples = 0
    for F0 in (f, (m+m[:, ::-1])**.25):
        for n in (2, 3, 4):
            paths, weights, gvals = [], [], []
            ev, lower = 0., 0.
            for z in product(range(len(states)), repeat=n):
                mass = prod(p.ravel()[i] for i in z)
                u = [prod(r.ravel()[i] for i in z) for r in law]
                left, right = map(list, zip(*(states[i] for i in z)))
                zf = F0[np.ix_(left, right)]
                zz, ll, _, _ = evidence(zf)
                ev += mass*zz
                lower += mass*ll
                g = [len(eligible(np.log(zf), d)[0])/n for d in (.03, .6, 1.7)]
                paths.append((np.array(left), np.array(right), zf))
                weights.append([mass, *u])
                gvals.append(g)
                samples += 1
            le(ev-1-log(2), lower/n)
            weights = np.array(weights)
            close(weights.sum(axis=0), 1)
            eg = weights.T@np.array(gvals)
            le(eg[:, 1:], eg[:, :-1])
            if n > 2:
                le(eg, previous)
            previous = eg
            for a in (-1.5, 0., .8, 1.7):
                v = np.exp([a, -a])
                alt = F0*v/((F0*v)@nu_alt)[:, None]
                vv = v*nu_alt/nu
                R = F0*vv/((F0*vv)@nu)[:, None]
                close(alt*nu_alt/nu, R)
                close(R@nu, 1)
                transferred += 1
                for s0 in (.5, 2., 6.):
                    le(nu_alt[nu_alt/nu < exp(-s0)].sum(), exp(-s0))
                scores, marginal2 = [], np.zeros(3)
                for (left, right, A), prob in zip(paths, weights[:, 0]):
                    r = n*np.diag(A)*vv[right]/(A@vv[right])
                    scores.append(np.log(r).clip(0, log(n)).mean())
                    if n > 2:
                        # Uniform resampling on the labelled table, with replacement.
                        for i, j in product(range(n), repeat=2):
                            s = np.log(A)
                            t = s[i, i]+s[j, j]-s[i, j]-s[j, i]
                            marginal2 += prob*(.5+.5*(t>2*np.array([.03, .6, 1.7])))/n**2
                            resamples += 1
                average = np.dot(weights[:, 0], scores)
                le(average, ev)
                logscore = np.log(R)
                le((p*logscore.clip(0, log(n))).sum()-log(2-1/n), average)
                le((p*np.log(n*R/(R+n-1)).clip(0)).sum(), average)
                for j, d in enumerate((.03, .6, 1.7)):
                    if n == 2:
                        if a == -1.5:
                            reference = eg[0].copy()
                    else:
                        close(marginal2[j], (1-1/n)*reference[j]+.5/n)
                    for t in (.2, .8, 1.2, 2.):
                        le(p[logscore > d+t].sum(), eg[0, j]+(n-1)*exp(-t))
                        if n > 2:
                            le(ev/log(n), reference[j]+1/n+exp(-t)+(d+t)/log(n))
                        discriminators += 1
                        for L in (.03, .35, 1.):
                            im = [np.log(a0.sum(0)/nu) for a0 in law]
                            high = sum(w*r[:, z0 > L].sum()
                                       for w, r, z0 in zip(pu, law, im))
                            le(p[logscore > d+t+L].sum(),
                               high+pu@eg[1:, j]+(n-1)*exp(-t))
                            # BA16 with two different additive gauges.
                            for x, y in (([0., 0.], [0., 0.]), ([1., .4], [-.8, .7])):
                                residual = np.log(F0)-np.array(x)[:, None]-np.array(y)
                                true, other = 0., 0.
                                for w0, r, logratio in zip(pu, law, im):
                                    true += w0*r[logratio+residual > L+d].sum()
                                    indep = np.outer(r.sum(1), r.sum(0))
                                    other += w0*indep[residual < -t/2].sum()
                                le(p[logscore > d+t+L].sum(),
                                   true+sqrt(2*exp(-t/2)+2*other))
                                auxiliary += 1
    return samples, transferred, discriminators, auxiliary, resamples


def bridges():
    # Genuine conditional bridge on a positive finite chain.
    kernels = [np.array(k, dtype=object) for k in
               ([[3, 1], [2, 7]], [[2, 5], [7, 1]], [[8, 1], [1, 4]], [[7, 2], [5, 6]])]
    M = [kernels[-1]]
    for k in reversed(kernels[:-1]):
        M.insert(0, k@M[0])
    private, mg, ratios, twin, anchor = 0, 0, 0, 0, 0
    for mode in (0, 1):
        Z = [m+mode*m[:, ::-1] for m in M]
        for v in (np.array([1, 2]), np.array([5, 1])):
            for step in range(3):
                k, z, nxt = kernels[step], Z[step], Z[step+1]
                assert np.array_equal(k@nxt, z)
                for row, col in product(range(2), repeat=2):
                    bridge = [F(k[row, y]*nxt[y, col], z[row, col]) for y in range(2)]
                    assert sum(bridge) == 1
                    for c in range(2):
                        assert sum(bridge[y]*F(nxt[y, c], nxt[y, col]) for y in range(2)
                                   ) == F(z[row, c], z[row, col])
                        ratios += 1
                    for theta in (.125, .25, .5, 1.):
                        for nu in ([.3, .7], [.8, .2]):
                            def inv(a, i):
                                return np.dot(nu, v*np.array(a[i], float)**theta)/(
                                    v[col]*float(a[i, col])**theta)
                            le(sum(float(bridge[y])*inv(nxt, y) for y in range(2)), inv(z, row))
                            mg += 1
                    for x in range(2):
                        # Reweight the actual bridge to the centre-summed mixture at the right.
                        other = F(k[row, x]*M[step+1][x, col], M[step][row, col])
                        assert other <= F(z[row, col], M[step][row, col])*bridge[x]
                        private += 1
    for mode in (0, 1):
        for u, t in product(range(1, 6), repeat=2):
            env = (np.array([[u, 1], [3, t]], dtype=object),
                   np.array([[7, t], [u, 2]], dtype=object))
            law = [[F(v, (g*M[0]).sum()) for v in (g*M[0]).ravel()] for g in env]
            weights = (F(u, u+t), F(t, u+t))
            p = [sum(w*l[i] for w, l in zip(weights, law)) for i in range(4)]
            j = M[0]+mode*M[0][:, ::-1]
            for a, c in product(range(2), repeat=2):
                amp = [F(j[x, c]*j[a, y], M[0][x, y]*j[a, c])
                       for x, y in product(range(2), repeat=2)]
                y1 = sum(w*x for w, x in zip(p, amp))
                y2 = sum(w*x*x for w, x in zip(p, amp))
                loss = sum(w*(1-y1*x/y2)**2 for w, x in zip(p, amp))
                assert loss == 1-y1*y1/y2
                assert all(amp[2*x+y]*M[0][x, y] == F(j[x, c]*j[a, y], j[a, c])
                           for x, y in product(range(2), repeat=2))
                anchor += 4
                g2 = sum(w*sum(q*r for q, r in zip(l, amp))**2 for w, l in zip(weights, law))
                twin2 = sum(w*l[i]*l[k]*amp[i]*amp[k] for w, l in zip(weights, law)
                            for i, k in product(range(4), repeat=2))
                assert y1**2 <= g2 == twin2 <= y2
                twin += 1
    return private, ratios, mg, anchor, twin


def gram4(r, p):
    inner = (r.T*p)@r
    return float(p@(inner**2)@p)


def partition(W, p, cells):
    h = np.eye(max(cells)+1)[cells]
    m = p@h
    pooled = (h.T*p)@W@(h.T*p).T/np.outer(m, m)
    avg = h@pooled@h.T
    return h, avg, W-avg


def regularize(W, p, delta):
    n = len(p)
    cells = np.zeros(n, dtype=int)
    masks = np.array(list(product([0., 1.], repeat=n)))
    rounds = 0
    while True:
        _, avg, residual = partition(W, p, cells)
        if gram4(residual, p) <= delta:
            return cells, rounds
        # Exact maximum over row sets, then take positive or negative columns.
        v = (masks*p)@(residual*p)
        i = np.argmax(v.clip(0).sum(axis=1))
        j = np.argmax((-v).clip(0).sum(axis=1))
        if v[i].clip(0).sum() > (-v[j]).clip(0).sum():
            a, b = masks[i], v[i] > 0
        else:
            a, b = masks[j], v[j] < 0
        gain = abs((a*p)@residual@(b*p))
        le(delta/4, gain)
        _, cells = np.unique(4*cells+2*a+b, return_inverse=True)
        _, refined, _ = partition(W, p, cells)
        close(p@(refined**2-avg**2)@p, p@((refined-avg)**2)@p)
        le(gain**2, p@(refined**2-avg**2)@p)
        rounds += 1
        assert rounds <= n


def topological(A, ids):
    pool = list(ids)
    order = []
    while pool:
        x = next(i for i in pool if all(A[j, i] == 0 for j in pool if j != i))
        order.append(x)
        pool.remove(x)
    return order


def perron(p, F0, theta):
    nu = p.sum(axis=0)
    left, right = map(np.ravel, np.indices(p.shape))
    q = 1/(2*theta)
    z = (p/F0**q).T@(F0**q)
    z = z/nu[:, None]*nu
    vals, vecs = np.linalg.eig(z)
    j = np.argmax(np.abs(vals))
    close(vals[j].imag, 0)
    u = np.abs(vecs[:, j].real)
    assert np.min(u) > 0
    lam = vals[j].real
    close(z@u, lam*u)
    K = F0[np.ix_(left, right)]/F0[left, right][:, None]
    K *= (u[right][None, :]/u[right][:, None])**(2*theta)
    close(p.ravel()@(K**q)@p.ravel(), lam)
    close(np.diag(K), 1)
    return K, lam, u


def reverse(rng):
    n = 6
    pidx = np.arange(9)
    _, cols = map(np.ravel, np.indices((3, 3)))
    H = np.eye(3)[cols]
    counts = traces = splits = increments = projections = overlaps = 0
    for theta in (.12, .25, .37):
        q, sigma = 1/(2*theta), 1-2*theta
        for _ in range(8):
            F0 = np.exp(rng.normal(0, .7, (3, 3)))+4*np.eye(3)
            law = normalized(np.exp(rng.normal(0, .6, (3, 3)))+6*np.eye(3))
            p = law.ravel()
            K, lam, u = perron(law, F0, theta)
            counts += 1
            for d in (.03, .22, .94):
                W = (K >= exp(-d)).astype(float)
                final, iters = regularize(W, p, .0003)
                increments += iters
                for _ in range(2):
                    sample = rng.choice(pidx, size=n, p=p)
                    uniform = np.full(n, 1/n)
                    ix = np.ix_(sample, sample)
                    sw = W[ix]
                    s = np.log(F0[np.ix_(sample//3, sample % 3)])
                    sel, _ = eligible(s, d)
                    order = topological(sw, sel)
                    assert sorted(order) == list(sel)
                    g = len(sel)/n
                    k = 3
                    labels = np.zeros((n, k))
                    for j, part in enumerate(np.array_split(order, k)):
                        labels[part.astype(int), j] = 1
                    x = np.tril(np.ones((k, k)), -1)
                    close((sw*(labels@x@labels.T)).sum(), 0)
                    for cells in (np.zeros(9, int), np.arange(9)//3, final, np.arange(9)):
                        h, w0, r = partition(W, p, cells)
                        tau, delta = gram4(r[ix], uniform), gram4(r, p)
                        for rv, vp in ((r[ix], uniform), (r, p)):
                            a, b = rng.uniform(-1, 1, (2, len(vp)))
                            le(((a*vp)@rv@(b*vp))**4, gram4(rv, vp))
                            traces += 1
                        obs = h[sample].sum(axis=0)
                        phi = h@((h[sample].T@labels)/np.maximum(obs, 1)[:, None])
                        eta = abs(obs/n-p@h).sum()
                        le(phi.sum(axis=1), 1.)
                        le(g-eta, p@phi.sum(axis=1))
                        le(p@phi, 1/k+1/n+eta)
                        fwd = phi@x.T@phi.T
                        back = phi@x@phi.T
                        zeta = p@(W*back)@p
                        le(zeta, k*(k-1)/2*(tau**.25+delta**.25+2*eta))
                        for j in range(k):
                            for i in range(j):
                                observed = (labels[:, j]@w0[ix]@labels[:, i])/n**2
                                le(abs(observed), tau**.25)
                                est = (phi[:, j]*p)@w0@(phi[:, i]*p)
                                le(abs(est-observed), 2*eta)
                                le((phi[:, j]*p)@W@(phi[:, i]*p), est+delta**.25)
                                splits += 1
                        overlaps += bool(np.any((H.T@(p[:, None]*phi)>0).sum(axis=1)>1))
                        for decay in (.25, .7):
                            alpha = decay**np.arange(k)
                            ratio = alpha[None, :]/alpha[:, None]
                            B = p@(K*(phi@ratio@phi.T))@p
                            same = p@(K*(phi@phi.T))@p
                            le(same, lam**(1/q)*(p@phi).max()**sigma)
                            le(p@(K*fwd)@p, lam**(1/q))
                            bound = (lam**(1/q)*((1/k+1/n+eta)**sigma+decay+
                                                 decay**(1-k)*zeta**sigma)
                                     +decay**(1-k)*exp(-d))
                            le(B, bound)
                            gcol = ((p*(phi@alpha))@H)/(p@H)
                            for xi in (1.e-5, .3):
                                y = gcol[cols]+xi
                                num = K@(p*y)
                                potential = u**(2*theta)*(gcol+xi)
                                R = F0*potential/((F0*potential)@law.sum(0))[:, None]
                                close(1/R.ravel(), num/y)
                                fac = p@((phi@alpha)/y)
                                le(fac, 1)
                                loss = p@(phi.sum(1)*np.sqrt(num/y))
                                second = p@((phi@(1/alpha))*num)
                                le(loss**2, fac*second)
                                le(second, B+xi*decay**(1-k)*lam**(1/q))
                                for b in (.1, .6, 1.):
                                    score = p@(np.log(R.ravel()).clip(0, b))/b
                                    le(g, score+eta+exp(b/2)*loss)
                                    projections += 1
    assert overlaps and increments
    return counts, traces, increments, splits, projections, overlaps


def separated():
    # A finite trace where even the conservative deterministic block budget is nontrivial.
    n, k = 512, 64
    p = np.full(n, 1/n)
    labels = np.eye(k)[np.arange(n)*k//n]
    K = np.full((n, n), 1.e-180)
    np.fill_diagonal(K, 1.)
    lam = p@(K**2)@p
    d, decay = 330., .01
    alpha = decay**np.arange(k)
    g = labels@alpha
    cost = p@((K@(p*g))/g)
    cap = sqrt(lam)*(sqrt(1/k)+decay)+decay**(1-k)*exp(-d)
    le(cost, cap)
    assert sqrt(cap)*exp(.5) < 1
    score = p@np.log(g/(K@(p*g))).clip(0, 1)
    le(1, score+sqrt(cap)*exp(.5))
    return n, k, cost, cap, score


def different_losses():
    q = np.array([[1, 2, 2], [3, 2, 2], [4, 1, 3]], dtype=object)
    w = permutations_with_weights(q)
    correct = {p: sum(v*sum(x == y for x, y in zip(p, z)) for z, v in w.items())
               for p in w}
    assert list(w.values()) == [6, 2, 18, 16, 6, 16]
    assert list(correct.values()) == [54, 34, 82, 84, 54, 76]
    assert max(w, key=w.get) != max(correct, key=correct.get)
    return sum(w.values()), max(w.values()), max(correct.values())


def empirical_law(n, weights, m):
    # E T_emp from the occupancy patterns of four indices, counted separately.
    touched = set()
    total = 0.
    for labels in product(range(4), repeat=4):
        unique = list(dict.fromkeys(labels))
        order = tuple(unique.index(a) for a in labels)
        if order in touched:
            continue
        touched.add(order)
        r = len(unique)
        mult = prod(n-i for i in range(r))
        def term(z):
            a, b, c, d = (z[i] for i in order)
            return weights[a, c]*weights[b, c]*weights[b, d]*weights[a, d]
        total += mult*sum(term(z)*prod(m[i] for i in z)
                          for z in product(range(len(m)), repeat=r))
    assert len(touched) == 15
    return total/n**4


def concentration(rng):
    traces = marginals = 0
    for _ in range(4):
        p = normalized(rng.random(3))
        r = rng.uniform(-1, 1, (3, 3))
        th = gram4(r, p)
        for n in (4, 5, 7):
            empirical = 0.
            dev = 0.
            for z in product(range(3), repeat=n):
                q = np.bincount(z, minlength=3)/n
                mass = prod(p[i] for i in z)
                empirical += mass*gram4(r, q)
                dev += mass*abs(q-p).sum()
                marginals += 1
            close(empirical, empirical_law(n, r, p))
            le(abs(empirical-th), 6/n)
            le(dev, sqrt(3/n))
            traces += 1
        for n in (8, 64, 512):
            le(abs(empirical_law(n, r, p)-th), 6/n)
            traces += 1
    return traces, marginals


def counterexamples():
    mixed = full = retained = half = missing = signal = 0
    for n in range(2, 8):
        for size in range(n+1):
            # Mutually distinct planted labels. Compare every pure cycle and all permutations.
            g = np.arange(n) < size
            m = 11
            mat = np.where((g[:, None] != g[None, :]) | np.eye(n, dtype=bool), 1, F(1, m**4))
            s = np.log(np.asarray(mat, float))
            r = len(eligible(s, .7)[0])
            assert r == max(size, n-size)
            mass = permanent(mat)
            a = min(size, n-size)
            assert mass >= factorial(a)**2
            ll = log(factorial(n)/mass)
            le(ll, n*log(2)+abs(2*size-n)*log(n))
            full += factorial(n)
            mixed += 1
            for discard in (.1, .4, .5):
                u = 0.
                for sel in subsets(n):
                    t = len(sel)
                    u += ((1-discard)**t*discard**(n-t)*factorial(t)/
                          float(permanent(mat[np.ix_(sel, sel)])))
                le(log(factorial(n))-log(u),
                   -n*log(1-discard)+(n-r)*(log(n)+log((1-discard)/discard))
                   +log1p((factorial(n)-1)*exp(-1.4)))
                retained += 1
    for a in (2, 3, 4, 6, 8):
        for mode in (0, 1):
            n = a*a if mode else 2*a
            groups = np.arange(n)//a
            same = groups[:, None] == groups[None, :]
            F0 = (np.where(same, n**2, n**-2) if mode else np.where(same, a**-4, 1.))
            np.fill_diagonal(F0, 1.)
            gamma = 1/n if mode else a**-32
            p = (1-gamma)*np.eye(n)/n+gamma/n**2
            for theta in (.17, .25, .42):
                B = (p/(F0**(1/(2*theta)))).T@(F0**(1/(2*theta)))
                val = np.linalg.eigvals(B)
                lam = np.abs(val).max()
                close(B.sum(1), lam)
                if mode:
                    le((1-gamma)*(a-1)*n**(1/theta-1), lam)
                else:
                    le(lam, 1+gamma*a**(2/theta))
                half += 1
            for t in (0., .1, 2., 11.):
                v = np.exp(t*np.sin(np.arange(n)))
                rv = F0*v/(F0*v).mean(axis=1)[:, None]
                direct = np.log(rv).clip(0, 10)
                if mode:
                    for g in range(a):
                        assert np.count_nonzero(np.diag(direct)[groups == g]) <= 1
                    le(np.sum(p*direct)/10, 1/a+gamma)
                    missing += 1
                baseline = np.log(v/v.mean()).clip(0)
                le(np.mean(baseline), 1/np.e)
                signal += 1
    return mixed, full, retained, half, missing, signal


def physical():
    wraps = quadratic = signs = limits = mass = 0
    x = np.arange(144)/144
    for s in (.003, .01, .07, .22):
        lifts = x[:, None]+np.arange(-18, 19)
        P = np.exp(-lifts*lifts/(4*s)).sum(axis=1)/sqrt(4*pi*s)
        assert min(P) > 0
        for mode in range(-8, 9):
            close(np.mean(P*np.exp(-2j*pi*mode*x)), exp(-4*pi*pi*s*mode**2))
            wraps += 1
    x, weights = np.polynomial.hermite.hermgauss(112)
    x, weights = x*sqrt(2), weights/sqrt(pi)
    Y, Z = np.meshgrid(x, x)
    w = np.outer(weights, weights)
    for r in (-.94, -.72, -.5, -.43, -.22, .0, .27, .43, .5, .75, .92):
        prec = 2-1/np.array([1+r, 1-r])
        close(np.prod(prec), (1-4*r*r)/(1-r*r))
        I = -.5*log(1-r*r)
        # Expectations use two independent standard normals then set C=r A+sqrt(1-r²) Z.
        C, A = r*Y+sqrt(1-r**2)*Z, Y
        log_ratio = I+(C*C-Z*Z)/2
        close((w*log_ratio).sum(), I)
        for b, t in product((.1, .8, 2., 6., 30.), (-.8, .3, 1.)):
            read = (w*(t*A*C-.5*t*t*A*A).clip(0, b)).sum()
            le(read, I+log(2))
            signs += 1
        if abs(r) < .5:
            coeff = sqrt(1-r*r)*prod(weights@np.exp(x*x*(1-u)/2) for u in prec)
            close(coeff, (1-r*r)/sqrt(1-4*r*r))
            close(coeff**6, ((1-r*r)/sqrt(1-4*r*r))**6)
        else:
            assert prec.min() <= 0
        quadratic += 1
    for Y in (1., 4., 16.):
        for factor in (1, 2, 4, 16, 64, 256, 1024):
            a = Y/2**18
            e = 2*Y/a*asinh(sin(pi*a/(Y*factor)))
            close(e, 2*pi/factor)
            if factor > 1:
                assert e < pi+1.e-10
            limits += 1
        prev = 0.
        for scale in range(4, 14):
            n = 2**scale
            a = Y/n
            k = np.array([2*pi/n, pi/2])[:, None]
            u = np.arange(n)*k
            close(np.sin(u)**2+np.cos(u)**2, 1)
            close(8*sin(pi/4)**2, 4.)
            assert 4*sin(pi/n)**2 < 1/log(n)
            false_squared_mass = 1/(a*a*log(n))
            assert prev < false_squared_mass
            prev = false_squared_mass
            assert 1.25/2**(scale+1) == (1.25/2**scale)/2
            mass += 1
    return wraps, quadratic, signs, limits, mass


def rectangle(u, v):
    # Spin-strip test. Time extent two, arbitrary horizontal length.
    a = np.eye(2, dtype=object)
    for i in range(len(u)-1):
        b = np.empty((2, 2), dtype=object)
        for x, y in product(range(2), repeat=2):
            b[x, y] = (2**((u[i] == u[i+1])+(v[i] == v[i+1]))
                       *4**(x == y)*3**((u[i] == x)+(v[i] == x)
                                        +(u[i+1] == y)+(v[i+1] == y)))
        a = a@b
    return a


def unequal_arms():
    states = tuple(product(range(2), repeat=2))
    X = np.array([[4**((a == c)+(b == d))*9**((a == b)+(c == d))
                   for c, d in states] for a, b in states], dtype=object)
    rows = stitched = inequalities = powers = 0
    for l, z in ((1, 2), (1, 3), (2, 1), (2, 3), (3, 1), (3, 2)):
        # Two different arms. Time slices have l+1 and z-1 visible and unobserved sites.
        T = l+z
        floor = list(product(range(2), repeat=l+1))
        gap = list(product(range(2), repeat=z-1))
        G = np.linalg.matrix_power(X, z)
        D = 2**38
        j, Ls = {}, {}
        for u in floor:
            k = rectangle(u, u)
            j[u], Ls[u] = 0, 0
            for a, c in states:
                i, t = 2*u[0]+a, 2*u[-1]+c
                val = F(isqrt(G[i, i]*G[t, t]*D**2)+1, D)
                j[u] += k[a, c]*val
                Ls[u] += k[a, c]*G[t, i]
            assert Ls[u] <= j[u]
        assert sum(j.values()) <= np.trace(G)*np.trace(np.linalg.matrix_power(X, l))
        assert sum(Ls.values()) == np.trace(np.linalg.matrix_power(X, T))
        Z = 0
        for u, v in product(floor, repeat=2):
            inside = rectangle(u, v)
            mats = []
            outside = np.zeros((2, 2), dtype=object)
            for a, c in product(gap, repeat=2):
                ret = rectangle((u[-1],)+a+(u[0],), (v[-1],)+c+(v[0],))
                x = inside@ret
                z0 = np.trace(x)
                assert z0 == np.trace(rectangle(u+a+(u[0],), v+c+(v[0],)))
                mats.append((x, z0))
                outside += ret*z0
                Z += z0**2
                rows += 1
            Z_w = np.trace(inside@outside)
            for n in (2, 3, 4):
                closed = np.trace(np.linalg.matrix_power(inside@outside, n))
                assert closed**2 <= (j[u]*j[v]*Ls[u]*Ls[v])**n
                inequalities += 1
                if n <= 2 or z <= 2:
                    value = 0
                    for seq in product(mats, repeat=n):
                        x = np.eye(2, dtype=object)
                        for b, w in seq:
                            x = x@b*w
                        value += np.trace(x)
                        stitched += 1
                    assert closed == value
            # At exponents beyond 1/2, the reference is now the exponent-one kernel.
            p = np.asarray(inside*outside.T, float)/float(Z_w)
            m = np.asarray(inside, float)
            nu = p.sum(0)
            B = ((p/m).T@m)/nu[:, None]*nu
            lam = np.max(np.abs(np.linalg.eigvals(B)))
            le(lam, sqrt(float(j[u]*j[v]*Ls[u]*Ls[v]))/Z_w)
            eig, vec = np.linalg.eig(B)
            x0 = np.abs(vec[:, np.argmax(abs(eig))].real)
            ii, jj = map(np.ravel, np.indices((2, 2)))
            for theta in (.15, .6, .85, .995):
                K = (m[np.ix_(ii, jj)]/m[ii, jj][:, None]
                     *x0[jj][None, :]/x0[jj][:, None])**theta
                close(p.ravel()@(K**(1/theta))@p.ravel(), lam)
                powers += 1
        wall = list(product(range(2), repeat=T))
        transfer = np.array([[2**sum(a == b for y in (u, v) for a, b in zip(y, y[1:]+y[:1]))
                              *9**sum(a == b for a, b in zip(u, v))
                              for v in wall] for u in wall], dtype=object)
        assert Z == np.trace(np.linalg.matrix_power(transfer, 4))
    return rows, stitched, inequalities, powers


def endpoint():
    counts = loops = tested = capacities = 0
    for m in (2, 3, 4, 6, 9, 12):
        n = m*m
        i = np.arange(n)
        a, b = i//m, i % m
        rel = b[:, None] == a[None, :]
        P = rel/m
        U = np.full((n, n), 1/n)
        J = np.where(rel, m, m**-4)
        np.fill_diagonal(J, 1.)
        gamma = m**-8
        p = (1-gamma)*np.eye(n)/n+gamma/n**2
        B = (p/J).T@J
        close(B, (1-gamma)*J/n+gamma/n**2*((1/J).T@J))
        close(P@P, U)
        le(B, P+np.eye(n)/n+2*m**-3*U)
        for r in range(2, 7):
            val = np.trace(np.linalg.matrix_power(B, r))
            le(val, (1+1/n+2*m**-3)**r+n**(1-r))
            le((1-gamma)**r*(1-r/m), val)
            counts += 1
            if m < 5:
                keep = 0
                for digits in product(range(m), repeat=r):
                    valid = all(not (digits[k-2] == digits[k-1] == digits[k]) for k in range(r))
                    keep += int(valid)
                    loops += 1
                clean = P.copy()
                np.fill_diagonal(clean, 0.)
                close(np.trace(np.linalg.matrix_power(clean, r)), keep/(m**r))
                le(1-r/m, keep/(m**r))
        for v in (m**(-a/m), np.ones(n), np.exp(np.sin(i)), np.exp(3*np.cos(i))):
            R = (J*v)/(J*v).mean(axis=1)[:, None]
            z = v.reshape((m, m)).mean(axis=1)
            le(np.diag(R)[a != b], (v/z[b])[a != b])
            for D in (.1, 1., 5., 10.):
                lhs = np.log(np.diag(R)).clip(0, D)
                rhs = np.log(v/z[a]).clip(0)+D*(z[a] > z[b])
                le(lhs[a != b], rhs[a != b])
                le(np.sum(p*np.log(R).clip(0, D))/D, 1/(np.e*D)+.5+1/m+gamma)
                tested += 1
        tilt = m**(-a/m)
        le(((J*tilt).mean(axis=1))[a != b],
           (m**(-b/m)+tilt/n+m**-4)[a != b])
        for theta in (.25, .5, .75, .95):
            rowmean = (J**theta).mean(axis=1)
            le(rowmean, 1/n+m**(theta-1)+m**(-4*theta))
            capacities += 1
    return counts, loops, tested, capacities


def product_cover(rng):
    # Exact overlap and exchangeability bounds, with completely unrelated marginals.
    F0 = np.array([[7, 2, 5], [4, 9, 1], [1, 4, 8]], dtype=object)
    points = list(product(range(3), repeat=2))
    good = {}
    for a in (1, 2, 3):
        seq = list(product(range(9), repeat=a))
        valid = []
        for z in seq:
            M = F0[np.ix_(*map(list, zip(*(points[i] for i in z))))]
            values = list(permutations_with_weights(M).values())
            valid.append(all(v < values[0] for v in values[1:]))
        good[a] = [z for z, ok in zip(seq, valid) if ok]
        assert good[a]
    accepted = exchange = estimates = bounds = 0
    for _ in range(18):
        w0 = integer_matrix(rng, 3)*F0
        p = np.vectorize(F, otypes=[object])(w0, w0.sum())
        nu = p.sum(axis=0)
        t0 = rng.integers(1, 15, size=3).tolist()
        masses = list(map(lambda t: F(t, 15), t0))
        products = []
        for j, t in enumerate(masses):
            g = integer_matrix(rng, 3)
            a = np.array([F(x, sum(g[:, 0])) for x in g[:, 0]])
            b = np.array([F(x, sum(g[0])) for x in g[0]])
            products.append((a, b, t*np.outer(a, b)))
        s = sum(k for _, _, k in products)
        overlap = np.minimum(p, s)
        retained = [overlap*k/s for _, _, k in products]
        assert np.all(sum(retained) == overlap)
        assert 1-overlap.sum() == np.maximum(0, p-s).sum()
        for t, r in zip(masses, retained):
            for a in good:
                mass = sum(prod(r.ravel()[i] for i in z) for z in good[a])
                assert mass*factorial(a) <= t**a
                accepted += sum(1 for _ in good[a])
                exchange += 1
        for ratio in (F(1), F(4, 3), F(3, 2), F(2)):
            score = F0/(F0@nu)[:, None]
            event = score > ratio
            for (a, b, _), r, t in zip(products, retained, masses):
                h = a@event
                assert h@nu <= 1/ratio
                assert r[event].sum()**2 <= t*(h@nu)
                estimates += 1
            assert overlap[event].sum()**2 <= len(masses)*sum(masses)/ratio
            assert p[event].sum() <= overlap[event].sum()+1-overlap.sum()
        for j in (2, 3, 4, 5):
            s0 = rng.normal(0, 1, (j, j))
            e = .1
            d = .23
            f = s0+rng.normal(size=j)[:, None]+rng.normal(size=j)
            f += rng.uniform(-e, e, (j, j))
            dropped = rng.integers(0, j)
            f[dropped, :] += 1.e5*rng.normal(size=j)
            f[:, dropped] += 1.e5*rng.normal(size=j)
            exact = len(eligible(s0, d)[0])
            assert len(eligible(f, d+2*e)[0])-1 <= exact <= len(eligible(f, d-2*e)[0])+1
            bounds += 1
    return exchange, accepted, estimates, bounds


if __name__ == "__main__":
    assert sys.argv[1:] in ([], ["--lean"])
    rng = np.random.default_rng(2101226)
    print("DS tags and links", *document())
    print("DS6, BA22 bridge comparisons, ratios, steps, anchors, twins", *bridges())
    print("DS7--8,19--20 batches, weights, scores, auxiliary tests, resamples", *population())
    print("DS9,13--15 tables, posteriors, subsets, exteriors, different goals", *posterior(rng))
    print("DS12a--e submeasures, unique outcomes, score tests, perturbed batches",
          *product_cover(np.random.default_rng(2101229)))
    print("DS9 explicit 3 by 3 normalization, full and row numerators", *different_losses())
    print("DS10--11,16--18 batches, scalings, partial, permutations, mixed", *assignments(rng))
    print("DS22--30 Perron, fourth traces, refinements, cuts, projections, overlap",
          *reverse(np.random.default_rng(2101227)))
    print("DS28--30 positive check, size, blocks, B, bound, score", *separated())
    print("DS26 occupancy and exhaustive samples", *concentration(np.random.default_rng(2101228)))
    print("DS21,32--33 splits, permutations, mixtures, eigenvalues, tails, flat",
          *counterexamples())
    print("DS31a--c unequal rows, sewn paths, bounds, powers", *unequal_arms())
    print("DS33a--b endpoint traces, words, upper scores, subunit powers", *endpoint())
    print("DS34--35 angles, roots, scores, two limits, false masses", *physical())
    if "--lean" in sys.argv:
        lean()
