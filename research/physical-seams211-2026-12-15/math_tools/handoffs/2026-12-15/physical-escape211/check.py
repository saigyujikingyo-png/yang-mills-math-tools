"""Independent finite audits of DA. Read only the local Lean cache and linked notes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import asinh, cosh, exp, isclose, isqrt, log, pi, prod, sin, sinh, sqrt
import os
from pathlib import Path
import random
import re
import subprocess
import sys

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
rng = random.Random(2114601)
count = Counter()


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any(p.parents[3].name == "mathlib" for p in libs)
    src = HERE / "Audit.lean"
    proc = subprocess.run(
        ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", str(src)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))), text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    text = src.read_text()
    names = re.findall(r"^theorem (\w+)", text, re.M)
    prints = re.findall(r"^#print axioms (\w+)", text, re.M)
    deps = re.findall(r"'Escape211\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    deps.extend((n, "") for n in re.findall(
        r"'Escape211\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(deps) == len(set(names)) == 51
    assert sorted(n for n, _ in deps) == sorted(names) == sorted(prints)
    assert not re.search(r"\b(?:sorry|admit|axiom)\b", text)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in deps)
    print("Lean declarations and axiom lists", len(names))


def document():
    doc = (HERE / "README.md").read_text()
    eqs = re.findall(r"\\tag\{DA(\d+[a-e]?)\}", doc)
    assert eqs == ([str(i) for i in range(1,21)] + ['20a','20b','20c','20d','20e'] +
                   [str(i) for i in range(21,26)] + ["25a"] + [str(i) for i in range(26,45)])
    for a, b in ((r'\[', r'\]'), (r'\(', r'\)'), (r'\begin{split}', r'\end{split}'), ('{', '}')):
        assert doc.count(a) == doc.count(b), (a, b, doc.count(a), doc.count(b))
    links = set(re.findall(r'\]\(([^)]+)\)', doc))
    assert all((HERE / p).is_file() for p in links)
    assert "../physical-escape211/README.md" in (
        HERE.parent / "physical-seams211/INPUT.md").read_text()
    assert doc.count(r"\[") == len(eqs)
    count["equations"] = len(eqs)
    count["links"] = len(links)


def close(x, y, tol=3.e-10):
    assert np.allclose(x, y, atol=tol, rtol=tol), (x, y)


def le(x, y):
    assert np.all(x <= y + 3.e-10*(1+abs(y))), (x, y)


def scalar():
    for n in (2, 3, 4, 6, 24, 120):
        for _ in range(100):
            b = [rng.randint(0, 10) for i in range(n)]
            r = [rng.randint(0, 10) for i in range(n)]
            b[rng.randrange(n)] += (sum(b)+1)*rng.randint(1, 3)
            r[rng.randrange(n)] += (sum(r)+1)*rng.randint(1, 3)
            B, R = sum(b), sum(r)
            direct = sum(x*y for x, y in zip(b, r))
            saved = sum(max(2*x-B, 0)*max(2*y-R, 0) for x, y in zip(b, r))
            spread = B*B-sum(x*x for x in b)
            assert saved >= max(0, 2*direct-B*R)
            assert 2*sum(x*y*(B-x) for x, y in zip(b, r)) <= spread*R
            for a in range(5, 11):
                assert B*sum(x*(10*y-a*R)**2 for x, y in zip(b, r)) >= (a-5)**2*spread*R*R
                count["DA2"] += 1
            count["DA3"] += 1


def make_chain(k, steps, boost):
    chain = []
    for i in range(steps):
        chain.append(np.array([[rng.randint(1, 5)+int(a == b)*boost
                                for b in range(k)] for a in range(k)], dtype=object))
    return chain


def intervals(chain):
    ret = {}
    for i in range(len(chain)):
        v = np.eye(chain[i].shape[0], dtype=object)
        for j in range(i+1, len(chain)+1):
            v = v @ chain[j-1]
            ret[i, j] = v
    return ret


def weights(m, x, y, pi):
    return prod(m[a, y[j]] for a, j in zip(x, pi))


def adaptive(n, k, steps, boost):
    # Reveal the middle of an arbitrary live interval, using only the visible data.
    chain = make_chain(k, steps, boost)
    tabs = intervals(chain)
    perms = list(permutations(range(n)))
    points = list(product(range(k), repeat=n))
    start = tuple(j % k for j in range(n))
    end = start

    @lru_cache(None)
    def direct(i, j, x, y):
        return weights(tabs[i, j], x, y, perms[0])

    @lru_cache(None)
    def odds(i, j, x, y):
        a = direct(i, j, x, y)
        return F(sum(weights(tabs[i, j], x, y, p) for p in perms[1:]), a)

    def level(active, paid):
        return 1-paid*prod(max(0, 1-odds(*e)) for e in active)

    hist = Counter()

    def recurse(active, paid, cum, peak, seed):
        level0 = level(active, paid)
        peak = max(peak, level0)
        if not active:
            hist[peak] += cum
            count["adaptive_leaves"] += 1
            return
        i, j, x, y = active[seed % len(active)]
        keep = [v for v in active if v != (i, j, x, y)]
        z = direct(i, j, x, y)
        if j == i+1:
            # End and archive a test, possibly weaker than the maximum.
            test = min(1, odds(i, j, x, y))*F(1+seed%3, 3)
            assert level(keep, paid*(1-test)) <= level0
            recurse(keep, paid*(1-test), cum, peak, seed+7+x[0])
            return
        u = i+1+seed % (j-i-1)
        total = value = 0
        for a in points:
            left, right = (i, u, x, a), (u, j, a, y)
            b = direct(*left)*direct(*right)
            total += b
            nxt = keep + [left, right]
            value += b*level(nxt, paid)
            recurse(nxt, paid, cum*F(b, z), peak, seed+3*sum(a)+a[-1]+u)
        assert total == z and value <= level0*z
        count["adaptive_split"] += 1

    root = (0, steps, start, end)
    recurse([root], F(1), F(1), F(0), boost)
    tail = 0
    for t in sorted(hist, reverse=True):
        tail += hist[t]
        assert t*tail <= min(1, odds(*root))
        count["adaptive_max"] += 1
    assert tail == 1


def single_paths(chain, a, b):
    n = len(chain)
    for x in product(*(range(e.shape[1]) for e in chain[:-1])):
        word = (a,) + x + (b,)
        yield word, prod(e[word[i], word[i+1]] for i, e in enumerate(chain))


def decode(k, n, boost):
    chain = make_chain(k, n, boost)
    mats = intervals(chain)
    m = mats[0, n]
    A = m[0, 0]*m[1, 1]
    B = m[0, 1]*m[1, 0]
    assert B < A
    pos = sorted(mats)
    def label(i, z):
        if i == n:
            return z
        a = mats[i, n]
        return int(a[z, 1]**2*m[0, 0]*m[1, 0] >= a[z, 0]**2*m[0, 1]*m[1, 1])

    def fwd(x):
        return tuple(label(i, z) for i, z in enumerate(x))

    allw = [[list(single_paths(chain, a, b)) for b in range(2)] for a in range(2)]
    shifts = []
    for i in (0, 1):
        masses = Counter()
        for x, w in allw[i][1-i]:
            seq = fwd(x)
            step = seq.index(1-i)
            masses["first", step] += w
            if all(v == 1-i for v in seq[step:]):
                masses["single", step] += w
            count["cross_decoder"] += 1
        shifts.append(masses)
    on_g = 0
    numer = Counter()
    raw = Counter()
    tails = Counter()
    for (x, w), (y, u) in product(allw[0][0], allw[1][1]):
        g = sum(fwd(x)) == 0 and sum(fwd(y)) == n+1
        on_g += w*u*g
        root_sum = 0
        for i, j in pos:
            h = mats[i, j]
            odds = F(h[x[i], y[j]]*h[y[i], x[j]], h[x[i], x[j]]*h[y[i], y[j]])
            raw[i, j] += w*u*odds
            if g:
                numer[i, j] += w*u*odds
            if i+1 == j:
                root_sum += sqrt(odds)
            count["ordered_interval"] += 1
        for t in (0.1, 0.5, 1, 3, 10):
            if root_sum >= t:
                tails[t] += w*u
    assert (A-on_g)**2 <= 4*A*B
    assert all(tail/A <= (2+1/t)*sqrt(B/A) for t, tail in tails.items())
    root = 0
    for i, j in pos:
        assert raw[i, j] == B
        upper = prod(sum(q["first", s] for s in range(i+1, j+1)) for q in shifts)
        assert numer[i, j] <= upper
        if j == i+1:
            assert numer[i, j] == prod(q["single", j] for q in shifts)
            root += sqrt(numer[i, j])
            count["decoder_identity"] += 1
    le(root, sqrt(B))
    # All intervals with a fractional cover, including the longest and all crossings.
    z = {a: rng.randint(1, 8) for a in pos}
    cap = max(sum(v for (i, j), v in z.items() if i < h <= j) for h in range(1, n+1))
    le(sum(z[a]*sqrt(numer[a]) for a in pos), cap*sqrt(B))
    count["decoder_chain"] += 1


def reverse(n, width, steps, boost):
    # Exact bridge resampling and reverse accounting for a cycle.
    chain = make_chain(width, steps, boost)
    mats = intervals(chain)
    pos = list(mats)
    left = tuple(range(n))
    right = tuple((i+1) % n for i in left)
    def turn(x):
        return x[1:]+x[:1]
    def turnback(x):
        return x[-1:]+x[:-1]
    def all_paths(end):
        for inside in product(list(product(range(width), repeat=n)), repeat=steps-1):
            path = (left,) + inside + (end,)
            yield path, prod(weights(m, path[j], path[j+1], left)
                             for j, m in enumerate(chain))
    def ratio(path, span, change):
        i, j = span
        m = mats[span]
        return F(weights(m, path[i], change(path[j]), left), weights(m, path[i], path[j], left))
    def key(path, span, forward):
        i, j = span
        return span, path[:i+1], tuple(turn(a) if forward else a for a in path[j:])

    threshold = F(1, 3)
    ftotal, fsel, btotal, bcheck = Counter(), Counter(), Counter(), Counter()
    target = 0
    for x, w in all_paths(left):
        odds = [ratio(x, span, turn) for span in pos]
        # A choice that also depends on the hidden interiors.
        eligible = [a for a, r in zip(pos, odds) if r >= threshold]
        choice = eligible[sum(map(sum, x)) % len(eligible)] if eligible else None
        for span in pos:
            a = key(x, span, True)
            ftotal[a] += w
            if span == choice:
                fsel[a] += w
        count["reverse_direct"] += 1
    back, backcount, bsum = F(0), F(0), 0
    arr = []
    for y, w in all_paths(right):
        odds = [ratio(y, span, turnback) for span in pos]
        a0 = [r for r in odds if r*threshold <= 1]
        h = 1/max(F(1), sum(a0))
        gain = 0
        for span, r in zip(pos, odds):
            a = key(y, span, False)
            btotal[a] += w
            bcheck[a] += w*h
            gain += r*F(fsel[a], ftotal[a])
        assert h*gain <= 1
        back += w*h*gain
        backcount += w*gain*(len(a0) <= 2)
        bsum += w
        count["reverse_cross"] += 1
    assert bsum == weights(mats[0, steps], left, right, left)
    target = sum(fsel[a] * F(bcheck[a], btotal[a]) for a in ftotal)
    assert target == back <= bsum and backcount*threshold <= 2*bsum
    count["reverse_orbits"] += len(ftotal)


def cycles(n):
    for a in range(2, n+1):
        for group in combinations(range(n), a):
            for tail in permutations(group[1:]):
                yield (group[0],)+tail


def graph_test():
    for n in (2, 3, 4, 5, 6):
        forest = list(cycles(n))
        for seed in range(18):
            mat = np.array([[rng.randint(1, 12)+(i == j)*(seed % 6)**2
                             for j in range(n)] for i in range(n)], dtype=object)
            den = prod(mat[i, i] for i in range(n))
            allmass = sum(weights(mat, range(n), range(n), p) for p in permutations(range(n)))
            L = {c: F(prod(mat[i, j] for i, j in zip(c, c[1:]+c[:1])),
                      prod(mat[i, i] for i in c)) for c in forest}
            assert sum(L.values()) <= F(allmass-den, den)
            active = {c for c in forest if L[c]*2**len(c) >= 1}
            pairs = sum(len(c) == 2 for c in active)
            independent = max(len(g) for k in range(n+1) for g in combinations(range(n), k)
                              if all(not set(c).issubset(g) for c in active))
            caps = [F(1)]*n
            spent = 0
            for c in sorted(active):
                v = min(caps[i] for i in c)*F(rng.randint(1, 5), 5)
                spent += v
                for i in c:
                    caps[i] -= v
            assert independent+spent <= n
            assert independent*(independent-1) <= n*(n-1)-2*pairs
            count["cycle_terms"] += len(forest)
            count["hypergraphs"] += 1


def joint_graph(boost):
    # Full enumeration of one actual split for n=3. Positions may repeat.
    tabs = make_chain(3, 2, boost)
    M = tabs[0] @ tabs[1]
    words = list(product(range(3), repeat=3))
    perms = list(permutations(range(3)))
    supp = [sum(1 << i for i in range(3) if i != p[i]) for p in perms]
    masks = sorted(range(1, 8), key=lambda i: (-i.bit_count(), i))
    def maximal(bad):
        return next(k for k in masks if all(k & a != a for a in bad))
    def read(m, x, y):
        w = [weights(m, x, y, p) for p in perms]
        bad = {a for a, t in zip(supp, w) if a and t*2**a.bit_count() >= w[0]}
        return w, bad
    for x, y in product(words, repeat=2):
        base, orig = read(M, x, y)
        chosen = maximal(orig)
        total = 0
        losses = Counter()
        for z in words:
            left, b1 = read(tabs[0], x, z)
            right, b2 = read(tabs[1], z, y)
            w = left[0]*right[0]
            bad = orig | b1 | b2
            keep = maximal(bad)
            assert keep.bit_count() <= chosen.bit_count()
            for group in masks:
                if any(group & a == a for a in bad):
                    losses[group] += w
            total += w
            count["joint_graphs"] += 1
        assert total == base[0]
        for group in masks:
            d = sum(t for a, t in zip(supp, base) if a and group & a == a)
            assert losses[group] <= 2**group.bit_count()*d
            count["conditional_sets"] += 1


def hybrid_test(n, boost):
    # Fixed count three. The second cut sees the ordered prefix of every copy.
    chain = make_chain(n, 4, boost)
    mats = intervals(chain)
    m = mats[0, 4]
    direct, crossed = [], []
    tau = {}
    pass_row = {}
    first_mass = Counter()
    past_mass = Counter()
    base = tuple(range(n))
    pi = base[1:]+base[:1]
    def label(i, j, x):
        if j == 4:
            return x == pi[i]
        a, b = i, pi[i]
        h = mats[j, 4]
        return h[x, b]**2*m[a, a]*m[b, a] >= h[x, a]**2*m[a, b]*m[b, b]

    for i in base:
        direct.append(list(single_paths(chain, i, i)))
        crossed.append(list(single_paths(chain, i, pi[i])))
        for x, w in direct[i]:
            pass_row[i, x] = all(not label(i, j, x[j]) and label((i-1) % n, j, x[j])
                                 for j in range(5))
            for j in range(4):
                past_mass[i, x[:j+1]] += w
        for x, w in crossed[i]:
            tau[i, x] = next(j for j in range(5) if label(i, j, x[j]))
            for u, v in mats:
                if u < tau[i, x] <= v:
                    first_mass[i, x[:u+1], v] += w
    total = weights(m, base, base, base)
    allcross = weights(m, base, base, pi)
    good_mass, score = 0, 0
    changed = Counter()
    actual = Counter()
    past = Counter()
    hset = set()
    for row in product(*direct):
        paths = tuple(a for a, _ in row)
        w = prod(b for _, b in row)
        g = all(pass_row[i, paths[i]] for i in base)
        good_mass += w*g
        h = 2 + sum((2*j+1)*x[1] for j, x in enumerate(paths)) % 2
        hset.add(h)
        costs = []
        for slot, (u, v) in enumerate(((0, 1), (1, h), (h, 4))):
            key = (tuple(x[:u+1] for x in paths), v)
            x0 = tuple(x[u] for x in paths)
            x1 = tuple(x[v] for x in paths)
            a = mats[u, v]
            r = F(weights(a, x0, x1, pi), weights(a, x0, x1, base))
            costs.append(-log(float(r)))
            changed[slot] += w*r
            past[key] += w
            if g:
                actual[key] += w*r
                score += w*float(r)**(1/n)
            count["adaptive_cuts"] += 1
        terms = [exp(-c/n) for c in costs]
        gamma = [x/sum(terms) for x in terms]
        val = sum(g*(c+n*log(g)) for c, g in zip(costs, gamma))
        assert isclose(val, -n*log(sum(terms)), abs_tol=1.e-10)
        assert val <= sum(costs)/len(costs)-n*log(len(costs))+1.e-10
        count["adaptive_cycle"] += 1
    assert hset == {2, 3} and good_mass > 0
    assert all(changed[slot] == allcross for slot in range(3))
    le(score/total, (allcross/total)**(1/n))
    hybrid = Counter()
    for (prefix, v), w in past.items():
        prefix_p = [past_mass[i, prefix[i]] for i in base]
        first_q = [first_mass[i, prefix[i], v] for i in base]
        assert w == prod(prefix_p)
        assert actual[prefix, v] <= prod(first_q)
        for i in base:
            hybrid[i] += first_q[i]*prod(prefix_p[j] for j in base if j != i)
        count["changed_prefix"] += 1
    for i in base:
        assert hybrid[i] == m[i, pi[i]]*prod(m[j, j] for j in base if j != i)
        count["mixed_laws"] += 1


def exponent_budget(k, n, scale, tilt):
    # One-copy path law proportional to the chain times a nonseparable exterior.
    tables = [np.eye(k)*(scale+rng.random()) for i in range(n)]
    chain = [np.exp(a) for a in tables]
    m = intervals(chain)[0, n].astype(float)
    x = np.array(list(product(range(k), repeat=n+1)))
    ext = np.array([[rng.uniform(0.05, 1)+(i == j)*tilt for j in range(k)] for i in range(k)])
    law = np.asarray([prod(mat[w[i], w[i+1]] for i, mat in enumerate(chain))*ext[w[0], w[-1]]
                      for w in x])
    law /= law.sum()
    true = np.outer(law, law)
    a, c = x[:, 0], x[:, -1]
    nu = np.bincount(c, weights=law)
    theta = 0.4
    factors = np.array([rng.uniform(0.7, 1.2) for i in range(k)])
    s = m**theta*factors[None, :]
    R = s / (s @ nu)[:, None]
    scores = np.log(R[a[:, None], c[None, :]])
    p = m[a[:, None], c[None, :]]
    diag = p.diagonal()
    D = p*p.T/np.outer(diag, diag)
    q = np.ones_like(D, dtype=bool)
    q &= D < 1
    # With a diagonal skeleton we test both martingale classifiers at every cut.
    tabs = intervals(chain)
    level = (p/diag[:, None])/(p.T/diag[None, :])
    for i in range(1, n):
        t = tabs[i, n].astype(float)
        s0 = t[x[:, i, None], c[None, :]]
        v = s0/s0.diagonal()[:, None]
        q &= (v**2 < level) & ((1/v.T)**2 >= level)
    pair = (a[:, None] != a[None, :]) & (c[:, None] != c[None, :])
    q &= pair
    K = (true*np.sqrt(D)).sum()
    neg = []
    tilde = []
    root = np.zeros_like(D)
    for j, cost in enumerate(tables):
        ab = cost[x[:, j, None], x[:, j+1][None, :]]
        y = ab.diagonal()
        delta = y[:, None]+y[None, :]-ab-ab.T
        u = sqrt(cost[0, 0])/2*(np.eye(k)[x[:, j]]+np.eye(k)[x[:, j+1]])
        squared = ((u[:, None, :]-u[None, :, :])**2).sum(axis=2)
        le(delta, squared)
        var2 = 2*((law[:, None]*u**2).sum()-((law @ u)**2).sum())
        close((true*squared).sum(), var2)
        tilde.append(var2)
        anti = sqrt(cost[0, 0])*(np.eye(k)[x[:, j]]-np.eye(k)[x[:, j+1]])
        gap = ((law[:, None]*anti**2).sum()-((law @ anti)**2).sum())/2
        close(var2-(true*delta).sum(), gap)
        neg.append((true*delta).sum())
        root += np.exp(-delta/2)
        le((true*np.exp(-delta/2)).sum(), K)
        close((true*np.exp(-delta)).sum(), (true*D).sum())
        count["budget_pairs"] += D.size
    for t in (0.05, 0.15, 0.29):
        B = scores.diagonal() > 2*t
        alpha = law[B].sum()
        cutoff = exp(-t/theta)
        mask = B[:, None] & B[None, :] & (scores <= t) & (scores.T <= t)
        le(D[mask], cutoff**2)
        W = true*(mask & q)
        if alpha == 0:
            assert not W.any()
            count["zero_mask"] += 1
            continue
        mass = W.sum()
        le(alpha*alpha-2*exp(-t)-2*cutoff, mass)
        le(alpha-sqrt(2*exp(-t))-2*cutoff, mass/alpha)
        le((W*root).sum(), cutoff*alpha*alpha)
        if mass >= 0.1:
            le(mass*np.exp(-np.array(neg)/(2*mass)).sum(), exp(K/mass)*cutoff)
            mass2 = mass/alpha
            le(mass2*np.exp(-np.array(tilde)/(2*mass2)).sum(), cutoff)
            count["budget_bounds"] += 1
            count["strict_budgets"] += bool((W*root).sum() < 0.8*cutoff*alpha*alpha)


def quat_mul(a, b):
    x, y, z, w = a
    r, s, t, u = b
    v = (x*r-y*s-z*t-w*u, x*s+y*r+z*u-w*t, x*t+z*r+w*s-y*u, x*u+w*r+y*t-z*s)
    assert not any(e % 2 for e in v)
    return tuple(e//2 for e in v)


def conj(a):
    return (a[0], -a[1], -a[2], -a[3])


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x-y for x, y in zip(a, b))


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def tetrahedral():
    elems = set(product((-1, 1), repeat=4))
    for i in range(4):
        for e in (-2, 2):
            elems.add(tuple(e*int(i == j) for j in range(4)))
    assert len(elems) == 24 and all(quat_mul(a, b) in elems for a in elems for b in elems)
    return sorted(elems)


def face_table(group, left, right):
    # One column, height two, common horizontal bases.
    base = [rng.choice(group) for _ in range(2)]
    mid = [rng.choice(group) for _ in range(2)]
    table = {}
    words = {}
    for a, u, c in product(range(4), range(2), range(4)):
        H = [base[0], mid[u], base[1]]
        angles = []
        for j in (0, 1):
            # Trace of H_j V_R H_{j+1}^{-1} V_L^{-1}.
            V = left[j][(a >> j) & 1]
            B = right[j][(c >> j) & 1]
            A = quat_mul(quat_mul(conj(H[j+1]), conj(V)), H[j])
            h = quat_mul(quat_mul(H[j], B), quat_mul(conj(H[j+1]), conj(V)))
            assert 2*h[0] == dot(A, conj(B))
            angles.append((A, conj(B)))
        words[a, u, c] = angles
    for a, u, c in product(range(4), range(2), range(4)):
        key = a, u, c
        x = words[key]
        y = words[a ^ 3, u ^ 1, c ^ 3]
        e, d, cap = 0, 0, 0
        for (a0, b0), (a1, b1) in zip(x, y):
            e += 8+(dot(a0, b0)+dot(a1, b1))//2
            d += dot(minus(a0, a1), minus(b0, b1))
            p = minus(plus(a0, b0), plus(a1, b1))
            cap += dot(p, p)
        assert 4*d <= cap
        table[key] = (2**e, d)
    for (a, u, c), (w, d) in table.items():
        assert d % 2 == 0 and w == F(2)**(d//2)*table[a, u, c ^ 3][0]
        count["raw_faces"] += 2
    return {p: w for p, (w, d) in table.items()}


def hierarchy(trials):
    # Exhaust the exact exchange orbit for two copies of an actual 4 x 2 rectangle.
    group = tetrahedral()
    for trial in range(trials):
        walls = [[[rng.choice(group) for _ in range(2)] for h in range(2)] for j in range(5)]
        leaves = [face_table(group, walls[j], walls[j+1]) for j in range(4)]
        def node(i, k):
            if i+1 == k:
                length = 2
                W = H = leaves[i]
                saved = {p: F(1) for p in H}
            else:
                m = (i+k)//2
                L, wl, fl, sl = node(i, m)
                R, wr, fr, sr = node(m, k)
                length = L*R*4
                W, H, saved = {}, {}, {}
                for a, c, y, u, v in product(range(4), range(4), range(4), range(L), range(R)):
                    key = (a, (u*4+y)*R+v, c)
                    l, r = (a, u, y), (y, v, c)
                    W[key] = wl[l]*wr[r]
                    H[key] = fl[l]*fr[r]
                    saved[key] = sl[l]*sr[r]
            mask = rng.randint(0, length-1)
            apply = trial % 3 == 0 or length > 2 or (i+trial) % 2 == 0
            f = {}
            totals = Counter()
            for (a, u, c), w in H.items():
                key = a, u, c
                bar = H[a, u ^ mask, c ^ 3] if apply else 0
                f[key] = max(0, w-bar)
                saved[key] *= 1-min(F(1), F(bar, w)) if w else F(1)
                assert W[key]*saved[key] == f[key] <= w <= W[key]
                assert w == H[a ^ 3, u ^ (length-1), c ^ 3]
                totals[a, c, 0] += W[key]
                totals[a, c, 1] += w
                totals[a, c, 2] += f[key]
                if w > f[key] and length > 2:
                    count["parent_cancellations"] += 1
                count["all_orbits"] += 1
            for a, c in product(range(4), repeat=2):
                excess = [totals[a, c, i]-totals[a, c ^ 3, i] for i in range(3)]
                assert len(set(excess)) == 1
                assert totals[a, c, 0]-totals[a, c, 2] <= totals[a, c ^ 3, 0]
                count["residual_balance"] += 1
            return length, W, f, saved
        m, _, _, _ = node(0, 4)
        assert m == 1024
    assert count["parent_cancellations"] > 0


def detours(n, r):
    # Explicit layered matrices. 0 and 1 denote active and passive tracks.
    # Slots 2..n+1 are private detours. Slots n+2..n+4 are central private letters.
    width = n+5
    t = F(n, r*r)
    assert t <= 1
    chain = [np.zeros((width, width), dtype=object) for _ in range(2*n)]
    for j in range(n-1):
        for a in (0, 1):
            chain[j][a, a] = 1
            chain[n+1+j][a, a] = 1
    for i, (a, b) in enumerate(((1, 1), (0, 1), (1, 0)), start=n+2):
        chain[n-1][a, i] = 1 if a == b else F(1, r)
        chain[n][i, b] = 1
    direct = []
    for i in range(n):
        x = (0,)*(i+1)+(i+2,)*n+(0,)*(n-i)
        assert len(x) == 2*n+1
        direct.append(x)
        for j in range(i, n+i+1):
            chain[j][x[j], x[j+1]] = F(1, n) if j == i else 1
    mats = intervals(chain)
    m = mats[0, 2*n]
    assert m[:2, :2].tolist() == [[1, F(1, r)], [F(1, r), 1]]
    y = (1,)*n+(n+2,)+(1,)*n
    xbar, ybar = (0,)*n+(n+3,)+(1,)*n, (1,)*n+(n+4,)+(0,)*n
    def odds(a, b, j, tables):
        z = tables[j, n+j+1]
        x0, x1, y0, y1 = a[j], a[n+j+1], b[j], b[n+j+1]
        return z[x0, y1]*z[y0, x1]/(z[x0, x1]*z[y0, y1])
    rev = sum(odds(xbar, ybar, j, mats) for j in range(n))
    assert rev == n/t
    for i, x in enumerate(direct):
        values = [odds(x, y, j, mats) for j in range(n)]
        assert values == [t*int(i == j) for j in range(n)]
        assert n*m[0, 1]*m[1, 0]/t == 1
        count["detour_paths"] += 1
    sm = intervals([a.astype(float)+1.e-11 for a in chain])
    z = sm[0, 2*n]
    assert z[0, 0] < 1.000001 and z[1, 1] < 1.000001 and (z > 0).all()
    for i, x in enumerate(direct):
        assert odds(x, y, i, sm) > 0.99999*float(t)
        count["positive_paths"] += 1


def counterexamples():
    for n in range(1, 10):
        for r in (isqrt(n-1)+1, isqrt(n)+3):
            detours(n, r)
    for k in range(2, 17):
        C = np.eye(k)
        for a in range(k):
            B = np.eye(k)
            B[a, :] = B[:, a] = k**(-4)
            B[a, a] = 1
            C = C @ B
        M = C @ C.T
        e = (1+(k-1)/k**4)**(2*k)-1
        le(np.eye(k), M)
        le(M.sum(axis=0), 1+e)
        assert np.linalg.eigvalsh(M).min() > 0
        for theta in (0.1, 0.25, 0.5, 0.75, 0.95, 1):
            m = (M**(1-theta)).T@(M**theta)/M.sum()
            rad = abs(np.linalg.eigvals(m)).max()
            if theta < 1:
                le(rad, (1+e+k**theta*e**(1-theta))*(1+e+k**(1-theta)*e**theta)/k)
            for r in (2, 3, 5, 11):
                value = np.trace(np.linalg.matrix_power(m, r))
                if theta == 1:
                    close(value, 1)
                le(value, 1)
                count["powers"] += 1
    for j in range(2, 31):
        n = 2**j
        k = max(2, int(sqrt(log(n))))
        v = 1/(n*log(n)**2)
        small = exp(n*np.log1p(-v))
        large = exp(n*np.log1p((k-1)*v))
        direct, cross = ((k-1)*small+large)/k, (large-small)/k
        le(n*v/large, cross/direct)
        close(n*v**(1-1/k), exp(log(1/v)/k)/log(n)**2)
        c = 2*log(1/v)*(1-1/k)*(1-v)/(1+(k-1)*v)
        upper = log(1/v)*(1-2/k+1/(1+(k-1)*v))
        le(c, upper)
        le(upper, 2*(1-1/k)*log(1/v))
        count["strict_endpoints"] += 1
        for rho in (0.17, 0.25, 0.49, 0.5):
            close(n*(v*v)**rho, n**(1-2*rho)/log(n)**(4*rho))
            count["sharp"] += 1


def controls():
    t = np.arange(2048)/2048
    for s in (0.001, 0.01, 0.1, 0.25):
        f = sum(np.exp(-(t+j)**2/(4*s)) for j in range(-12, 13))/sqrt(4*pi*s)
        for k in range(-6, 7):
            close(np.mean(f*np.exp(-2j*pi*k*t)), exp(-4*pi*pi*s*k*k))
            count["angles"] += 1
    for n in (4, 8, 12, 20):
        for omega in (0.35, 0.7, 1.5):
            z = 4/n
            a = omega/sinh(omega*z)
            H = a*(2*cosh(omega*z)*np.eye(n)-np.roll(np.eye(n), 1, axis=1)
                   -np.roll(np.eye(n), -1, axis=1))
            cov = np.linalg.inv(H)
            for h in range(1, n):
                cost = 6*2*omega*cov[0, h]/sinh(omega*h*z)
                close(cost, 6*cosh(omega*(2-h*z))/(sinh(2*omega)*sinh(omega*h*z)))
                count["Maxwell"] += 1
    for x in (1, 2, 4, 8, 64, 1024):
        for n in (32, 128, 512, 2048, 8192):
            lam = 2*n*asinh(sin(pi/(x*n)))
            assert 0 < 2*pi/x-lam <= 22/(x**3*n**2)
            assert 4*sin(pi/n)**2*log(n) < 1
            assert n*n/log(n) > 100
            count["limits"] += 1


if __name__ == "__main__":
    assert not set(sys.argv[1:])-{"--lean"}
    document()
    scalar()
    for n, k, steps in ((2, 2, 6), (3, 3, 3), (4, 2, 3)):
        for boost in (1, 9, 31):
            adaptive(n, k, steps, boost)
    for k, steps in ((2, 3), (2, 5), (3, 3), (3, 4)):
        for boost in (6, 18, 48):
            decode(k, steps, boost)
    for n, width, steps in ((2, 2, 4), (3, 3, 3)):
        for boost in (1, 6, 15):
            reverse(n, width, steps, boost)
    graph_test()
    for boost in (2, 25, 200):
        joint_graph(boost)
    for n in (2, 3):
        for boost in (8, 23):
            hybrid_test(n, boost)
    for k, steps in ((2, 4), (3, 3), (4, 3)):
        for tilt in (0.1, 4):
            for scale in (3, 10, 21):
                exponent_budget(k, steps, scale, tilt)
    hierarchy(12)
    counterexamples()
    controls()
    print("DA", dict(sorted(count.items())))
    if "--lean" in sys.argv:
        lean()
