"""ME1–64. Deterministic finite checks. No simulation or output files."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import accumulate, product
import math
import os
from pathlib import Path
from random import Random
import re
import subprocess

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
RNG = Random(182004)
TOL = 2e-9
ONE = (1., 0., 0., 0.)
ZERO = (0., 0., 0., 0.)


def docs():
    notes = (HERE / "README.md").read_text()
    assert re.findall(r"\\tag\{ME(\d+)\}", notes) == list(map(str, range(1, 65)))
    for left, right in [("{", "}"), (r"\[", r"\]"), (r"\(", r"\)")]:
        assert notes.count(left) == notes.count(right)
    for eq in re.findall(r"\\\[(.*?)\\\]", notes, re.S):
        assert eq.count("{") == eq.count("}")
        assert re.findall(r"\\begin\{([^}]+)\}", eq) == re.findall(r"\\end\{([^}]+)\}", eq)
    links = set(re.findall(r"\]\(([^)]+)\)", notes))
    assert all((HERE / link).is_file() for link in links)
    print("README    ME1–64 and", len(links), "links OK")


def lean():
    root = HERE.parents[3] / "VerifiedCore"
    toolchain = (root / "lean-toolchain").read_text().strip()
    assert toolchain == "leanprover/lean4:v4.32.0"
    libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Missing read-only Mathlib cache in VerifiedCore")
    source = HERE / "Audit.lean"
    src = source.read_text()
    assert not re.search(r"\b(unsafe|admit|sorry|axiom|native_decide)\b", src)
    output = subprocess.run(
        ["elan", "run", toolchain, "lean", "-j2", "-DwarningAsError=true", str(source)],
        env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if output.returncode:
        print(output.stdout)
        output.check_returncode()
    declared = re.findall(r"^theorem (\w+)", src, re.M)
    printed = re.findall(r"^#print axioms (\w+)", src, re.M)
    assert sorted(printed) == sorted(declared)
    reports = dict(re.findall(
        r"'Mesh182\.(\w+)' depends on axioms: \[([^\]]+)\]", output.stdout))
    for name in re.findall(r"'Mesh182\.(\w+)' does not depend on any axioms", output.stdout):
        reports[name] = ""
    assert set(reports) == set(declared) and len(reports) == 100
    axioms = {"propext", "Classical.choice", "Quot.sound"}
    assert all(not a or set(a.split(", ")) <= axioms for a in reports.values())
    print("Lean     ", toolchain, len(declared), "theorems, fatal warnings, standard axioms only OK")


def mul(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(p):
    a, b, c, d = p
    return a, -b, -c, -d


def quat():
    vec = [RNG.gauss(0, 1) for _ in range(4)]
    return tuple(v/math.hypot(*vec) for v in vec)


def dualmul(p, q):
    a, x = p
    b, y = q
    return mul(a, b), tuple(i+j for i, j in zip(mul(x, b), mul(a, y)))


def dinv(p):
    return inv(p[0]), inv(p[1])


def forest(parts, time, s, extra):
    # Periodic except in time. General non-cubic boxes for the algebraic checks.
    ends = [list(accumulate(row, initial=0)) for row in parts]
    sizes = [row[-1] + (j == time) for j, row in enumerate(ends)]
    d = max(map(max, parts))
    grid = list(map(set, ends))
    lower = [{a: max(t for t in row if t <= a) for a in range(n)}
             for n, row in zip(sizes, ends)]
    vs = list(product(*(range(n) for n in sizes)))

    def shift(v, i, n=1):
        return v[:i] + ((v[i]+n) % sizes[i],) + v[i+1:]

    def off(v):
        return [j for j in range(4) if v[j] not in grid[j]]

    def pi(v):
        return tuple(lower[j][a] for j, a in enumerate(v))

    es = [(v, i) for v in vs for i in range(4) if i != time or v[i] < sizes[i]-1]
    tree, gs, raw = set(), {}, {e: quat() for e in es}
    for v in sorted(vs, key=sum):
        if not off(v):
            gs[v] = ONE
            continue
        i = max(off(v))
        u = shift(v, i, -1)
        tree.add((u, i))
        gs[v] = mul(gs[u], raw[u, i])
        if v[time] in (0, sizes[time]-1):
            assert i != time
    assert len(tree) == sum(bool(off(v)) for v in vs)
    vals = {}
    anchors = set()
    for v, i in es:
        e = v, i
        val = mul(mul(gs[v], raw[e]), inv(gs[shift(v, i)]))
        vel = (0.,) + quat()[1:]
        vals[e] = val, ZERO if e in tree else mul(vel, val)
        if e in tree:
            assert math.dist(val, ONE) < TOL
        if not off(shift(v, i)):
            anchors.add(e)
            a = pi(v)
            h = ONE
            for x in range(a[i], v[i]+1):
                u = a[:i]+(x,)+a[i+1:]
                h = mul(h, raw[u, i])
            assert math.dist(val, h) < TOL
    assert not (anchors & tree)
    assert len(anchors) == sum(math.prod(len(parts[k]) + (k == time and k != j)
                                          for k in range(4)) for j in range(4))
    locked = set()
    if extra:
        # An additional coarse hyperplane. Fix its original values in tree gauge.
        j = 3 if time != 3 else 2
        locked = {e for e in es if e[1] != j and e[0][j] == 0}
        for e in locked:
            vals[e] = vals[e][0], ZERO

    face = {}
    assigned = {}

    @lru_cache(None)
    def eliminate(e):
        v, i = e
        if e in tree:
            return ONE, (), ()
        if e in locked:
            return vals[e][0], (), ()
        if e in anchors:
            return quat(), (), (e,)
        j = max(k for k in off(v) if k != i)
        w = shift(v, j, -1)
        u, p, q = (w, i), (w, j), (shift(w, i), j)
        f = w, min(i, j), max(i, j)
        if f not in face:
            z = dualmul(dualmul(vals[u], vals[q]), dualmul(dinv(vals[e]), dinv(vals[p])))
            face[f] = math.dist(z[0], ONE), math.hypot(*z[1])
        cu, fu, au = eliminate(u)
        cp, fp, ap = eliminate(p)
        cq, fq, aq = eliminate(q)
        ce = mul(mul(inv(cp), cu), cq)
        fs = (f,) + fu + fp + fq
        aa = au + ap + aq
        assert len(set(fs)) == len(fs) <= 8*d*d and len(aa) <= 1
        if not extra:
            assert len(aa) == int(pi(v) != pi(shift(v, i)))
            if aa:
                assert aa[0] == (pi(v)[:i]+(v[i],)+pi(v)[i+1:], i)
        return ce, fs, aa

    cols = (Counter(), Counter())
    used = Counter()
    for e in es:
        cv, fs, aa = eliminate(e)
        v, i = e
        # The two parts of a row have different congestion estimates.
        for f in fs:
            u, a, b = f
            assert i in (a, b)
            cols[int(b == i)][f] += 1
        used.update(aa)
        t1 = sum(face[f][0] for f in fs)
        t2 = sum(face[f][1] for f in fs)
        if aa:
            a = aa[0]
            t1 += math.dist(vals[a][0], eliminate(a)[0])
            t2 += math.hypot(*vals[a][1])
        assert math.dist(cv, vals[e][0]) <= t1 + TOL
        assert math.hypot(*vals[e][1]) <= t2 + TOL
    assert max(cols[0].values(), default=0) <= 4*d**s
    assert max(cols[1].values(), default=0) <= 4*d**(s-1)
    assert max(used.values(), default=0) <= d**s
    return len(es), len(tree), len(anchors), len(face)


def geometry():
    totals = np.zeros(4, dtype=int)
    count = 0
    for s in (2, 3, 4):
        for time in (0, 1, 2, 3):
            for extra in (False, True):
                parts = [(1, 1, 1)]*(4-s) + [(1, 2, 1), (2, 3), (3, 1), (2, 1, 2)][:s]
                totals += forest(parts, time, s, extra)
                count += 1
    print("ME6–7    ", count, "boxes, edges/tree/anchors/pivot faces", list(map(int, totals)), "OK")


def channel():
    runs = 0
    for n in (1, 3, 7, 12, 29, 40):
        for h in (Q(-1), Q(-4, 5), Q(0), Q(3, 5), Q(1)):
            p = (2+h)/4
            weights = []
            for a in range(n+1):
                y = Q(4*a, n)-2
                weights.append(math.comb(n, a)*p**a*(1-p)**(n-a))
                assert -a/(2+h)+(n-a)/(2-h) == n*(h-y)/(4-h*h)
                assert Q(n, 9) <= a/(2+h)**2+(n-a)/(2-h)**2 <= n
                runs += 1
            assert sum(weights) == 1
            assert sum(w*(Q(4*a, n)-2) for a, w in enumerate(weights)) == h
    print("ME4,13   ", runs, "exact binomial scores, curvature and unbiased means OK")


def convex():
    # Finite Gaussian test with diagonal penalties. The inverse is its covariance.
    rg = np.random.default_rng(18215)
    checks = 0
    for n in (5, 11, 17):
        dist = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
        for _ in range(24):
            m = rg.uniform(.08, .8)
            slopes = rg.uniform(-1, 1, n-1)
            lap = np.diff(np.eye(n), axis=0)
            lap *= rg.choice([-1, 1], size=n)
            base = m*np.eye(n) + lap.T @ np.diag(np.abs(slopes)) @ lap
            lam = math.sqrt(m/8)
            for strength in (0., 1., 1000.):
                matrix = base + np.diag(strength*rg.random(n))
                z = np.exp(lam*np.arange(n))
                w = z[:, None]*matrix/z[None, :]
                change = (w+w.T)/2 - matrix
                assert np.linalg.norm(change, 2) <= 2*(math.cosh(lam)-1)+TOL
                assert np.linalg.eigvalsh((w+w.T)/2).min() >= m/2-TOL
                assert np.all(np.abs(np.linalg.inv(matrix)) <= 2/m*np.exp(-lam*dist)+TOL)
                checks += 1
    print("ME14–17  ", checks, "weighted Gaussian Hessians and inverse entries OK")



def expansion():
    # Arbitrary, non-pairwise, four-block weight. Approximate independence
    # is NOT imposed. Use multiplicative telescoping to keep exact rationals.
    n = 4
    bits = list(product((0, 1), repeat=n))
    zero = (0,)*n
    keys = [(i, d) for i in range(n) for d in range(1, i+1)]
    radii = [[z for z in range(i-d, i+1)] for i, d in keys]
    count = flips = 0
    for trial in range(6):
        mass = {x: Q(RNG.randint(1, 7), RNG.randint(1, 9)) for x in bits}

        def f(x, lo, hi):
            return mass[tuple(v if lo <= j <= hi else 0 for j, v in enumerate(x))]

        def terms(x):
            local = mass[zero]
            factors = []
            for i in range(n):
                old = f(x, i, i)/f(x, i, i-1)
                local *= old
                for d in range(1, i+1):
                    cur = f(x, i-d, i)/f(x, i-d, i-1)
                    factors.append(cur / old)
                    old = cur
            assert local*math.prod(factors) == mass[x]
            return local, factors

        fac = {x: terms(x) for x in bits}
        base = [min(fac[x][1][j] for x in bits)**2 for j in range(len(keys))]
        assert all(u > 0 for u in base)

        def selection(x, y, opened):
            a, b = fac[x], fac[y]
            pieces = [a[1][i]*b[1][i]-base[i] if flag else base[i]
                      for i, flag in enumerate(opened)]
            assert min(pieces) >= 0
            return a[0]*b[0]*math.prod(pieces)

        paths = []
        for opened in product((0, 1), repeat=len(keys)):
            right = {n-1}
            for _ in range(n):
                for i, flag in enumerate(opened):
                    if flag and right.intersection(radii[i]):
                        right.update(radii[i])
            paths.append((opened, right))
        pos = success = cross = Q()
        for x, y in product(bits, repeat=2):
            if x[0] != 0 or y[0] != 1:
                continue
            if (x[-1], y[-1]) == (1, 0):
                cross += mass[x]*mass[y]
            if (x[-1], y[-1]) != (0, 1):
                continue
            val = Q()
            for opened, right in paths:
                w = selection(x, y, opened)
                val += w
                count += 1
                if 0 not in right:
                    u = tuple(y[i] if i in right else x[i] for i in range(n))
                    v = tuple(x[i] if i in right else y[i] for i in range(n))
                    assert w == selection(u, v, opened)
                    success += w
                    flips += 1
            assert val == mass[x]*mass[y]
            pos += val
        assert success <= min(pos, cross)
        assert max(0, 1-cross/pos) <= 1-success/pos
    print("ME18–20  ", count, "rational interaction sectors,", flips, "terminal flips OK")


def positive_kernel(n):
    # Integer symmetric, strictly positive transfer and constant diagonal powers.
    row = [RNG.randint(1, 3) for _ in range(n)]
    row[0] += RNG.randint(5, 31)
    b = np.array([[row[(i-j) % n] for j in range(n)] for i in range(n)], dtype=object)
    return b @ b.T


def arc(n, length):
    t = positive_kernel(n)
    powers = [np.eye(n, dtype=object)]
    for _ in range(length):
        powers.append(powers[-1] @ t)
    # h = 6 / length. The two guards each use two steps, the central arc two.
    f = int(powers[length].trace())
    close = powers[length-6]
    bprod = int(close[0, 0])
    assert np.all(close.diagonal() == bprod) and np.all(close <= bprod)
    # Report at step three with full support. Three alternatives sum to 20.
    report = []
    for _ in range(n):
        a, b = RNG.sample(range(1, 20), 2)
        a, b = sorted((a, b))
        report.append([a, b-a, 20-b])
    z = 20*f
    state = list(range(n))
    pairs = list(product(state, repeat=2))
    bar = np.zeros((n, n), dtype=object)
    bkernel = np.zeros((n, n), dtype=object)
    wrong = Q()
    table = []
    total = Q()
    for u in range(3):
        kw = t @ np.diag([w[u] for w in report]).astype(object) @ t
        full = kw * powers[length-2].T
        normal = int(full.sum())
        nu = Q(normal, z)
        total += nu
        good = []
        logw = []
        for i in state:
            w = (t[i, i]**2)*np.outer(t[i, :], t[:, i])*kw
            good.append(w)
            logw.append([int(w[a, b]*close[i, i]) for a, b in pairs])
        q = [Q(sum(row), normal) for row in logw]
        assert sum(q) <= 1
        direct = [[0]*n for _ in state]
        for i, j in pairs:
            w = (t[i, i]*t[j, j])*np.outer(t[i, :], t[:, j])*kw
            direct[i][j] = int(w.sum()*bprod)
            bar[i, j] += direct[i][j]
            if i != j:
                bkernel[i, j] += int(w.sum())
                wrong += Q(int(w.sum()*close[j, i]), z)
        inv = []
        weights = []
        for (a, b), (c, d) in product(pairs, repeat=2):
            inv.append(Q(int(kw[a, d]*kw[c, b]), int(kw[a, b]*kw[c, d])))
            weights.append(Q(int(full[a, b]*full[c, d]), normal*normal))
        assert sum(weights) == 1 and min(inv) > 0
        table.append((nu, normal, q, logw, inv, weights))
    assert total == 1
    h = 20*powers[6]
    v = 20*close
    assert np.all(bkernel <= h)
    hs2 = int((bkernel*bkernel).sum())
    assert hs2 <= 2*wrong*z*20 + int(((h-v)**2).sum())
    assert int(((h-v)**2).sum()) == int((h@h + v@v).trace()) - 800*f
    assert sum(int(bar[i, j])**2 for i, j in pairs if i != j) == bprod**2*hs2
    opencost = Q(int(h.sum())*bprod, z)
    assert opencost >= 1 and Q(int(bar.sum()), z) <= opencost
    # A single pair, all disjoint consecutive pairs, and the dense choice.
    match = [[Q(int(i != j and i//2 == j//2)) for j in state] for i in state]
    dense = [[Q(int(i != j), n-1) for j in state] for i in state]
    pair_count = 0
    for root in (1, 2, 5, 13):
        for graph in (match, dense):
            I = H = A = Q()
            diffuse = {tau: Q() for tau in (Q(1, 8), Q(1, 3), Q(2, 3))}
            for nu, normal, q, logw, inv, weights in table:
                score = [max(0, 1-r*root**2) for r in inv]
                I += nu*sum(x*y for x, y in zip(weights, score))
                tilted = [[graph[i][j]*min(q[i], q[j]) for j in state] for i in state]
                for i in state:
                    assert sum(tilted[i]) <= q[i]
                    assert sum(tilted[j][i] for j in state) <= q[i]
                for i, j in pairs:
                    a = tilted[i][j]
                    if not a:
                        continue
                    value = sum(x*y*z0 for (x, y), z0
                                in zip(product(logw[i], logw[j]), score))
                    A += nu*a*value/(sum(logw[i])*sum(logw[j]))
                    H += nu*a
                for tau in diffuse:
                    diffuse[tau] += nu*sum(x for x in q if x <= tau)
            # Rational AM bound for sqrt(bar_ij*bar_ji).
            loss = root*sum(graph[i][j]*Q(int(bar[i, j]+bar[j, i]), 2*z)
                            for i, j in pairs)
            assert 0 <= A <= H <= 1 and A >= H-loss
            frob2 = sum(graph[i][j]**2 for i, j in pairs)
            assert loss**2 <= Q(root**2*bprod*bprod*hs2, z*z)*frob2
            for tau, msmall in diffuse.items():
                assert I >= msmall**2 - tau*(1+root*opencost)
                assert H <= loss + I/tau + msmall
                assert max(0, H-loss-I/tau)**2 <= I+tau*(1+root*opencost)
            pair_count += 1
    return pair_count


def transport():
    results = sum(arc(n, length) for n, length in product((2, 3, 4), (9, 11, 12, 15))
                  for _ in range(3))
    print("ME29–43  ", results, "exact tilted and independent comparisons on 36 circles OK")


def reverse():
    # ME46–48. Exact matrix structure, floating-point hyperbolic evaluations.
    for theta in (.25, .5, .875):
        old = 2.
        for power in range(3, 17):
            n = 2**(2*power)

            def entries(t):
                z = t/math.sqrt(n)
                offset = math.exp(z)*math.expm1(t)/n
                return math.cosh(z)+offset, math.sinh(z)+offset, offset

            a, b, c = entries(theta/2)
            d = ((a*a+b*b)/(2*a*b))**2
            err = abs(d*theta**2/n - 1)
            assert err < old
            old = err
            ct = 1+1/math.sqrt(n)
            F = lambda t: n*entries(t)[0]
            assert 0 < F(1)-n < 5
            upper = math.exp(ct*theta)*F(1-theta)/F(1)
            assert abs(upper/math.exp(theta)-1) < 6/math.sqrt(n)
            u, v, w = entries(theta)
            x, y, z = entries(1-theta)
            assert abs(n*(u*x+v*y+(n-2)*w*z)/F(1)-1) < TOL
            assert n*n*(v*y+(n-2)*w*z)/F(1) < 4
        assert old < .0002
    print("ME46–48   matching-state pressure and fixed-length opening OK")


def alternating():
    # Conditional resampling on a nonuniform law, two strictly positive channels
    # and an optional persistent observation. Compute all kernels exactly.
    tests = 0
    for trial in range(6):
        size = 6
        label = [i//2 for i in range(size)]
        mass = [RNG.randint(2, 11) for _ in label]
        p = np.array([Q(a, sum(mass)) for a in mass], dtype=object)
        diag = np.diag(p)
        pstar = [sum(p[i] for i in range(size) if label[i] == j) for j in range(3)]
        channels = []
        for step in range(2):
            rows = []
            for i in range(size):
                row = [RNG.randint(1, 7) for _ in range(3)]
                row[(label[i]+step) % 3] += 500 + 30*trial
                rows.append([Q(a, sum(row)) for a in row])
            channels.append(np.array(rows, dtype=object))

        def posterior(x):
            a = (diag @ x)
            b = np.array([[sum(a[i, k] for i in range(size) if label[i] == j)
                           for j in range(3)] for k in range(3)], dtype=object)
            return b / b.sum(axis=1)[:, None]

        post = list(map(posterior, channels))
        err = [1-sum((p@x)[i]*max(pr[i]) for i in range(3))
               for x, pr in zip(channels, post)]
        assert all(0 < e < Q(1, 10) for e in err)
        for keep in (False, True):
            c = [int(keep and i % 2 == 0) for i in range(size)]
            target = np.array([[p[j]*int(c[i] == c[j]) /
                                sum(p[k] for k in range(size) if c[i] == c[k])
                                for j in range(size)] for i in range(size)], dtype=object)
            ref = diag @ target
            distinct = np.not_equal.outer(label, label)
            constant = ref[distinct].sum()
            updates = []
            for x in channels:
                kernel = np.array([
                    [sum(x[i, r]*p[j]*x[j, r]*int(c[i] == c[j]) /
                         sum(p[k]*x[k, r] for k in range(size) if c[k] == c[i])
                         for r in range(3)) for j in range(size)] for i in range(size)
                ], dtype=object)
                assert np.array_equal(p @ kernel, p)
                assert np.array_equal(diag @ kernel, kernel.T @ diag)
                assert keep or np.all(kernel > 0)
                updates.append(kernel)
            walk = np.eye(size, dtype=object)
            price = Q(0)
            for n in range(7):
                joint = diag @ walk
                miss = joint[distinct].sum()
                tv = np.abs(joint-ref).sum()/2
                assert miss <= price and tv+price >= constant
                trans = channels[0].T @ joint @ channels[1]
                ballots = post[0].T @ trans @ post[1]
                assert list(ballots.sum(axis=1)) == list(ballots.sum(axis=0)) == pstar
                bad = 1-ballots.trace()
                assert bad <= 2*sum(err)+miss
                for root in (1, 5):
                    overlap = sum(min(trans[i, j]*trans[k, l],
                                      root**2*trans[i, l]*trans[k, j])
                                  for i, j, k, l in product(range(3), repeat=4))
                    assert overlap <= 2*bad+sum(a*a for a in pstar)+root*max(pstar)*bad
                    tests += 1
                if not keep:
                    projection = sum(sum(joint[i, j] for i, j in product(range(size), repeat=2)
                                         if label[i] == h and label[j] != h)/pstar[h]
                                     for h in range(3))
                    assert projection <= price/min(pstar)
                    a = np.sqrt(np.asarray(p, dtype=float))
                    sv = np.linalg.svd(a[:, None]*np.asarray(walk, dtype=float)/a[None, :],
                                       compute_uv=False)
                    for eta in (.01, .1, .4):
                        assert (sv >= 1-eta-TOL).sum() >= 3-float(projection)/eta-TOL
                walk = walk @ updates[n % 2]
                price += 2*err[n % 2]
    print("ME49–55  ", tests, "rational alternating-refresh tests and singular values OK")


def finite_optimum(masses, score):
    # Integer transport by expanding a row into unit atoms. The assignment
    # optimum equals the LP value after splitting both margins uniformly.
    row = [i for i, a in enumerate(masses) for _ in range(a)]

    @lru_cache(None)
    def assign(rest):
        if not sum(rest):
            return Q(), ()
        i = row[len(row)-sum(rest)]
        opts = []
        for j, capacity in enumerate(rest):
            if capacity > 0:
                rem = rest[:j] + (capacity-1,) + rest[j+1:]
                benefit, pairs = assign(rem)
                opts.append((benefit+score[i][j], ((i, j),)+pairs))
        return max(opts)

    return assign(tuple(masses))


def rounding():
    count = 0
    for trial in range(44):
        p = [[RNG.randint(1, 3) for _ in range(4)] for _ in range(2)]
        p[0][1] += 1
        delta = Q(1, RNG.randint(12, 300))
        q = [row[:] for row in p]
        q[0][1] -= 1
        q[trial % 2][2] += 1
        n = sum(map(sum, p))
        assert n == sum(map(sum, q))
        tv = Q(sum(abs(a-b) for row, col in zip(p, q) for a, b in zip(row, col)), 2*n)
        x = [[Q(RNG.randint(1, 17)) for _ in range(4)] for _ in range(2)]
        y = [[a*(1+delta)**RNG.choice([-1, 0, 1]) for a in row] for row in x]
        for k in (1, 5, 13):
            orig = alt = ind = ind_alt = Q()
            retained = Q()
            for w in (0, 1):
                def score(row, i, j):
                    a, b = divmod(i, 2)
                    c, d = divmod(j, 2)
                    return max(Q(), 1-k*row[2*a+d]*row[2*c+b]/(row[i]*row[j]))

                sx, sy = [[[score(row, i, j) for j in range(4)] for i in range(4)]
                          for row in (x[w], y[w])]
                assert max(abs(sx[i][j]-sy[i][j]) for i, j in product(range(4), repeat=2)) <= 4*delta
                top, edges = finite_optimum(p[w], sx)
                orig += top/n
                alt += finite_optimum(q[w], sy)[0]/n
                a = [Q() for _ in range(4)]
                b = [Q() for _ in range(4)]
                for i, j in edges:
                    keep = min(Q(1), Q(q[w][i], p[w][i]), Q(q[w][j], p[w][j]))
                    a[i] += keep
                    b[j] += keep
                    retained += keep/n
                assert sum(a) == sum(b)
                assert all(max(a[i], b[i]) <= q[w][i] for i in range(4))
                for i, j in product(range(4), repeat=2):
                    ind += sx[i][j]*p[w][i]*p[w][j]/(n*sum(p[w]))
                    ind_alt += sy[i][j]*q[w][i]*q[w][j]/(n*sum(q[w]))
            assert 1-retained <= 2*tv
            assert abs(orig-alt) <= 2*tv+4*delta and abs(ind-ind_alt) <= 5*tv+4*delta
            assert ind <= orig and ind_alt <= alt
            count += 1
    print("ME56–59  ", count, "rational optimal couplings, trimming and rounding comparisons OK")


def annuli():
    # Project the y,z product out. Four corners of each closed coarse face
    # containing a given point check the parent's x,t support, including turns.
    checked = locked = 0
    for L, d in ((288, 3), (384, 3), (400, 4), (480, 5)):
        coords = np.arange(L)
        for center in (L//4, 3*L//4):
            def dist(x, c):
                return np.minimum((x-c) % L, (c-x) % L)

            x = dist(coords, center)[:, None]
            t = dist(coords, 0)[None, :]
            r = np.maximum(x, t)
            old = (coords[:, None] <= L//2) & (t == L//8) & (center == 3*L//4)
            for j in (28, 31):
                lo, hi = (L*j)//96, (L*(j+1))//96
                segment = (lo <= r) & (r <= hi)
                ii, jj = np.where(segment)
                assert not np.any((r[segment] == 27*L//96) | (r[segment] == 33*L//96))

                def adjacent(a, c):
                    mandatory = {0, L//2, L//8, 7*L//8}
                    mandatory.update((c+k) % L for k in (-lo, lo, -hi, hi))
                    grid = sorted(mandatory | {L})
                    grid = np.array([u for p, q in zip(grid, grid[1:]) for u in range(p, q, d)]+[L])
                    return (grid[np.searchsorted(grid, a, side="right")-1],
                            grid[np.searchsorted(grid, a, side="left")] % L)

                for xx, tt in product(adjacent(ii, center), adjacent(jj, 0)):
                    assert np.all(segment[xx, tt])
                    assert np.all(~old[ii, jj] | old[xx, tt])
                    for k in (lo, hi):
                        mask = r[ii, jj] == k
                        assert np.all(r[xx[mask], tt[mask]] == k)
                checked += len(ii)
                locked += int(old[ii, jj].sum())
    print("ME60–61  ", checked, "ring positions and", locked, "old-cut positions OK")


def theta(joint, k):
    return sum(max(0, joint[i, j]*joint[a, b]-k*joint[i, b]*joint[a, j])
               for i, j, a, b in product(range(2), repeat=4))


def screen():
    # Full truth over (inner shell, inner report, outer report, outer shell).
    # Positive rational perturbations destroy both conditional independences.
    def prob():
        a = RNG.randint(1, 50)
        return [Q(a, 51), Q(51-a, 51)]

    runs = 0
    for _ in range(40):
        init = prob()
        chain = np.array([[prob(), prob()] for _ in range(3)], dtype=object)
        joint = np.empty((2, 2, 2, 2), dtype=object)
        for i, j, k, l in product(range(2), repeat=4):
            joint[i, j, k, l] = (init[j]*chain[0, j, i]*chain[1, j, k]*chain[2, k, l]
                                 + Q(RNG.randint(1, 40), 100000))
        joint /= joint.sum()
        both = joint.sum(axis=(0, 3))
        shells = joint.sum(axis=(1, 2))
        f = joint.sum(axis=(2, 3))/both.sum(axis=1)[None, :]
        g = joint.sum(axis=(0, 1))/both.sum(axis=0)[:, None]
        after = f @ both @ g
        m1 = np.abs(joint-f[:, :, None, None]*joint.sum(axis=0)[None, :, :, :]).sum()/2
        m2 = np.abs(joint.sum(axis=0)-both[:, :, None]*g[None, :, :]).sum()/2
        err = np.abs(shells-after).sum()/2
        assert err <= m1+m2
        for k in (1, Q(7, 5), 3, 17):
            assert theta(after, k) <= theta(both, k)
            assert theta(shells, k) <= theta(both, k)+2*(1+k)*err
            runs += 1
    print("ME62–64  ", runs, "rational two-report reconstructions and data processing bounds OK")


def controls():
    a, b = (1/math.tanh(math.pi*i/32) for i in (1, 3))
    assert 0 < (4*a*b/(a+b)**2)**3 < 4*a*b/(a+b)**2 < 1
    assert Q(4, 3)**3 == Q(64, 27)
    for length in (10**6, 10**7):
        energy = 2*math.asinh(math.sin(math.pi/length))
        assert abs(length*energy - 2*math.pi) < TOL
        assert 8*energy < .0001 and 4*math.sin(math.pi/length)**2 < 1e-6/math.log(length)
    assert 2-40*Q(1, 20) == 0
    assert abs(8*math.sin(math.pi/4)**2-4) < TOL
    print("Controls  U(1), three colors, both longitudinal limits, two-loop zero, UV mode OK")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    docs()
    geometry()
    channel()
    convex()
    expansion()
    transport()
    reverse()
    alternating()
    rounding()
    annuli()
    screen()
    controls()
    if args.lean:
        lean()

