"""NFC231. Deterministic finite tests. No physical sampling, network or file outputs."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import asinh, comb, e, exp, factorial, fsum, isclose, log, pi, prod, sin, sqrt
import os
from pathlib import Path
import re
import subprocess


def verify_lean():
    here = Path(__file__).resolve().parent
    src = (here / "Audit.lean").read_text()
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert len(names) == len(set(names)) == 40
    assert names == re.findall(r"^#print axioms FractCover231\.(\w+)", src, re.M)
    assert not re.search(r"\b(sorry|axiom|admit|opaque|native_decide|unsafe|set_option)\b", src)
    release = "leanprover/lean4:v4.32.0"
    roots = [Path(os.getenv("VERIFIED_CORE", "."))]
    roots.extend(p / "VerifiedCore" for p in (*here.parents, Path.cwd(), *Path.cwd().parents))
    for root in roots:
        tc = root / "lean-toolchain"
        libs = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
        if (tc.is_file() and tc.read_text().strip() == release and
                any((d / "Mathlib/Analysis/MeanInequalitiesPow.olean").is_file() for d in libs)):
            break
    else:
        raise RuntimeError("请设置 VERIFIED_CORE，指向已有 Lean 4.32.0 及 Mathlib 的 VerifiedCore")
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                           str(here / "Audit.lean")], cwd=here,
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(str(p.resolve()) for p in libs)),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    deps = re.findall(r"'FractCover231\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    deps += [(x, "") for x in re.findall(
        r"'FractCover231\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(x for x, _ in deps) == sorted(names), proc.stdout
    assert all(not d or set(d.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, d in deps)
    print("Lean 4.32.0 警告及公理审计通过", len(deps))


def near(x, y, tol=3e-11):
    assert isclose(x, y, rel_tol=tol, abs_tol=tol), (x, y)


def le(x, y, tol=3e-11):
    assert x <= y + tol * max(1, abs(y)), (x, y)


def nonempty(m):
    return tuple(range(1, 1 << m))


def bits(s):
    return tuple(i for i in range(s.bit_length()) if s >> i & 1)


def solve(a):
    """Rational square system with right hand side one."""
    n = len(a)
    a = [[F(v) for v in row] + [F(1)] for row in a]
    for j in range(n):
        pivot = next((k for k in range(j, n) if a[k][j]), None)
        if pivot is None:
            return
        a[j], a[pivot] = a[pivot], a[j]
        a[j] = [v/a[j][j] for v in a[j]]
        for k in range(n):
            if k != j and a[k][j]:
                a[k] = [v - a[k][j]*w for v, w in zip(a[k], a[j])]
    return tuple(row[-1] for row in a)


@lru_cache(None)
def vertices(m):
    """Eliminate singletons. A vertex is fixed by independent tight rows."""
    sets = tuple(s for s in nonempty(m) if s.bit_count() >= 2)
    result = set()
    for k in range(m+1):
        for supp in combinations(sets, k):
            for tight in combinations(range(m), k):
                sol = solve([[s >> j & 1 for s in supp] for j in tight])
                if sol is None or any(w <= 0 for w in sol):
                    continue
                occ = [sum((w for s, w in zip(supp, sol) if s >> j & 1), F(0))
                       for j in range(m)]
                if max(occ) > 1:
                    continue
                line = list(zip(supp, sol)) + [(1 << j, 1-x) for j, x in enumerate(occ) if x < 1]
                assert all(sum(w for s, w in line if s >> j & 1) == 1 for j in range(m))
                result.add(tuple(sorted(line)))
    return tuple(sorted(result))


@lru_cache(None)
def covers(m):
    return tuple(tuple((s, float(w)) for s, w in line) for line in vertices(m))


@lru_cache(None)
def restricted(m, s):
    return tuple(line for line in covers(m)
                 if all(not (d & s) or d & s == s for d, _ in line))


def price(line, c):
    return fsum(x*c[s] for s, x in line)


def best(family, c):
    return max(price(v, c) for v in family)


@lru_cache(None)
def groupings(m):
    groups = tuple(tuple(s for s, _ in row) for row in covers(m) if all(w == 1 for _, w in row))
    return tuple((rho, tuple(line for line in covers(m)
                       if all(not (s & d) or s & d == d for s, _ in line for d in rho)))
                 for rho in groups)


def lines(m, c, family=None):
    """All maximal intercepts for the different slopes."""
    acc = {}
    for cover in (family if family is not None else covers(m)):
        slope = round(m - fsum(w for _, w in cover), 12)
        acc[slope] = max(acc.get(slope, -1.e90), price(cover, c))
    return tuple(acc.items())


def envelope(ls, x):
    return max(y + b*x for b, y in ls)


def breaks(ls, L):
    return {0., L} | {a for (i, u), (j, v) in combinations(ls, 2)
                       if 0 < (a := (u-v)/(j-i)) < L}


def crossing(m, c):
    return max([0.] + [c[x]+c[y]-c[x | y]-c[x & y] for x, y in combinations(nonempty(m), 2)
                       if x & y])


def law(m):
    """The three-column law has a strict half-triangle at 111."""
    if m == 3:
        weights = {x: (918, 2, 25, 1)[sum(x)] for x in product(range(2), repeat=m)}
    else:
        weights = {x: 1 + (53 if not any(x) else 0) + 11*(sum(x) == m-1) +
                   2*sum((j+1)*y for j, y in enumerate(x)) for x in product(range(2), repeat=m)}
    p = {x: F(w, sum(weights.values())) for x, w in weights.items()}
    marg = {}
    for s in range(1 << m):
        count = defaultdict(F)
        for x, w in p.items():
            count[tuple(x[j] for j in bits(s))] += w
        marg[s] = count
    u = [{i: marg[1 << j][i,] for i in (0, 1)} for j in range(m)]
    h = {s: {v: w/prod(u[j][a] for j, a in zip(bits(s), v)) for v, w in marg[s].items()}
         for s in marg}
    return p, u, h


def table_values(m, n, p, h):
    l = log(n)
    t = nonempty(m)
    data = {}
    for x in p:
        c = {s: log(h[s][tuple(x[j] for j in bits(s))]) - (s.bit_count()-1)*l for s in t}
        b = best(covers(m), c)
        d = crossing(m, c)
        b_s = {s: best(restricted(m, s), c) for s in t}
        orig = lines(m, c)
        proxy = lines(m, {s: b_s[s]-b for s in t})
        for alpha in breaks(orig, l) | breaks(proxy, l):
            gap = envelope(proxy, alpha) - envelope(orig, alpha) + b
            le(-m*(m-2)*d/2, gap)
            le(gap, (comb(m, 2)+m-1)*d)
        logh = c[t[-1]] + (m-1)*l
        phi = {s: logh - b_s[s] - (s.bit_count()-1)*l for s in t}
        grouped = {rho: lines(m, c, family) for rho, family in groupings(m)}
        data[x] = (c, logh, phi, orig, d, grouped)
    return data


def panel_test():
    panels = comparisons = readouts = intervals = positive_gap = 0
    strict_gap = 0.
    for m, n in ((2, 2), (2, 3), (3, 2), (3, 3), (4, 2)):
        p, _, h = law(m)
        data = table_values(m, n, p, h)
        fam, t, L = covers(m), nonempty(m), log(n)
        bell = sum(all(w == 1 for _, w in line) for line in fam)
        assert bell == (0, 1, 2, 5, 15)[m]
        perms = tuple(permutations(range(n)))
        matchings = tuple(tuple(zip(tuple(range(n)), *sigma))
                          for sigma in product(perms, repeat=m-1))
        allsets = tuple(combinations(range(n), a) for a in range(1, n+1))
        subsets = tuple(a for block in allsets for a in block)
        fixed = defaultdict(float)
        adaptive = defaultdict(float)
        inverse = defaultdict(float)
        gen = defaultdict(float)
        rows = tuple(product(range(n), repeat=m))
        hits = {(i, s): tuple(v for v in rows if all(v[j] == i for j in bits(s)))
                for i in range(n) for s in t}
        for y in product(p, repeat=n):
            prob = float(prod(p[x] for x in y))
            h_grid = {v: h[t[-1]][tuple(y[v[j]][j] for j in range(m))] for v in rows}
            p_grid = defaultdict(F)
            mass = F()
            for perm in matchings:
                wt = prod(h_grid[v] for v in perm)
                mass += wt
                for v in perm:
                    p_grid[v] += wt
            p_grid = {v: z/mass for v, z in p_grid.items()}
            panels += 1
            records = []
            for i, x in enumerate(y):
                c, logh, phi, orig, d, grouped = data[x]
                sums = {s: sum(p_grid[v] for v in hits[i, s]) for s in t}
                assert all(sums[1 << j] == 1 for j in range(m))
                post = {s: log(a) for s, a in sums.items()}
                W = (m-1)*L+post[t[-1]]
                T = {s: (m-s.bit_count())*L+post[t[-1]]-post[s] for s in t}
                eps = max(abs(T[s]-phi[s]) for s in t)
                assert T[t[-1]] == 0
                for rho, family in groupings(m):
                    estim = lines(m, post, family)
                    target = grouped[rho]
                    joined = [s for s in rho if s.bit_count() > 1]
                    if len(joined) <= 1:
                        block = joined[0] if joined else 1
                        near(W-envelope(estim, 0)-(m-len(rho))*L, T[block])
                    for alpha in breaks(target, L) | breaks(estim, L):
                        true_curve = logh - envelope(target, alpha) - (m-len(rho))*(L-alpha)
                        estimate = W - envelope(estim, alpha) - (m-len(rho))*(L-alpha)
                        le(abs(estimate-true_curve), (m+1)*eps + (comb(m, 2)+m-1)*d)
                        intervals += 1
                for s in t:
                    inverse[s] += prob*exp(phi[s]-T[s])/n
                    readouts += 1
                gap = best(fam, c)-best([z for z in fam if all(a == 1 for _, a in z)], c)
                positive_gap += gap > 1e-8
                strict_gap = max(strict_gap, gap)
                records.append((W-logh, c, orig))
            for k, line in enumerate(fam):
                V = [exp(r + price(line, c)) for r, c, _ in records]
                for a in subsets:
                    fixed[k, a] += prob*prod(V[i] for i in a)
                    comparisons += 1
                gen[k] += prob*prod(1+.37*v for v in V)
            for a in subsets:
                alpha = log(n/len(a))
                adaptive[a] += prob*exp(fsum(records[i][0]+envelope(records[i][2], alpha)
                                             for i in a))
        for k, line in enumerate(fam):
            lb = fsum(x for _, x in line)
            le(gen[k], exp(lb*n*.37**(1/lb)))
            for a in subsets:
                le(fixed[k, a], (n**len(a)/factorial(len(a)))**(lb-1))
        for s in t:
            q = m-s.bit_count()+1
            le(inverse[s], (0, 1, 2, 5, 15)[q])
        for a in subsets:
            le(adaptive[a], exp(len(a)*(m*log(m)+1))*(n**len(a)/factorial(len(a)))**(m-1))
    assert positive_gap and strict_gap > 0.7
    print("真表", panels, "固定覆盖子集项", comparisons, "换锚及合并列", readouts,
          "全曲线交点", intervals, "严格分数收益最大值", round(strict_gap, 9))


def synthetic_curve_test():
    """Full interval, exact rational vertices, independent of the binary data."""
    count = zero = 0
    for m in (3, 4):
        t = nonempty(m)
        for k in range(120):
            if k % 2:
                c = {s: sum(((x*71+k) % 13)-3 for x in t if x & s == x) for s in t}
            else:
                c = {s: sum((x*19+k) % 11 for x in t if x & s == x) -
                     (s.bit_count()-1)*(k % 17) for s in t}
            b = best(covers(m), c)
            p = {s: best(restricted(m, s), c)-b for s in t}
            d = crossing(m, c)
            zero += d == 0
            for _, family in groupings(m):
                orig, proxy = lines(m, c, family), lines(m, p, family)
                for alpha in breaks(orig, 50) | breaks(proxy, 50):
                    gap = envelope(proxy, alpha) + b - envelope(orig, alpha)
                    le(-m*(m-2)*d/2, gap, 2e-9)
                    le(gap, (comb(m, 2)+m-1)*d, 2e-9)
                    count += 1
    assert zero >= 120
    print("独立集合函数的整段交点", count, "无交叉亏损函数", zero,
          "二至四列极点数", [len(vertices(m)) for m in range(2, 5)])


def order_test():
    """Check all ranks, both directions, ties and strictly open thresholds."""
    bands = count = 0
    for n in range(1, 18):
        for seed in range(7):
            truth = [(i*i + seed*i + 4) % 11 for i in range(n)]
            guess = [x + ((seed+i)**3 % 5)-2 for i, x in enumerate(truth)]
            errors = sorted((abs(x-y) for x, y in zip(truth, guess)), reverse=True)
            real = sorted(truth, reverse=True)
            obs = sorted(guess, reverse=True)
            for a, eps in enumerate(errors, start=1):
                for k in range(a-1, n-a+1):
                    assert real[k+a-1]-eps <= obs[k] <= real[k-a+1]+eps
                    bands += 1
                for v in range(-5, 16):
                    assert (sum(x > v+eps for x in real)-(a-1) <= sum(y > v for y in obs)
                            <= sum(x > v-eps for x in real)+(a-1))
                    count += 1
    print("全部名次带", bands, "开阈值频率", count)


def sequential_test():
    """Explicit conditional density in NFC5. Exact rational checks at every node."""
    nodes = leaves = bounds = 0
    for m, a in ((2, 2), (3, 2), (3, 3), (4, 2)):
        _, mu, h = law(m)
        edges = tuple((s, v) for s in nonempty(m) for v in product(range(a), repeat=s.bit_count()))
        edges_in = {(j, i): tuple((s, v) for s, v in edges if j in bits(s)
                                  and v[bits(s).index(j)] == i)
                    for j in range(m) for i in range(a)}
        initial = {(s, v): F(a, (a*m)**len(v)) for s, v in edges}
        total = a*((1+F(1, m))**m - 1)
        assert sum(initial.values()) == total
        acc = []
        holder = []
        positions = tuple(product(range(m), range(a)))
        # Every full alignment has its own row-adaptive exact fractional cover.
        align = tuple(tuple(zip(range(a), *sigma))
                      for sigma in product(permutations(range(a)), repeat=m-1))
        atoms = {(s, v): tuple((j, i) for j, i in zip(bits(s), v)) for s, v in edges}
        prior_prefix = {(s, j): s & ((1 << j)-1) for s in nonempty(m) for j in bits(s)}
        weight = sqrt(2)/2

        def visit(k, x, w, z, density):
            nonlocal nodes, leaves, bounds
            if k == len(positions):
                leaves += 1
                densities = {(s, v): h[s][tuple(x[p] for p in atoms[s, v])] for s, v in edges}
                for ev in edges:
                    assert w[ev]*prod(z[p] for p in atoms[ev]) == initial[ev]*densities[ev]
                acc.append(float(density))
                F_s = {}
                for s in nonempty(m):
                    F_s[s] = sum(prod(densities[s, v] for v in zip(range(a), *perm))
                                 for perm in product(permutations(range(a)),
                                                     repeat=s.bit_count()-1))
                mu_x = prod(mu[j][x[j, i]] for j, i in positions)
                # Convex combination of an all-but-one cover with the full set.
                term = prod(float(F_s[s])**(weight/(m-1))
                            for s in nonempty(m) if s.bit_count() == m-1)
                holder.append(float(mu_x)*term*float(F_s[(1 << m)-1])**(1-weight))
                cost = {ev: log(densities[ev]) + (1-len(ev[1]))*log(a) for ev in edges}
                cap = log(prod(z.values())) + a*(m*log(m)+float(total)/a/e)
                for perm in align:
                    val = 0.
                    for v in perm:
                        c = {s: cost[s, tuple(v[j] for j in bits(s))] for s in nonempty(m)}
                        val += best(covers(m), c)
                    le(val, cap)
                    bounds += 1
                return
            nodes += 1
            j, i = positions[k]
            use = edges_in[j, i]
            branches = []
            zmean = F()
            for value in range(2):
                nx = {**x, (j, i): value}
                nw = w.copy()
                for s, v in use:
                    prev = prior_prefix[s, j]
                    read = tuple(nx[p] for p in atoms[s, v] if p[0] < j)
                    nw[s, v] *= h[prev | (1 << j)][read+(value,)] / h[prev][read]
                norm = sum(nw[e] for e in use) / sum(w[e] for e in use)
                zmean += mu[j][value]*norm
                for ev in use:
                    nw[ev] /= norm
                assert sum(nw.values()) == total
                branches.append((nx, nw, {**z, (j, i): norm}, density*mu[j][value]*norm))
            assert zmean == 1
            for args in branches:
                visit(k+1, *args)

        visit(0, {}, initial, {}, F(1))
        near(fsum(acc), 1.)
        lb = 1+weight/(m-1)
        le(fsum(holder), factorial(a)**(m-lb))
    print("逐槽有理分支", nodes, "完整叶", leaves, "逐排列自选覆盖", bounds,
          "另验非有理权 Hölder")


def edge_sum(b, axis, n):
    out = [0]*n
    for v, mass in b.items():
        out[v[axis]] += mass
    return out


def kl(x, y):
    return fsum(float(w)*log(w/y[k]) for k, w in x.items() if w)


def tv(x, y):
    return sum(abs(x[k]-y[k]) for k in x)/2


def normalize(b, j, n):
    marginal = edge_sum(b, j, n)
    return {v: mass/(marginal[v[j]]*n) for v, mass in b.items()}


def rebalance(b, m, n):
    """Compute the product repair from original axis marginals, without access to q."""
    exact = isinstance(next(iter(b.values())), F)
    u = F(1, n) if exact else 1/n
    repair = b.copy()
    value = 0
    for j in range(m):
        s = edge_sum(b, j, n)
        plus = [max(a-u, 0) for a in s]
        minus = [max(u-a, 0) for a in s]
        d = sum(plus)
        value += sum(abs(a-u) for a in s)/2
        if exact:
            assert d == sum(minus)
        if d == 0 or (not exact and d < 5e-15):
            continue
        lost = defaultdict(F if exact else float)
        for v, mass in repair.items():
            lost[v[:j]+v[j+1:]] += mass*plus[v[j]]/s[v[j]]
        repair = {v: mass*min(u, s[v[j]])/s[v[j]] +
                  lost[v[:j]+v[j+1:]]*minus[v[j]]/d for v, mass in repair.items()}
    for j in range(m):
        for x in edge_sum(repair, j, n):
            if exact:
                assert x == u
            else:
                near(x, u)
    le(tv(b, repair), value)
    return repair, value


def scaling_test():
    steps = sweeps = rational = repairs = 0
    max_slack_ratio = 0.
    for m, n in ((2, 3), (3, 2), (3, 3), (4, 2), (4, 3), (5, 2), (6, 2)):
        cells = tuple(product(range(n), repeat=m))
        S = sum(j*j for j in range(m))
        for seed in range(1, 5):
            # Translation invariance under adding the same letter gives an exact
            # balanced table. Multiplication by positive slot factors obscures it.
            true_w = {v: 1+(50+seed)*int(len(set(v)) == 1)+
                      sum((j+1)*((seed*v[j]-seed*v[0]+j) % n) for j in range(m))
                      for v in cells}
            altered_w = {v: a*(100+(v[-1]-v[0]) % n) for v, a in true_w.items()}
            q = {v: F(a, sum(altered_w.values())) for v, a in altered_w.items()}
            true_q = {v: F(a, sum(true_w.values())) for v, a in true_w.items()}
            assert all(x == F(1, n) for j in range(m) for x in edge_sum(q, j, n))
            kernel = {v: a*prod(1+((j+1+seed)*(x+2)+seed) % 7 for j, x in enumerate(v))
                      for v, a in altered_w.items()}
            omega = log(max(kernel.values())/min(kernel.values()))
            A = 2*omega**2*S
            b0 = normalize({v: F(x) for v, x in kernel.items()}, m-1, n)
            repaired0, err0 = rebalance(b0, m, n)
            rational += 1
            le(kl(repaired0, b0), 2*omega*err0)
            delta = log(1+(n-1)/100)
            le(kl(true_q, q), delta**2/2)
            uniform = {v: F(1, n**m) for v in cells}
            base = kl(uniform, true_q)
            le(kl(uniform, q)-base, min(2*delta, delta**2/2+delta*sqrt(2*base)))
            q = {v: float(x) for v, x in q.items()}
            b = {v: float(x) for v, x in b0.items()}
            d = kl(q, b)
            le(d, omega**2/8)
            certs = []
            for t in range(24):
                le(d, A/(t+16*S))
                repaired, err = rebalance(b, m, n)
                cert = 2*omega*err
                certs.append(cert)
                le(d+kl(b, q), cert)
                near(kl(repaired, b), kl(repaired, q)+d)
                le(kl(repaired, b), cert)
                near(kl(uniform, b), kl(uniform, q)+d)
                repairs += int(err > 1e-11)
                old = d
                cascade = 0.
                for j in range(m):
                    updated = normalize(b, j, n)
                    marg = edge_sum(b, j, n)
                    v = fsum(abs(a-1/n) for a in marg)/2
                    cascade += (m-j-1)*v
                    near(tv(updated, b), v)
                    new_d = kl(q, updated)
                    near(d-new_d, -fsum(log(n*a) for a in marg)/n)
                    le(2*v*v, d-new_d)
                    b, d = updated, new_d
                    steps += 1
                le(err, cascade)
                le(cert**2/A, old-d)
                if old-d > 1e-9:
                    max_slack_ratio = max(max_slack_ratio, cert**2/(A*(old-d)))
                sweeps += 1
            for t in range(1, 13):
                le(min(certs[t:2*t]), A/sqrt(t*(t+16*S)))
    assert max_slack_ratio > 0
    print("有理修复", rational, "整轮", sweeps, "单轴更新", steps, "非平凡修复", repairs,
          "最大 E²/(A ΔD)", round(max_slack_ratio, 8))


def controls():
    # Kinematic and scale checks only. The geometric spectrum is illustrative.
    old_aspect = F(4)
    for x in (1, 3, 17, 120):
        previous = 0.
        for k in (4, 16, 64, 256):
            E = 2*k*asinh(sin(pi/(k*x)))
            assert previous < E*x < 2*pi
            previous = E*x
        le(2*pi-previous, 4e-4)
    for j in (0, 6, 12, 24):
        size = 2**j
        assert size*F(1, size) == 1
        aspect = F(3, size)
        assert 0 < aspect < old_aspect
        old_aspect = aspect
        z = fsum(exp(-float(F(r, size))*size) for r in range(100))
        near(z, 1/(1-exp(-1)))
    assert old_aspect < F(1, 10**6)
    print("物理边界的算术对照通过，未模拟 Wilson 场")


def main():
    if not __debug__:
        raise RuntimeError("复算需要启用断言")
    cli = ArgumentParser()
    cli.add_argument("--lean", action="store_true")
    opts = cli.parse_args()
    panel_test()
    synthetic_curve_test()
    order_test()
    sequential_test()
    scaling_test()
    controls()
    if opts.lean:
        verify_lean()


if __name__ == "__main__":
    main()

