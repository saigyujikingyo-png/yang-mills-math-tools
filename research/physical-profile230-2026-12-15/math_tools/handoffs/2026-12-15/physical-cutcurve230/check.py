"""NCQ230. Finite deterministic audits, no production Wilson sampling."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import exp, isqrt, log, prod
from pathlib import Path
import os
import re
import subprocess


def verify_lean():
    release = "leanprover/lean4:v4.32.0"
    here = Path(__file__).resolve().parent
    roots = [Path(os.getenv("VERIFIED_CORE", "."))]
    roots.extend(p/"VerifiedCore" for p in (*here.parents, Path.cwd(), *Path.cwd().parents))
    for root in roots:
        toolchain = root/"lean-toolchain"
        if toolchain.is_file() and toolchain.read_text().strip() == release:
            libs = sorted((root/".lake/packages").glob("*/.lake/build/lib/lean"))
            if any((p/"Mathlib/Tactic/Ring.olean").is_file() for p in libs):
                break
    else:
        raise RuntimeError("请用 VERIFIED_CORE 指向含 Lean 4.32.0 与 Mathlib 缓存的 VerifiedCore")
    file = here/"Audit.lean"
    src = file.read_text()
    assert not re.search(r"\b(axiom|unsafe|native_decide|admit|sorry|opaque|set_option)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    assert names == re.findall(r"^#print axioms CutCurve230\.(\w+)", src, re.M)
    assert len(names) == len(set(names)) == 38
    proc = subprocess.run(["elan", "run", release, "lean", "-j2", "-DwarningAsError=true",
                           str(file)], cwd=here, env=dict(os.environ,
                           LEAN_PATH=os.pathsep.join(str(p.resolve()) for p in libs)),
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    reports = re.findall(r"'CutCurve230\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    reports += [(name, "") for name in re.findall(
        r"'CutCurve230\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(name for name, _ in reports) == sorted(names), proc.stdout
    assert all(not deps or set(deps.split(", ")) <=
               {"propext", "Classical.choice", "Quot.sound"} for _, deps in reports)
    print("Lean 4.32.0 警告及逐名公理核查", len(names))


def parts(s):
    if not s:
        yield ()
        return
    a, rest = s[:1], s[1:]
    for r in parts(rest):
        yield (a,)+r
        for j, x in enumerate(r):
            yield tuple(sorted(r[:j]+(a+x,)+r[j+1:]))


def subsets(s):
    return tuple(a for k in range(len(s)+1) for a in combinations(s, k))


def marginal_table(p):
    u = tuple(range(len(next(iter(p)))))
    table = {}
    for b in subsets(u):
        mass = defaultdict(F)
        for x, value in p.items():
            mass[tuple(x[j] for j in b)] += value
        for x in p:
            table[x, b] = mass[tuple(x[j] for j in b)]
    return table


def test_law(q):
    wt = {x: (3 + sum((j+1)*b for j, b in enumerate(x)) +
              9*(sum(x) % 2 == 1) + 5*(x[0] == x[-1])) for x in product(range(2), repeat=q)}
    return {x: F(v, sum(wt.values())) for x, v in wt.items()}


def scale(k, n, q, full):
    a = {v: float(w) for v, w in k.items()}
    for _ in range(300):
        for j in range(q if full else 1):
            u = [0.0]*n
            for v, w in a.items():
                u[v[j]] += w
            for v in k:
                a[v] /= u[v[j]]
        if not full or max(abs(sum(a[v] for v in k if v[j] == i)-1.)
                           for i in range(n) for j in range(q)) < 1e-12:
            return a
    raise ArithmeticError("缩放残差未过线")


def scaled_checks():
    panels = entries = identities = 0
    worst = 0.
    for q, n in ((3, 2), (3, 3), (4, 2)):
        p = test_law(q)
        u, d = tuple(range(q)), tuple(range(n))
        pm = marginal_table(p)
        pis = tuple(parts(u))
        logp = {h: log(w) for h, w in pm.items()}
        vset = tuple(product(d, repeat=q))
        L = log(n)
        src = {v: {i: tuple(j for j in u if v[j] == i) for i in set(v)} for v in vset}
        phi, bonus = {}, {}
        for x in p:
            phi[x] = min(log(p[x]) - sum(logp[x, b] for b in pi) +
                         (q-len(pi))*L for pi in pis)
            bonus[x] = max(0., max(logp[x, a]+logp[x, b] -
                            logp[x, tuple(sorted(set(a+b)))] -
                            logp[x, tuple(sorted(set(a) & set(b)))]
                            for a in subsets(u) for b in subsets(u) if set(a) & set(b)))
        expected = F()
        a_risk = [0., 0.]
        for rows in product(p, repeat=n):
            mass = prod(p[x] for x in rows)
            k = {v: p[tuple(rows[i][j] for j, i in enumerate(v))] for v in vset}
            f = {v: k[v]/(n**(len(src[v])-1) *
                          prod(pm[rows[i], b] for i, b in src[v].items())) for v in vset}
            expected += mass*sum(f.values())/n
            for mode in (0, 1):
                b = scale(k, n, q, full=(mode == 0))
                h = b if mode == 0 else {v: n**(1-q) for v in k}
                err = sum(h[v]*log(h[v]/b[v]) for v in k)/n
                assert err >= -1e-11
                c = []
                for i, x in enumerate(rows):
                    lam = defaultdict(float)
                    for v in k:
                        if i in src[v]:
                            lam[src[v][i]] += h[v]
                    for j in u:
                        assert abs(sum(a for block, a in lam.items() if j in block)-1) < 1e-10
                    c.append(log(p[x]) - sum(w*logp[x, block] for block, w in lam.items())
                             + (q-sum(lam.values()))*L)
                    assert c[-1] >= phi[x]-q*(q-1)*bonus[x]/2-1e-9
                jhat = [log(b[(i,)*q])+(q-1)*L for i in d]
                risk = sum(abs(v-phi[x]) for v, x in zip(jhat, rows))/n
                a_risk[mode] += float(mass)*(risk-err)
                rhs = sum(c)/n + sum(h[v]*log(h[v]/float(f[v])) for v in k)/n - err
                worst = max(worst, abs(sum(jhat)/n-rhs))
                assert worst <= 2.e-9
                assert sum(jhat)/n >= sum(c)/n-log(sum(f.values())/n)-err-2.e-9
                identities += 1
            panels += 1
            entries += len(vset)
        count = sum(F(prod(range(n-r+1, n)), n**(r-1))
                    for pi in pis for r in [len(pi)] if r <= n)
        assert expected == count <= len(pis)
        assert all(v < 2*q*(1+log(q*len(pis)/log(2))) for v in a_risk)
    print("缩放及带残差表", panels, "批，", entries, "个格，", identities,
          "条恒等式，最大浮点残差", f"{worst:.2g}")


def repair_checks():
    cnt = slots = corrected = 0
    for q in (2, 3, 4):
        for n in (2, 3):
            for trial in range(6):
                rows = tuple(product(range(n), repeat=q))
                k = {v: F(1 + (11*sum((j+1)*(1+i)**2 for j, i in enumerate(v)) +
                               9*trial + prod(v)) % 19) if trial else F(1) for v in rows}
                def masses(t):
                    return {(j, i): sum(t[v] for v in rows if v[j] == i)
                            for j in range(q) for i in range(n)}
                m = masses(k)
                b = {v: w/m[0, v[0]] for v, w in k.items()}
                s = masses(b)
                t = {v: b[v]*prod(min(1, 1/s[j, i]) for j, i in enumerate(v)) for v in rows}
                d = n-sum(t.values())
                r = {z: 1-mass for z, mass in masses(t).items()}
                h = {v: t[v]+(prod(r[j, i] for j, i in enumerate(v))/d**(q-1)
                             if d else 0) for v in rows}
                assert set(masses(h).values()) == {F(1)}
                assert 0 <= sum(abs(h[v]-b[v]) for v in rows) <= 2*d
                assert d <= sum(max(0, w-1) for w in s.values())
                delta = {v: F((sum(v)+trial) % 3 - 1, 100) for v in rows}
                gap = sum(delta[(i,)*q] for i in range(n))-sum(h[v]*delta[v] for v in rows)
                assert abs(gap) <= F(2*n, 100)
                corrected += int(d > 0)
                cnt += 1
                slots += n*q
    print("缩放的有理边缘修复", cnt, "张表，", slots, "个槽，非零修复", corrected, "次")


def solve_flow(c, m, L):
    graph = defaultdict(dict)
    s, t = "s", "t"
    def edge(i, j, value):
        graph[i][j], graph[j][i] = value, 0
    for interval, cap in c.items():
        edge(s, interval, cap)
        for j in range(*interval):
            edge(interval, j, sum(c.values())+1)
    for j in range(m-1):
        edge(j, t, L)
    while True:
        queue, prev = [s], {s: None}
        for a in queue:
            for b, value in graph[a].items():
                if value and b not in prev:
                    queue.append(b)
                    prev[b] = a
        if t not in prev:
            break
        i = t
        while i != s:
            graph[prev[i]][i] -= 1
            graph[i][prev[i]] += 1
            i = prev[i]
    return {(e, j): graph[j][e] for e in c for j in range(*e)}


def flow_checks():
    m, n = 4, 3
    gaps = tuple(range(m-1))
    edges = tuple(combinations(range(m), 2))
    h = defaultdict(F)
    # Marginals equal one. The supports include repeated and separated positions.
    for v in ((0, 0, 1, 0), (0, 1, 0, 1), (1, 0, 0, 1),
              (1, 2, 2, 0), (2, 1, 2, 2), (2, 2, 1, 2)):
        h[v] += F(1, 3)
    for i in range(n):
        h[(i,)*m] += F(1, 3)
    tests = layers = 0
    for i in range(n):
        lam = defaultdict(F)
        for v, value in h.items():
            if i in v:
                lam[tuple(j for j in range(m) if v[j] == i)] += value
        assert all(sum(w for a, w in lam.items() if j in a) == 1 for j in range(m))
        extra = sum(w*sum(k+1 < l for k, l in zip(a, a[1:])) for a, w in lam.items())
        y = {(a, b): sum(w for v, w in lam.items() if all(j in v for j in range(a, b+1)))
             for a, b in edges}
        x = [y[j, j+1] for j in gaps]
        assert sum(x)+extra == m-sum(lam.values())
        for cs in product(range(3), repeat=len(edges)):
            c = dict(zip(edges, cs))
            for L in (1, 2):
                f = solve_flow(c, m, L)
                cut = lambda a: L*len(a)+sum(c[e] for e in edges if not set(range(*e)) <= set(a))
                best = min(map(cut, subsets(gaps)))
                assert sum(f.values()) == best
                cost = L*(extra+sum(x)) + sum(c[e]*(1-y[e]) for e in edges)
                slices = sum(F(cut([j for j in gaps if x[j] > F(k, 3)]), 3) for k in range(3))
                assert cost >= slices >= best
                slack_a = sum((L-sum(f.get((e, j), 0) for e in edges))*x[j] for j in gaps)
                slack_b = sum((c[e]-sum(f[e, j] for j in range(*e)))*(1-y[e]) for e in edges)
                slack_c = sum(w*(x[j]-y[e]) for (e, j), w in f.items())
                assert min(slack_a, slack_b, slack_c) >= 0
                assert cost-best == L*extra+slack_a+slack_b+slack_c
                assert cost-best >= (c[0, m-1]-(m-1)*L)*(1-h[(i,)*m])
                tests += 1
                layers += 3
    print("区间流及全部松弛项", tests, "组，阈值分层", layers, "层")


def clip_checks():
    count = 0
    for a, b, d, r in product(range(-2, 5), repeat=4):
        for L in range(1, 5):
            phi = min(2*L, L+a, L+b, L+a+b-d-r, a+b-d)
            ans = max(0, min(L, a)+min(L, b)-phi)
            assert ans == max(0, d-max(0, a-L)-max(0, b-L)+max(0, r-L))
            count += 1
    panel = coarser = 0
    for q in (3, 4):
        p = test_law(q)
        d = tuple(range(q))
        m = marginal_table(p)
        for x in p:
            J = {pi: p[x]/prod(m[x, b] for b in pi) for pi in parts(d)}
            for n in (2, 7, 31):
                co = {pi: [r for r in J if all(any(set(b) <= set(c) for c in r) for b in pi)
                           and pi != r] for pi in J}
                ph = {pi: min([J[pi]]+[J[r]*n**(len(pi)-len(r)) for r in co[pi]]) for pi in J}
                for pi in J:
                    assert ph[pi] == min([J[pi]]+[ph[r]*n**(len(pi)-len(r)) for r in co[pi]])
                    coarser += 1
                for i, j in combinations(d, 2):
                    a, b, inner = (i,), (j,), tuple(range(i+1, j))
                    o = d[:i]+d[j+1:]
                    key = lambda *s: tuple(sorted(t for t in (*s, o) if t))
                    r0, ra, rb, rab = key(a+inner+b), key(a, inner+b), key(a+inner, b), key(a, inner, b)
                    eD = m[x, a+inner+b]*m[x, inner]/(m[x, a+inner]*m[x, inner+b])
                    assert J[ra]*J[rb] == eD*J[r0]*J[rab]
                    if ph[ra] == J[ra] and ph[rb] == J[rb]:
                        assert eD <= ph[ra]*ph[rb]/(ph[r0]*ph[rab])
                    if ph[r0] == J[r0] and ph[rab] == J[rab]:
                        assert eD >= ph[ra]*ph[rb]/(ph[r0]*ph[rab])
                    panel += 1
    print("两端遮挡恒等式", count, "次，合并递推", coarser, "项，区间单侧检验", panel, "项")


def swap_checks():
    q = 3
    p = test_law(q)
    m = marginal_table(p)
    count = 0
    for x in p:
        a = b = c = F()
        for u, v in product(p, repeat=2):
            ua, vb = (x[0], u[1], u[2]), (v[0], v[1], x[2])
            xa, xb, xab = (u[0], x[1], x[2]), (x[0], x[1], v[2]), (u[0], x[1], v[2])
            ra = p[xa]*p[ua]/(p[x]*p[u])
            rb = p[xb]*p[vb]/(p[x]*p[v])
            rc = p[xab]*p[ua]*p[vb]/(p[x]*p[u]*p[v])
            assert ra*rb/rc == p[xa]*p[xb]/(p[x]*p[xab])
            a += p[u]*p[v]*ra
            b += p[u]*p[v]*rb
            c += p[u]*p[v]*rc
            count += 1
        assert a == m[x, (0,)]*m[x, (1, 2)]/p[x]
        assert b == m[x, (2,)]*m[x, (0, 1)]/p[x]
        assert c == m[x, (0,)]*m[x, (1,)]*m[x, (2,)]/p[x]
        assert c/(a*b) == p[x]*m[x, (1,)]/(m[x, (0, 1)]*m[x, (1, 2)])
    print("两次单换与同时换", count, "个有理三根组合")


def fractional_checks():
    n = 3
    d = tuple(range(n))
    support = ((0, 0, 1), (0, 1, 0), (1, 0, 0),
               (1, 2, 2), (2, 1, 2), (2, 2, 1))
    assert all(sum(v[j] == i for v in support) == 2 for j in d for i in d)
    k = {v: F(1) if len(set(v)) == 1 or v in support else F(1, 10**10)
         for v in product(d, repeat=n)}
    count = 0
    for a, b in product(permutations(d), repeat=2):
        if a != d or b != d:
            assert prod(k[i, a[i], b[i]] for i in d) <= F(1, 10**10)
            count += 1
    assert prod(2*k[v] for v in support) == 2**6
    # A finite, strictly positive bridge for every visible triple.
    bits = tuple(product(range(2), repeat=2))
    w = {}
    for v in k:
        z = {a: 3 + (1+sum(v))*a[0] + 4*a[1]+(v[1]+7)*(a[1] == a[0]) for a in bits}
        for a in z:
            w[v, a] = k[v]*z[a]/sum(z.values())
    bridge = strict = 0
    for j, l in product(d, repeat=2):
        upper = F()
        for x in product(bits, repeat=3):
            source = prod(w[(i,)*3, x[i]] for i in d)
            raw = prod(2*w[v, (x[v[j]][0], x[v[l]][1])] for v in support)/source**2
            r = source**2*raw/(2**6)
            scale_int = 10**18
            y = isqrt(r.numerator*scale_int**2//r.denominator)
            assert F(y, scale_int)**2 <= r < F(y+1, scale_int)**2
            upper += F(y+1, scale_int)
            bridge += 1
        assert upper <= 1
        strict += int(upper < 1)
    print("压过全部", count, "个非恒等排列的分数表，正桥", bridge, "项，严格上界", strict, "组")


def trace_checks():
    cases = panels = 0
    for N in (2, 3, 4):
        d = range(N)
        eps = F(1, N**9)
        states = tuple(product(d, repeat=2))
        labels = tuple(product(d, repeat=3))
        for high in (False, True):
            def weight(a, b, m):
                (u, x), (v, y), (s, t, z) = a, b, m
                good = (u, v) == (s, t) and (not high or (x+y+u*v-z) % N == 0)
                return F(1) if good else eps
            flat = {(a, b): sum(weight(a, b, m) for m in labels)
                    for a in states for b in states}
            assert len(set(flat.values())) == 1
            value = flat[states[0], states[0]]
            assert sum(flat[a, a]/(N**2*value) for a in states) == 1
            for m in labels:
                total = sum(weight(a, b, m) for a in states for b in states)
                aligned_a, aligned_b = (m[0], 0), (m[1], (m[2]-m[0]*m[1]) % N)
                row = sum(weight(aligned_a, b, m) for b in states)
                col = sum(weight(a, aligned_b, m) for a in states)
                r = 1 if high else N
                assert total == N*r+(N**4-N*r)*eps
                assert row == col == r+(N**2-r)*eps
                if high:
                    assert total/(row*col) > F(9*N, 10)
                else:
                    assert 1 <= total/(row*col) < F(11, 10)
                cases += 1
            triples = tuple(((i, i), (i, i, (2*i+i*i) % N), (i, i)) for i in d)
            for i, j, l in product(d, repeat=3):
                assert weight(triples[i][0], triples[l][2], triples[j][1]) == (
                    1 if i == j == l else eps)
                panels += 1
    print("严格正、秩一普通传递的条件表", cases, "张，共用配对表", panels, "格")


def projection_checks():
    support = ((0, 0, 1), (0, 1, 0), (1, 0, 0),
               (1, 2, 2), (2, 1, 2), (2, 2, 1))
    labels = range(3)
    half_assignments = tuple(set(permutations((0, 0, 1, 1, 2, 2))))
    assert len(half_assignments) == 90
    tests = strict = 0
    for u in product(range(2), repeat=3):
        # The table contains square roots of positive two-state weights.
        root = tuple(tuple(1+(z+1)*(1+u[v[0]])+sum((j+1)*i for j, i in enumerate(v))
                           for z in (0, 1)) for v in support)
        projected_sq = prod(a*a+b*b for a, b in root)
        for assign in half_assignments:
            joined = sum(prod(root[t][x[l]] for t, l in enumerate(assign))
                         for x in product(range(2), repeat=3))
            paired = 1
            for i in labels:
                r, s = (t for t, l in enumerate(assign) if l == i)
                paired *= sum(root[r][z]*root[s][z] for z in (0, 1))
            assert joined == paired and joined**2 <= projected_sq
            strict += int(joined**2 < projected_sq)
            tests += 1
    assert strict > 0
    tail = 0
    for z in (F(0), F(1, 2), F(1), F(4), F(9), F(35, 2), F(36)):
        term = [F(1)]
        for r in range(80):
            term.append(term[-1]*z/((r+1)*(r+2)))
        for r in range(1, 31):
            rho = z/((r+1)*(r+2))
            if rho < 1:
                assert sum(term[r:]) <= term[r]/(1-rho)
                tail += 1
    print("先积一色及三个配对因子", tests, "组，严格增益", strict, "组，级数余项", tail, "项")


def main():
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("请启用断言")
    scaled_checks()
    repair_checks()
    flow_checks()
    clip_checks()
    swap_checks()
    fractional_checks()
    trace_checks()
    projection_checks()
    if args.lean:
        verify_lean()


if __name__ == "__main__":
    main()
