"""第 226 轮 DRP 离线复算。正表和离散群为有理数，熵、谱乘子和色散另作浮点核验。"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import asinh, comb, cos, exp, floor, log, pi, prod, sin, sqrt
from pathlib import Path
from random import Random
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
C = Counter()
B = range(2)
D = range(4)
RNG = Random(22620261227)


def lean():
    core = HERE.parents[3] / "VerifiedCore"
    version = (core / "lean-toolchain").read_text().strip()
    assert version == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert any((p / "Mathlib").is_dir() for p in libs)
    src = (HERE / "Audit.lean").read_text()
    assert not re.search(r"\b(sorry|admit|unsafe|partial|axiom)\b", src)
    names = re.findall(r"^theorem (\w+)", src, re.M)
    tags = re.findall(r"^#print axioms Returns226\.(\w+)", src, re.M)
    assert names and len(names) == len(set(names)) and sorted(tags) == sorted(names)
    result = subprocess.run(
        ["elan", "run", version, "lean", "-j2", "-DwarningAsError=true", "Audit.lean"],
        cwd=HERE, env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(result.stdout, end="")
    result.check_returncode()
    found = re.findall(r"'Returns226\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    found += [(name, "") for name in re.findall(
        r"'Returns226\.(\w+)' does not depend on any axioms", result.stdout)]
    assert sorted(name for name, _ in found) == sorted(names)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in found)
    print(version, "已核引理", len(names))



def probability(n):
    a = [RNG.randint(1, 41) for _ in range(n)]
    return [F(i, sum(a)) for i in a]


def dot(p, x):
    return sum(i*j for i, j in zip(p, x, strict=True))


def close(a, b, tol=3e-11):
    assert abs(a-b) <= tol*(1+abs(a)+abs(b)), (a, b)


def score(t, x):
    return x-1-log(x) if x >= t else (1-1/t)*x-log(t)


def divergence(p, b):
    return sum(x*log(x/y) for x, y in zip(p, b, strict=True))


def marginals(mu):
    d = len(next(iter(mu)))
    sets = [tuple(i for i in range(d) if m >> i & 1) for m in range(1 << d)]
    mass = defaultdict(F)
    for z, w in mu.items():
        for m, subset in enumerate(sets):
            mass[m, tuple(z[i] for i in subset)] += w

    def info(z, a, b, c=0):
        def M(m):
            return mass[m, tuple(z[i] for i in sets[m])]
        return M(a | b | c)*M(c)/(M(a | c)*M(b | c))
    return info


def finite_tables():
    for _ in range(32):
        mu = dict(zip(product(B, repeat=4), probability(16), strict=True))
        info = marginals(mu)
        for z in mu:
            a = info(z, 3, 12)
            b = info(z, 1, 4)
            assert a*info(z, 2, 8, 5) == b*info(z, 2, 12, 1)*info(z, 8, 3, 4)
            C["原端信息链"] += 1
        for cap in (F(1), F(3, 2), F(3)):
            m = [[RNG.randrange(1, 17) for _ in D] for _ in D]
            pairs = {(i, j): (i & 1, i >> 1, j & 1, j >> 1) for i, j in product(D, repeat=2)}
            wt = {ij: mu[z]*F(RNG.randrange(9), 8)*int(info(z, 3, 12) <= cap)
                  for ij, z in pairs.items()}
            anti = sum(wt[i, j]*wt[k, h] for i, j, k, h in product(D, repeat=4)
                       if m[i][j]*m[k][h] <= m[i][h]*m[k][j])
            assert 2*cap**2*anti >= sum(wt.values())**4
            C["原四格下端"] += 1
        # W,K,G,D,B 五个号。外侧 D,B 可以互相耦合。
        wk = probability(4)
        mu = {}
        for w, k in product(B, repeat=2):
            gi, db = probability(2), probability(4)
            for g, a, b in product(B, repeat=3):
                mu[w, k, g, a, b] = wk[2*w+k]*gi[g]*db[2*a+b]
        info = marginals(mu)
        for z in mu:
            assert info(z, 4, 24, 3) == 1
            assert info(z, 4, 16, 9)*info(z, 4, 8, 1)*info(z, 4, 2, 25) == info(z, 4, 2, 1)
            C["框内外链"] += 1


def geometry():
    # 两轴坐标是横截面的位置。两个周期横轴的平移不改变归属。
    for m in (3, 5, 9, 13):
        def kind(v, a):
            x, t = v
            u = (x+(a == 0), t+(a == 1))
            if max(map(abs, v+u)) > m:
                return -1
            if any(abs(v[j]) == m and v[j] == u[j] for j in B):
                return 0
            return 1
        for x, t in product(range(-m-2, m+2), repeat=2):
            v = (x, t)
            for i, j in product(D, repeat=2):
                if i >= j:
                    continue
                vi = (x+(i == 0), t+(i == 1))
                vj = (x+(j == 0), t+(j == 1))
                sides = {kind(v, i), kind(v, j), kind(vi, j), kind(vj, i)}
                assert not {-1, 1} <= sides
                C["方框面分隔"] += 1
        for h in range(2, m):
            assert all(kind((0, t), a) == 1 for t in range(1, h) for a in (2, 3))
            assert kind((0, h), 2) == 1
            C["角口距离"] += 1


def reflection():
    # 两个镜像方向可各自依赖一只潜变量。四个角的事件条件于它们独立。
    for _ in range(24):
        r, s = probability(2), probability(2)
        t = [[F(RNG.randrange(1, 21), 21) for _ in B] for _ in B]
        T = defaultdict(F)
        for a, b, x, y in product(B, repeat=4):
            u = [t[i][j] for i, j in product((a, b), (x, y))]
            for z in product(B, repeat=4):
                T[z] += r[a]*r[b]*s[x]*s[y]*prod(v if i else 1-v for i, v in zip(z, u))
        assert sum(T.values()) == 1
        def one(p):
            return sum(w for z, w in p.items() if z[0])
        joint = (1, 1, 1, 1)
        assert T[joint] >= one(T)**4
        C["双向反射"] += 1
        alt = dict(zip(T, probability(16), strict=True))
        Q = {z: (1023*T[z]+alt[z])/1024 for z in T}
        V = {z: Q[z]*F(RNG.randint(3, 7), 8) for z in Q}
        tv = sum(abs(Q[z]-T[z]) for z in Q)/2
        for c, d in product((F(1, 2), F(1), F(2)), (F(1), F(2), F(4))):
            a = sum(max(0, V[z]-c*Q[z]) for z in V)
            b = sum(max(0, Q[z]-d*V[z]) for z in Q)
            lo = max(0, max(0, (one(V)-a)/c-tv)**4-tv-b)/d
            assert V[joint] >= lo
            C["可见子概率比较"] += 1
            C["其中非零余量"] += int(lo > 0)
    assert C["其中非零余量"] > 0


def stopped():
    # 真 K 和五根二态键的联合，逐层给原值，停下以后不计下一笔。
    n = 5
    paths = list(product(B, repeat=n))
    for _ in range(10):
        p = probability(2)
        law = [dict(zip(paths, probability(len(paths)), strict=True)) for _ in B]
        mix = {y: sum(p[k]*law[k][y] for k in B) for y in paths}
        def conditional(mu, z):
            w = [sum(a for y, a in mu.items() if y[:len(z)+1] == z+(x,)) for x in B]
            return tuple(a/sum(w) for a in w)
        for mode in B:
            b = {z: probability(2) if mode else conditional(mix, z)
                 for j in range(n) for z in product(B, repeat=j)}
            for cap in (0., .07, .5, 5.):
                neg, diff, ell, tr, plus, prob = F(0), F(0), 0., 0., 0., F(0)
                upper, negpart = F(0), 0.
                for k in B:
                    cond = {z: conditional(law[k], z) for z in b}
                    for y in paths:
                        wt = law[k][y]*p[k]
                        ratio, total, R = F(1), 0., F(1)
                        for j, x in enumerate(y):
                            z = y[:j]
                            total += divergence(cond[z], b[z])
                            R *= cond[z][x]/b[z][x]
                            if total <= cap:
                                ratio *= cond[z][x]/b[z][x]
                        Z = law[k][y]/mix[y]
                        if not mode:
                            assert R == Z
                        neg += wt/ratio
                        diff += wt*Z/R
                        ell += float(wt)*log(ratio)
                        tr += float(wt)*total
                        plus += float(wt)*log(R)
                        prob += wt*int(total <= cap and log(Z) > .6)
                        upper += wt*int(log(ratio) > .4)
                        upper += wt*int(log(Z/R) > .2)
                        negpart += float(wt)*max(0., -log(ratio))
                        C["可预见停止路径"] += 1
                assert neg == diff == 1 and ell <= cap+1e-12
                close(tr, plus)
                assert 0 <= prob <= upper and negpart <= 1/exp(1)+1e-12
                assert float(upper) <= exp(-.2)+(cap+negpart)/.4+1e-12
                C["停时及换预测"] += 1


def six_staples():
    # Q8 的单位四元数。用 2 的整数次幂表示 beta=log 2 的面权。
    Q8 = (-4, -3, -2, -1, 1, 2, 3, 4)
    def inner(x, y):
        return (x == y)-(x == -y)
    def kernel(staples):
        a = [F(2)**sum(inner(x, y) for y in staples) for x in Q8]
        return [v/sum(a) for v in a]
    t = F(1, 2**24)
    for _ in range(48):
        q = RNG.choice(Q8)
        b0 = kernel([q])
        w = [kernel([q]+RNG.choices(Q8, k=5)) for _ in D]
        pi = probability(4)
        p = [dot(pi, col) for col in zip(*w)]
        for b in (b0, p):
            tot, var = 0., F(0)
            for j in range(8):
                wt = [pi[i]*w[i][j]/p[j] for i in D]
                assert sum(wt) == 1
                raw = [b[j]/w[i][j] for i in D]
                r = b[j]/p[j]
                assert min(raw) >= t and dot(wt, raw) == r
                trial = [RNG.randint(-8, 8) for _ in D]
                g = [v-dot(wt, trial) for v in trial]
                signed = [x-y for x, y in zip(raw, g)]
                assert dot(wt, signed) == r
                assert dot(wt, [score(t, x) for x in signed])+1e-9 >= score(t, r)
                m = 1+log(1/b[j])
                v = m*(r-1)
                ev = dot(wt, [fee(m*(s-1)) for s in signed])
                assert score(t, r) <= 6*fee(v)+1e-12 and fee(v) <= ev+1e-12
                C["实键固定凸函数"] += 1
                C["正核与带号校正"] += 1
                C["其中切线延拓"] += int(min(signed) < 0)
                tot += float(p[j])*score(t, r)
                var += (p[j]-b[j])**2/b[j]
                # DRP22 在离散底下的零次预算，每个格以其质量代替密度。
                m2 = sum(pi[i]*w[i][j]**2 for i in D)
                assert m2 <= p[j]*max(v[j] for v in w)
            close(tot, divergence(p, b))
            assert tot <= var+1e-12
            C["校正取等和平方界"] += 1
    assert C["其中切线延拓"] > 0
    for j in range(2, 42):
        eta = F(1, 2**j)
        weights = [eta, 1-eta]
        rs = [1/(2*x) for x in weights]
        assert dot(weights, rs) == 1
        assert dot(weights, [(r-1)**2 for r in rs]) == 1/(4*eta*(1-eta))-1
        close(dot(weights, [score(eta, r) for r in rs]), log(2)+dot(weights, list(map(log, weights))))
        C["倒数平方反查"] += 1


def fee(x):
    return x*x/(1+abs(x))


def fixed_fee():
    assert 84*F(1, 96) == F(7, 8)
    assert (1+F(1, 192))*F(194, 193) == 1+F(1, 96)
    for j in range(-288, 289):
        r = 2.**(j/8)
        for a in (0., .5, 1., 3., 30.):
            m = 1+a+max(0., -log(r))
            assert r-1-log(r) <= 6*fee(m*(r-1))+1e-12
            x, y = m*(r-1), 2-a
            assert abs(fee(x)-fee(y)) <= abs(x-y)+1e-10
            C["大值截断标量"] += 1


def ring_heatbath():
    # 8 站非均匀正环。当前根在 0，已给 7，远框在 3 和 5。
    n = 8
    states = tuple(product(B, repeat=n))
    edges = [[[RNG.randint(1, 7)+8*(i == j) for i in B] for j in B] for _ in states[0]]
    mu = {z: prod(edges[i][z[i]][z[(i+1) % n]] for i in range(n)) for z in states}
    mass = sum(mu.values())
    def cond(z, i):
        h = [edges[(i-1) % n][z[(i-1) % n]][j]*edges[i][j][z[(i+1) % n]] for j in B]
        return [a/sum(h) for a in h]
    def proj(f, given):
        q, s = defaultdict(float), defaultdict(int)
        def key(z):
            return tuple(z[i] for i in given)
        for z in states:
            q[key(z)] += mu[z]*f[z]
            s[key(z)] += mu[z]
        return {z: q[key(z)]/s[key(z)] for z in states}
    def kernel(frozen):
        updates = {}
        for z in states:
            row = defaultdict(float)
            for c in D:
                coords = [i for i in range(c, n, 4) if i not in frozen]
                for vals in product(B, repeat=len(coords)):
                    y, a = list(z), .25
                    for i, x in zip(coords, vals):
                        y[i] = x
                        a *= cond(z, i)[x]
                    row[tuple(y)] += a
            close(sum(row.values()), 1.)
            updates[z] = row
        for z, row in updates.items():
            for y, val in row.items():
                close(mu[z]*val, mu[y]*updates[y][z])
                C["着色细平衡"] += 1
        return lambda f: {z: sum(a*f[y] for y, a in updates[z].items()) for z in states}
    def worst(f, g):
        return max(abs(f[z]-g[z]) for z in states)
    loc, far = (7,), (7, 3, 5)
    L, M, S = map(kernel, (loc, far, far+(0,)))
    cost, chi, sq = 0., 0., 0.
    posterior = {}
    for u in B:
        w = {z: cond(z, 0)[u] for z in states}
        b, p = proj(w, loc), proj(w, far)
        posterior[u] = p
        f = {z: (w[z]-b[z])/sqrt(b[z]) for z in states}
        t, x = L(f), M(f)
        assert worst(t, x) < 1e-12
        # 2 次时仍然逐场相同，3 次可真正依赖远处冻结。
        t2, x2 = L(t), M(x)
        assert worst(t2, x2) < 1e-12 and worst(L(t2), M(x2)) > 1e-7
        for a in (-7., -1., .5, 2., 3.):
            g = {z: (1-a)*f[z]+a*t2[z] for z in states}
            h = proj(g, far)
            for z in states:
                close(h[z], (p[z]-b[z])/sqrt(b[z]))
                C["原键自由时投影"] += 1
        for z in states:
            cost += mu[z]/mass*p[z]*log(p[z]/b[z])
            chi += mu[z]/mass*(p[z]-b[z])**2/b[z]
            sq += mu[z]/mass*t2[z]**2
    assert 0 < cost <= chi+1e-13 <= sq+2e-13
    # 冻结实得 0 后，倒数项与任一 (I-S) 校正都按同一资料投影。
    pri = {u: proj({z: cond(z, 0)[u] for z in states}, loc) for u in B}
    raw = {z: pri[z[0]][z]/cond(z, 0)[z[0]] for z in states}
    opt = {z: pri[z[0]][z]/posterior[z[0]][z] for z in states}
    assert worst(proj(raw, far+(0,)), opt) < 1e-12
    close(sum(mu[z]/mass*score(1e-6, opt[z]) for z in states), cost)
    trial = raw
    last = float('inf')
    for j in range(22):
        assert worst(proj(trial, far+(0,)), opt) < 1e-12
        fee = sum(mu[z]/mass*score(1e-6, trial[z]) for z in states)
        assert cost-1e-12 <= fee <= last+1e-12
        last = fee
        trial = S(trial)
        C["冻结实键迭代"] += 1
    print(f"正环 256 态  真熵 {cost:.10g}  条件平方 {chi:.10g}  二次校正上界 {sq:.10g}")


def clocks():
    for n in range(1, 27):
        for d in range(1, min(15, n+1)+1):
            ns = range(-n, n+1)
            a = [F(comb(2*n, n+i), 4**n) for i in ns]
            tail = sum(x for i, x in zip(ns, a) if abs(i) >= d)
            assert tail <= 2*exp(-d*d/n)+1e-15
            for j in range(13):
                theta = pi*j/24
                val = dot(a, [cos(2*i*theta) for i in ns])
                q = dot(a, [cos(2*i*theta) if abs(i) < d else 1 for i in ns])
                close(val, cos(theta)**(2*n))
                assert abs(val-q) <= 2*tail+1e-12 and abs(q) <= 1+1e-12
                C["截断二项"] += 1
    for j in range(5, 73):
        d = 2**j
        k = 8*d
        beta = 2*log(k)
        n = floor((d-1)**2/(1.5*log(k)+.75*log(1+beta)))
        assert n > 0
        assert exp(-d*d/n)*k**1.5*(1+beta)**.75 < 1+5e-12
        C["零次补偿"] += 1
        # 仅在对数坐标上决定末时刻，避免生成过大的指数。
        v, spent, tail = 256., 0, 0.
        while v <= d*d:
            n = floor(d*d/v)
            m = floor(d/v**.25)
            b = sqrt(v)
            n2 = floor(d*d*exp(-b)) if b <= 2*log(d) else 0
            assert n >= 1 and n2 < n and (m+1)**2/(n-n2) >= b*(1-1e-12)
            spent += m
            tail += v**(-.25)
            if n2 == 0:
                assert exp(-b)*k**1.5*(1+beta)**.75 <= k**1.5*(1+beta)**.75/(d*d)
                break
            v = exp(b)
        assert tail <= 1/3 and 3*spent <= d
        C["稀疏正时刻"] += 1


def maxwell():
    for j in range(3, 27):
        k = 2**j
        for x in (1., 8., 32.):
            E = 2*k*asinh(sin(pi/(x*k)))
            assert abs(x*E-2*pi) < 25/(x*k)**2+1e-13
            assert (1-exp(-x*E))**(-6) > 1
        assert 4*sin(pi/k)**2*log(k) < 40*log(k)/k**2
        C["三色自由色散"] += 1


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("python3 -IB check.py [--lean]")
    finite_tables()
    geometry()
    reflection()
    stopped()
    six_staples()
    fixed_fee()
    ring_heatbath()
    clocks()
    maxwell()
    for key, n in C.items():
        print(f"{key}  {n}")
    if "--lean" in sys.argv:
        lean()

