"""NT 223 离线有限核验。只用确定性合成表，不读实验数据。"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import cos, exp, log, pi, prod, sqrt
import os
from pathlib import Path
import re
import subprocess

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np


def check_lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    tag = (core / "lean-toolchain").read_text().strip()
    assert tag == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake/packages").glob("*/.lake/build/lib/lean"))
    assert libs and any((p / "Mathlib/Tactic/Group.olean").is_file() for p in libs)
    f = here / "Audit.lean"
    source = f.read_text()
    assert not re.search(r"\b(axiom|unsafe|sorry|admit|native_decide|set_option|opaque)\b", source)
    names = re.findall(r"^theorem (\w+)", source, re.M)
    assert len(names) == len(set(names)) == 105
    assert names == re.findall(r"^#print axioms Torsion223\.(\w+)", source, re.M)
    proc = subprocess.run(["elan", "run", tag, "lean", "-j2", "-DwarningAsError=true", str(f)],
                          env=dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs))),
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if proc.returncode:
        print(proc.stdout)
        proc.check_returncode()
    report = re.findall(r"'Torsion223\.(\w+)' depends on axioms: \[([^]]+)\]", proc.stdout)
    report += [(n, "") for n in re.findall(
        r"'Torsion223\.(\w+)' does not depend on any axioms", proc.stdout)]
    assert sorted(n for n, _ in report) == sorted(names)
    assert all(not a or set(a.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, a in report)
    print("Lean 4.32，逐名检查公理集合", len(report))


def near(a, b, tol=2e-10):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    assert err < tol, (err, tol)
    return err


# Q8 以正、负 1, i, j, k 编号。面权正比于 2^Re。
G = (1, -1, 2, -2, 3, -3, 4, -4)
POS = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))


def quat(a, *args):
    for b in args:
        a = POS[abs(a) - 1][abs(b) - 1] * (1 if a * b > 0 else -1)
    return a


def inv(a):
    return a if abs(a) == 1 else -a


def twist(v, a, b):
    return quat(a, v, inv(b))


def weight(v):
    return 4 if v == 1 else 1 if v == -1 else 2


def gauge():
    for a, b, c in product(G, repeat=3):
        assert quat(a, quat(b, c)) == quat(quat(a, b), c)
        assert quat(inv(a), a) == 1

    @lru_cache(None)
    def one(x, y, a, b):
        return weight(quat(inv(x), a, y, inv(b)))

    def electric(u, v, a, b):
        return sum(one(u[0], v[0], a, p) * one(u[1], v[1], p, q) *
                   one(u[2], v[2], q, b) for p, q in product(G, repeat=2))

    rng = np.random.default_rng(223)
    trials = 4096
    for values in rng.choice(G, size=(trials, 12)).tolist():
        u, v = values[:3], values[3:6]
        a, b, c, d, e, f = values[6:]
        h = electric(u, v, a, b)
        assert h == electric(u, [quat(a, v[0]), v[1], quat(v[2], inv(b))], 1, 1)
        ug = [quat(c, u[0]), u[1], quat(u[2], inv(d))]
        vg = [quat(e, v[0]), v[1], quat(v[2], inv(f))]
        assert h == electric(ug, vg, twist(a, c, e), twist(b, d, f))
        assert twist(quat(*v), e, f) == quat(*vg)
        assert twist(twist(v[0], a, b), c, d) == twist(v[0], quat(c, a), quat(d, b))
        assert one(v[0], u[0], a, b) == one(twist(v[0], c, d), twist(u[0], e, f),
                                              twist(a, c, e), twist(b, d, f))
    # 独立直接枚举三边积分，路表用整数。道路上中心以外的项都应改变。
    ref = [[electric([u, 1, 1], [v, 1, 1], 1, 1) for v in G] for u in G]
    left_invariant = 0
    total = 0
    for a, b in product(G, repeat=2):
        h = [[electric([u, 1, 1], [v, 1, 1], a, b) for v in G] for u in G]
        assert all(sum(row) == 17 ** 3 for row in h)
        assert all(sum(col) == 17 ** 3 for col in zip(*h))
        for u, row in zip(G, h):
            mu = {v: x for v, x in zip(G, row)}
            predicted = quat(inv(a), u, b)
            for i in range(1, 5):
                assert mu[i] - mu[-i] == 27 * ((predicted == i) - (predicted == -i))
            total += 1
        ratio = [[Fraction(q, p) for q, p in zip(r, f)] for r, f in zip(h, ref)]
        fact = all(row[0] * ratio[0][j] == row[j] * ratio[0][0]
                   for row in ratio for j in range(8))
        assert fact == (h == ref) == (a == b and abs(a) == 1)
        left_invariant += fact
        log_ratio = np.log(np.array(h) / np.array(ref))
        near(log_ratio.sum(axis=0), np.zeros(8))
        near(log_ratio.sum(axis=1), np.zeros(8))
    print("NT1–3、31–38  Q8 换架", trials, "路积均值", total, "乘法可复原", left_invariant, "/64")


def radial():
    # SU(2) 真 Haar 的径向二类 Chebyshev 求积，独立两阶比较。
    def moments(k, n):
        z = np.arange(1, n + 1) * (pi / (n + 1))
        x = np.cos(z)
        f = (2 / (n + 1)) * np.sin(z) ** 2 * np.exp(k * (x - 1))
        return f.sum(), (f * x).sum() / f.sum()

    angles = np.linspace(0, pi, 61)
    p = np.cos(angles)
    nchecks = 0
    for b in (1., 3., 10., 30., 100., 300., 1000., 3000.):
        moment, rho = moments(b, 640)
        near((moment, rho), moments(b, 1280))
        assert 0 < rho < 1 and moments(b / 2, 640)[0] / moment <= 2 ** 1.5
        n = int(np.ceil(sqrt(b)))
        freq = np.cos(np.arange(1, n + 1)[:, None] * angles[None, :])
        u = np.outer(p, p)
        delta = 1 - freq.T @ freq / n
        assert np.min(delta - .002 * np.minimum(1, n * n * (1 - u))) > -2e-12
        assert np.min(1 - rho ** 3 * u - (1 - u) / 2) > -2e-12
        nchecks += u.size
    print("NT33–36  Haar 径向参数", 8, "角对", nchecks)


# 四个墙态 (公共 s, 私有 x)。正可逆传递的未归一核为 D (E ⊗ E) D。
# H=(2,1,1,2)，Q=(26,22,22,26)，D²=H/Q。条件行后的密度全用原概率。
def graph():
    n = 6
    words = tuple(product(range(2), repeat=n + 1))
    endpoints = tuple(product(range(2), repeat=2))
    holes = [(j, q) for j in range(n) for q in range(j + 2, n + 1)]
    points = (2, 4)
    coverage = {m: [(j, q) for j, q in holes if j < m < q] for m in points}
    active = [h for h in holes if any(h in coverage[m] for m in points)]
    e = np.array([[3, 1], [1, 3]], dtype=np.int64)
    K = np.kron(e, e)
    H = np.array([2, 1, 1, 2], dtype=np.int64)
    Q = K @ H
    assert list(map(int, Q)) == [26, 22, 22, 26]
    p = K * H[None, :] / Q[:, None]
    mu = H * Q / (H @ Q)
    near(mu @ p, mu)
    near(p.T * mu[None, :], mu[:, None] * p)
    assert min(np.linalg.eigvals(p)) > 0
    Z2 = np.trace(p @ p)

    # 公共分子用 26·22 的公分母，内部 D² 是两个不同整数除同一常数。
    middle = [44, 26, 26, 44]
    field, stationary = {}, {}
    ell = lambda i, j: 3 if i == j else 1
    for s in words:
        stationary[s] = prod(ell(i, j) for i, j in zip(s, s[1:]))
        for x in words:
            columns = [2 * a + b for a, b in zip(s, x)]
            field[s, x] = (stationary[s] * prod(ell(i, j) for i, j in zip(x, x[1:]))
                           * int(H[columns[0]]) * int(H[columns[-1]])
                           * prod(middle[c] for c in columns[1:-1]))
    mass = sum(field.values())
    assert mass == (26 * 22) ** (n - 1) * int(H @ Q)
    observed = defaultdict(lambda: [0] * 4)
    erased = defaultdict(lambda: [0] * 4)
    likelihood = defaultdict(lambda: [0] * 4)
    for (s, x), weight in field.items():
        pair = 2 * x[0] + x[-1]
        observed[s][pair] += weight
        for j, q in holes:
            erased[j, q, s[:j + 1], s[q:]][pair] += weight
        for m in points:
            b = 2 * s[m] + x[m]
            for j in range(m):
                likelihood['L', m, s[:j + 1], x[0]][b] += weight
            for q in range(m + 1, n + 1):
                likelihood['R', m, s[q:], x[-1]][b] += weight

    def lr(key):
        a = np.array(likelihood[key], dtype=float)
        return a / a.sum() / mu

    def crossed(table, i, j):
        return Fraction(table[2 * i[0] + j[1]] * table[2 * j[0] + i[1]],
                        table[2 * i[0] + i[1]] * table[2 * j[0] + j[1]])

    scalar_cost, average, lower = 0., 0., 0.
    moment, count, compared = 0., 0, 0
    for s, tab in observed.items():
        marginal = sum(tab) / mass
        pair_law = np.array(tab) / sum(tab)
        feats = {}
        features = {}
        for i in endpoints:
            feats[i] = {}
            features[i] = np.ones(1)
            for m in points:
                left = [lr(('L', m, s[:j + 1], i[0])) for j in range(m)]
                right = [lr(('R', m, s[q:], i[1])) for q in range(m + 1, n + 1)]
                bound = max(np.dot(u * u, mu) for u in left) * max(np.dot(u * u, mu) for u in right)
                f = np.sqrt(np.min(left, axis=0) * np.min(right, axis=0) / sqrt(bound))
                assert np.dot(f * f, mu) <= 1 + 1e-12
                feats[i][m] = (left, right, f)
                features[i] = np.kron(features[i], f * np.sqrt(mu))
        U = np.array([features[i] for i in endpoints])
        prod_mu = np.kron(np.sqrt(mu), np.sqrt(mu))
        d = U @ prod_mu
        scalar_cost -= marginal * pair_law @ np.log(d)
        lower += marginal * (pair_law @ d) ** 4
        overlap = U @ U.T
        for ii, i in enumerate(endpoints):
            for jj, j in enumerate(endpoints):
                worst = 1.
                for lo, hi in active:
                    r = float(crossed(erased[lo, hi, s[:lo + 1], s[hi:]], i, j))
                    worst = min(worst, r)
                    for m in points:
                        if not lo < m < hi:
                            continue
                        a, b, f = feats[i][m]
                        c, d_, f2 = feats[j][m]
                        b, d_ = b[hi - m - 1], d_[hi - m - 1]
                        a, c = a[lo], c[lo]
                        w = lambda q, r: np.dot(q * r, mu)
                        near(r, w(a, d_) * w(c, b) / (w(a, b) * w(c, d_)))
                        assert r >= w(f, f2) ** 2 - 1e-12
                        compared += 1
                assert worst + 1e-12 >= overlap[ii, jj] ** 2
                average += marginal * pair_law[ii] * pair_law[jj] * worst
                count += 1
        for alpha, epsilon in product((.07, .13, .35, .58, .79), (.01, .03, .25, .77)):
            nb = (overlap >= alpha * alpha / 2) @ pair_law
            bad = (d >= alpha) & (nb < epsilon)
            u = pair_law @ bad
            assert u <= 2 * epsilon / alpha ** 2 + 1e-13
            moment += 1
    assert scalar_cost <= len(points) * (1 + log(2) + 2.5 * log(Z2))
    assert average + 1e-12 >= lower and lower + 1e-12 >= exp(-4 * scalar_cost)
    # 给实际外端，按整条私桥逐项重加缺口横场。四端共用同一个基准。
    analytic = 0
    for s in words[::7]:
        for lo, hi in holes:
            all_s = [t for t in words if t[:lo + 1] == s[:lo + 1] and t[hi:] == s[hi:]]
            accum = [Fraction(0)] * 4
            for x in words:
                ind = 2 * x[0] + x[-1]
                old = prod(middle[2 * s[k] + x[k]] for k in range(lo + 1, hi))
                num = sum(stationary[t] * prod(middle[2 * t[k] + x[k]]
                                                for k in range(lo + 1, hi)) for t in all_s)
                accum[ind] += Fraction(field[s, x] * num, stationary[s] * old)
            expected = erased[lo, hi, s[:lo + 1], s[hi:]]
            assert accum == expected
            ratios = [v / w for v, w in zip(accum, observed[s])]
            for i, j in product(endpoints, repeat=2):
                assert (crossed([v.numerator for v in accum], i, j)
                        / crossed(observed[s], i, j) == crossed(ratios, i, j))
                analytic += 1
    print("NT7–21  真实前缀表", len(field), "同底根对", count, "重配界", compared,
          "对手阈值", int(moment), "精确磁改权", analytic, "最坏缺口均值", round(average, 7))


def hermite(n, dim):
    z, w = np.polynomial.hermite.hermgauss(n)
    grid = np.array(list(product(range(n), repeat=dim)))
    return z[grid] * sqrt(2), (w[grid] / sqrt(pi)).prod(axis=1)


def triple():
    # 八态正表，x,y 两路，s 为磁边。夹角耦合使 J 条件下的涨落更大。
    b = .105
    x, y, s = np.array(list(product((-1., 1.), repeat=3))).T
    ww = np.exp(.16 * x - .07 * y + .06 * s - .23 * x * y + b * s * (x + y))
    ww /= ww.sum()
    columns = np.array([.44 * x, .39 * y, sqrt(b / 2) * (2 * s + x + y)]).T
    split = np.array([ww * (s == sign) for sign in (-1, 1)])
    left, right, mid = columns.T
    z, weight = hermite(15, 3)
    signals = np.array([left, right, mid, left * right, left * mid, right * mid,
                        left * right * mid]).T

    def table(t, r, u):
        source = columns * np.sqrt(np.array([t, r, u]))
        return np.exp(z @ source.T - .5 * (source ** 2).sum(axis=1)[None, :])

    def moments(gauss, w):
        mat = gauss * w[None, :]
        norm = mat.sum(axis=1)
        a, c, d, ac, ad, cd, acd = ((mat @ signals) / norm[:, None]).T
        cov = ac - a * c
        discrepancy = acd - ac * d - ad * c - cd * a + 2 * a * c * d
        tri = cov * (ad - a * d) * (cd - c * d)
        return (weight * norm) @ np.array([cov ** 2, discrepancy ** 2 - 2 * tri,
                                           discrepancy ** 2, tri]).T

    def moment_set(t, r, u):
        f = table(t, r, u)
        return np.array([moments(f, ww), sum(moments(f, w) for w in split)])

    probe = 0.
    for t, r, u in ((.28, .67, .29), (.64, .23, .68), (.91, .81, .24)):
        eps = 1e-4
        numeric = (moment_set(t, r, u + eps) - moment_set(t, r, u - eps)) / (2 * eps)
        probe = max(probe, near(moment_set(t, r, u)[:, 1], numeric[:, 0], 1e-8))
    near(moment_set(.39, .56, 1.)[0, 0], moment_set(.39, .56, 1.)[1, 0], 1e-11)
    # u=1 时 s 的两个条件密度对 (x,y) 的比为常量。
    reweighted = (table(.5, .66, 1.) * ww).reshape(-1, 4, 2)
    q = reweighted[:, :, 0] / reweighted[:, :, 1]
    near(q / q[:, 0:1], 1., 3e-12)
    # 直接积分两端的互信息，不用 NT26。
    grid, gauss_w = hermite(35, 2)
    likelihood_left = np.exp(np.outer(grid[:, 0], left) - .5 * left ** 2)
    likelihood_right = np.exp(np.outer(grid[:, 1], right) - .5 * right ** 2)

    def mutual(w):
        joint = (likelihood_left * likelihood_right) @ w
        a = likelihood_left @ w
        c = likelihood_right @ w
        return gauss_w @ (joint * np.log(joint * w.sum() / (a * c)))

    target = 2 * (sum(mutual(w) for w in split) - mutual(ww))
    assert target > 1e-6
    t, v = np.polynomial.legendre.leggauss(6)
    tv = tuple(zip((1 + t) / 2, v / 2))
    result = np.zeros((2, 4))
    for (a, i), (c, j), (d, k) in product(tv, repeat=3):
        result += i * j * k * moment_set(a, c, d)
    diff = result[0] - result[1]
    error = near(target, diff[1], 2e-8)
    near(diff[2] - 2 * diff[3], diff[1], 3e-14)
    print("NT22–30  观察表点", len(z), "强度点", 6**3, "响应", f"{target:.9g}",
          "积分误差", f"{error:.2g}", "微分误差", f"{probe:.2g}")


def finite_forms():
    shape = (6, 7, 5, 4)
    dirs = tuple(range(4))
    two = tuple(combinations(dirs, 2))

    def gradient(f, i):
        return np.roll(f, -1, axis=i) - f

    def adjoint(f, i):
        return np.roll(f, 1, axis=i) - f

    def differentiate(form, deg, inverse=False):
        src = tuple(combinations(dirs, deg))
        dst = tuple(combinations(dirs, deg + 1))
        out = np.zeros((len(src if inverse else dst),) + shape, np.int64)
        for n, J in enumerate(dst):
            for k, j in enumerate(J):
                i = src.index(J[:k] + J[k+1:])
                if inverse:
                    out[i] += (-1) ** k * adjoint(form[n], j)
                else:
                    out[n] += (-1) ** k * gradient(form[i], j)
        return out

    def H16(f):
        out = 8 * f
        for i in dirs:
            out += np.roll(f, 1, axis=i + 1) + np.roll(f, -1, axis=i + 1)
        return out

    rng = np.random.default_rng(159223)
    x = rng.integers(-3, 4, size=(4,) + shape)
    assert np.max(np.abs(differentiate(differentiate(x, 1), 2))) == 0
    checks = 0
    for k, (u, v) in enumerate(two):
        for a, b in product(range(1, 4), repeat=2):
            f = np.zeros((6,) + shape, np.int64)
            selection = [0] * 4
            selection[u], selection[v] = slice(a), slice(b)
            f[(k,) + tuple(selection)] = 1
            g = differentiate(f, 1, True)
            assert sum(map(int, np.abs(g).sum(axis=(1, 2, 3, 4)))) == 2 * (a + b)
            d1 = differentiate(g, 1)
            d2 = differentiate(differentiate(f, 2), 2, True)
            assert np.all(d1 + d2 == 16 * f - H16(f))
            adv, moving, total = d1, g, np.zeros_like(f)
            hh = f
            for degree in range(8):
                assert (adv * f).sum() == (moving * g).sum()
                adv = H16(adv)
                moving = H16(moving)
                total = 16 * total + hh
                hh = H16(hh)
                assert np.all(16 * total - H16(total) == (16 ** (degree + 1)) * f - hh)
                checks += 1
    print("NT44–45  d²、周界、格 Laplace 及分解的整数对照", checks, "格点", prod(shape))


def hierarchy():
    # 检验逐级三段路。环在 Q8 上作有序填面，不能交换集中到根的因子。
    rng = np.random.default_rng(314159)
    length = 8
    base = (0, 0, 0)
    vertices = tuple(product(range(length), repeat=3))
    links = {v: tuple(rng.choice(G, 3).tolist()) for v in vertices}

    def travel(v, steps):
        at = list(v)
        value = 1
        for i in steps:
            value = quat(value, links[tuple(at)][i])
            at[i] += 1
        return value, tuple(at)

    def path(u, v):
        return [d for d in range(3) for _ in range(v[d] - u[d])]

    def straighten(u, start):
        # 每次只交换连续两段。直接积前后的差等于有序搬运矩形。
        whole, stop = travel(u, start)
        runs = [(d, 1) for d in start]
        packed = []
        for d, _ in runs:
            if packed and packed[-1][0] == d:
                packed[-1] = (d, packed[-1][1] + 1)
            else:
                packed.append((d, 1))
        swaps, discrepancy = 0, 1
        while not all(packed[i][0] <= packed[i + 1][0] for i in range(len(packed) - 1)):
            ind = next(i for i in range(len(packed) - 1) if packed[i][0] > packed[i+1][0])
            (d, a), (f, b) = packed[ind:ind+2]
            at, p = travel(u, [axis for axis, size in packed[:ind] for _ in range(size)])
            m, q = travel(p, [d]*a + [f]*b)
            n, r = travel(p, [f]*b + [d]*a)
            assert q == r
            rect = twist(quat(m, inv(n)), at, at)
            discrepancy = quat(discrepancy, rect)
            packed[ind], packed[ind + 1] = packed[ind + 1], packed[ind]
            swaps += 1
        assert swaps <= 3
        assert quat(discrepancy, travel(u, path(u, stop))[0]) == whole
        return swaps

    @lru_cache(None)
    def lower(v, d):
        return tuple((x // d) * d for x in v)

    @lru_cache(None)
    def tree(v, d):
        if d == 1:
            return 1
        a, b = lower(v, d), lower(v, d // 2)
        return quat(travel(a, path(a, b))[0], tree(v, d // 2))

    swaps = 0
    for v in vertices:
        for d in (2, 4, 8):
            a, b = lower(v, d), lower(v, d // 2)
            swaps += straighten(a, path(a, b) + path(b, v))
    counts = defaultdict(int)
    for v in vertices:
        for axis in range(3):
            if v[axis] + 1 == length:
                continue
            w = tuple(t + int(i == axis) for i, t in enumerate(v))
            d = next(d for d in (2, 4, 8) if lower(v, d) == lower(w, d))
            counts[d] += 1
            p = lower(v, d)
            zero = twist(links[v][axis], tree(v, length), tree(w, length))
            local = twist(links[v][axis], tree(v, d), tree(w, d))
            above = quat(tree(v, length), inv(tree(v, d)))
            assert zero == twist(local, above, above)
            swaps += straighten(p, path(p, v) + [axis])
    assert dict(counts) == {2: 768, 4: 384, 8: 192}
    print("NT47–49  分层选架", dict(counts), "有序矩形交换", swaps)


def records():
    # 单行三列，两端有钉，内部横图为三角形。删光所有允许删的纵段再检查。
    admissible = defaultdict(int)
    best = defaultdict(int)
    for b, K in ((3, 2), (4, 2), (4, 3), (5, 2)):
        edges = [(u, x) for x in range(1, b) for u in range(3)]
        for code in product(range(2), repeat=len(edges)):
            S = [(u, x) for bit, (u, x) in zip(code, edges) if bit]
            marks = [{0, b} for _ in range(3)]
            for u, x in S:
                marks[u].add(x)
                marks[(u+1) % 3].add(x)
            parent = {}

            def find(v):
                while v != parent.setdefault(v, v):
                    v = parent[v]
                return v

            def union(i, j):
                i, j = find(i), find(j)
                if i == j:
                    return False
                parent[i] = j
                return True

            for u in range(3):
                assert union('pin', (u, 0)) and union('pin', (u, b))
            forest = True
            count = 0
            for u, marked in enumerate(marks):
                row = sorted(marked)
                for i, j in zip(row, row[1:]):
                    if j - i < K:
                        forest &= union((u, i), (u, j))
                    else:
                        count += 1
            for u, x in S:
                forest &= union((u, x), ((u+1) % 3, x))
            if forest:
                assert len(S) + 3 <= count <= 3*b//K
                admissible[b, K] += 1
                best[b, K] = max(best[b, K], len(S))
        assert best[b, K] >= (b//K-1) * 2
    # 相同位置可反复出现。末层树上的两根与所有前面增量独立。
    values = defaultdict(int)
    weighted = defaultdict(int)
    for a, b, c, s, t in product(G, repeat=5):
        u, v = twist(s, 3, 2), twist(t, -2, 4)
        last = twist(4, a, b)
        end = twist(-3, b, c)
        code = (quat(u, inv(2)), quat(v, inv(u)), quat(last, inv(v)), quat(end, inv(3)))
        values[code] += 1
        weighted[code] += weight(quat(a, b, s)) * weight(quat(c, b, t)) * weight(s)
        assert quat(code[2], code[1], code[0], 2) == last
    assert len(values) == 8**4 and set(values.values()) == {8}
    joint = np.array([weighted[key] for key in product(G, repeat=4)], dtype=float).reshape((8,)*4)
    joint /= joint.sum()
    kl = lambda q: np.sum(q * np.log(q * q.size))
    summed = 0.
    for axis in range(4):
        marginal = joint.sum(tuple(i for i in range(4) if i != axis))
        summed += kl(marginal)
        assert kl(marginal) + 1e-14 >= (marginal[0] - marginal[1])**2/2
    assert 0 < summed < kl(joint)
    print("NT51–54、57–58  有限图", dict(admissible), "Q8 增量", sum(values.values()),
          "联合与逐项相对熵", round(float(kl(joint)), 6), round(float(summed), 6))


def characters():
    theta = np.arange(1, 769) * (pi / 769)
    c, s = np.cos(theta), np.sin(theta)
    count = 0
    for b in (.02, 1.5, 7., 35., 128., 512.):
        raw = np.exp(b * (c-1))
        base = raw * s**2
        base /= base.sum()
        acc = 1.
        for a in range(1, 17):
            p = raw * s**(2*a)
            p /= p.sum()
            ratio = np.dot(c, p)
            near((2*a+1)*ratio, b * np.dot(1-c*c, p))
            assert (2*a+1)/(2*b+2*a+1) <= 1-ratio + 1e-12
            acc *= ratio
            eigen = np.dot(base, np.sin((a+1)*theta) / ((a+1)*s))
            near(eigen, acc, 1e-12)
            count += 1
    # 覆盖从不留横键到全部保留，每个规模都按整步分段。
    profiles = 0
    for M, b in ((4, 7), (11, 31), (20, 32), (256, 19)):
        P = 2 * (M-1)
        for m in range(4*M*(b-1)+1):
            r = m + P
            if m <= P * (b-1):
                h = 1 + (m + P-1)//P
                assert (b//h)*2*h >= b
                assert r <= 2*M*h <= r+2*(M+b)
                assert (h-1)*P >= m and h <= b
            else:
                assert 2*M*b+m-P*(b-1) == r+2*b
            profiles += 1
    print("NT55–56、60–64  三球角色", count, "根数与段长", profiles)


def scattered():
    # 两段 Q8 积的纤维 Cauchy 及不同散点率的窗口概率。
    trials = 0
    for a, b, x in product(G, repeat=3):
        left = right = Fraction(0)
        reverse = Fraction(0)
        for u in G:
            v = quat(inv(u), x)
            q, r = quat(u, a), quat(inv(a), v, b)
            assert quat(q, r) == quat(x, b)
            w = weight(u) * weight(v)
            z = weight(q) * weight(r)
            left += w
            right += z
            reverse += Fraction(w*w, z)
        assert left**2 <= right * reverse
        trials += 1
    masks = 0
    for size in range(2, 10):
        for p in (Fraction(1, 11), Fraction(1, 4), Fraction(2, 3)):
            visits = pairs = Fraction(0)
            for word in product(range(2), repeat=size):
                m = sum(word)
                mass = p**m * (1-p)**(size-m)
                visits += mass * int(m >= 2)
                pairs += mass * sum(word[i] * word[j] * Fraction(1, 2)**(j-i)
                                    for i, j in combinations(range(size), 2))
                masks += 1
            assert visits == 1-(1-p)**size-size*p*(1-p)**(size-1)
            assert visits >= (1-(1-p)**(size//2)) * (1-(1-p)**(size-size//2))
            assert pairs == p*p * sum((size-d)*Fraction(1, 2)**d for d in range(1, size))
    print("NT65–74  纤维换元", trials, "独立窗散点表", masks)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--lean", action="store_true", help="只读冻结 Mathlib，核验本目录 Lean 文件")
    args = ap.parse_args()
    gauge()
    radial()
    graph()
    triple()
    finite_forms()
    hierarchy()
    records()
    characters()
    scattered()
    if args.lean:
        check_lean()

