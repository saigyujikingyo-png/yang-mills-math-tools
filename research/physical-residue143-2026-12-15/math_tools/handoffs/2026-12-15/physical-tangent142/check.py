#!/usr/bin/env python3
"""独立有限复算。只读本地，使用标准库及 NumPy。"""
import os
from itertools import combinations, product
from math import sqrt, cosh, acosh, pi
from fractions import Fraction as Fr

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

RNG = np.random.default_rng(142141)
KAPPA = 1 + sqrt(13)


def close(a, b, tol=2e-11):
    delta = np.max(np.abs(np.asanyarray(a) - b))
    assert delta < tol, (delta, a, b)


def direction():
    x = RNG.normal(size=4)
    return x / np.linalg.norm(x)


def force_mean(beta, a, obs, known, other):
    """给定共同隐变量，按 S³ 真密度积分原边及五面力。"""
    c = 1 / sqrt(beta)
    b = sqrt(1 - a * a)
    w = a * obs + b * b * known
    field = beta * (known + other) + a * obs / (b * c) ** 2
    length = np.linalg.norm(field)
    axis = field / length
    # 极角 Gauss-Chebyshev 第二型，横向用正负三个正交点。
    theta = np.arange(1, 97) * (pi / 97)
    weight = np.sin(theta) ** 2 * np.exp(length * (np.cos(theta) - 1))
    weight = np.repeat(weight / (6 * weight.sum()), 6)
    vec = axis.copy()
    vec[0] += 1 if axis[0] >= 0 else -1
    frame = (np.eye(4) - 2 * np.outer(vec, vec) / (vec @ vec))[1:]
    ortho = np.vstack([frame, -frame])
    x = (np.cos(theta)[:, None, None] * axis +
         np.sin(theta)[:, None, None] * ortho).reshape(-1, 4)
    noise = (obs - a * x) / (b * c)
    delta = b * (x - known) / c - a * noise
    force = beta * (other - (x @ other)[:, None] * x)
    r = c * (force - 3 * x + np.sum(x * delta, axis=1)[:, None] * delta +
             0.5 * np.sum(delta ** 2, axis=1)[:, None] * w)
    close(x, w + (b * c) * delta)
    close(weight @ x - b * b * c * (weight @ r), 0.5 * (3 - w @ w) * w)
    return weight @ x, weight @ r, b * b * c


def audit_walls():
    worst = 0.0
    for beta, a, t in product((0.8, 2.7, 6.5), (0.12, 0.61, 0.93), (0.21, 0.78)):
        p = RNG.dirichlet([1, 2, 3, 4, 5])
        observed, revised, factors = [], [], []
        for u in (a, t):
            known, obs = direction(), direction()
            rows = [force_mean(beta, u, obs, known, sum(direction() for _ in range(5)))
                    for _ in range(len(p))]
            x, r, coeffs = map(np.asarray, zip(*rows))
            observed.append(x - p @ x)
            revised.append(r - p @ r)
            factors.append(coeffs[0])
            close(coeffs[0] ** 2 * beta / (1 - u ** 2) ** 2, 1)
        cov = (observed[0].T * p) @ observed[1]
        cov_r = (revised[0].T * p) @ revised[1]
        diff = np.max(np.abs(cov - np.prod(factors) * cov_r))
        worst = max(worst, diff)
        assert diff < 2e-11

    count = 0
    for a in range(2, 24):
        n = 1 + (a * a - 1) // 4
        hist = [0] * (2 * n - 1)
        for i, j in product(range(n), repeat=2):
            hist[i + j] += 1
        assert hist == [min(j + 1, 2 * n - 1 - j) for j in range(2 * n - 1)]
        for j in range(66):
            x = Fr(j, 65)
            z = 1 - x
            s = 2 * x - 1
            val = Fr(a)
            v0, v1 = Fr(1), s
            for k in range(1, a):
                val += 2 * (a - k) * v1
                v0, v1 = v1, 2 * s * v1 - v0
            fejer = val / (a * a)
            unif = (1 - x ** n) / (n * z) if z else Fr(1)
            assert 0 <= fejer <= unif
            assert 1 <= unif * (1 + n * z) <= 2
            count += 1
    for d, k in ((16, 128), (32, 256), (28, 193), (256, 4096)):
        h = Fr(d, k)
        me = 2 * (d - 1) * (8 * k) * (32 * k)
        assert Fr(me, 2 * d ** 3) == 256 * (1 - Fr(1, d)) / h ** 2
    print(f"WL20–22 双根 18 组，交叉协方差最大差 {worst:.3g}，"
          f"WL30、35 有理比较 {count} 项，时钟 22 组。")


def check_lattice():
    dims = (16, 4, 4, 4)

    def nxt(x, axis):
        y = list(x)
        y[axis] = (x[axis] + 1) % dims[axis]
        return tuple(y)

    edges = {(x, axis): set() for x in product(*map(range, dims)) for axis in range(4)}
    faces = 0
    for x in product(*map(range, dims)):
        for a, b in combinations(range(4), 2):
            face = {(x, a), (x, b), (nxt(x, a), b), (nxt(x, b), a)}
            assert len({(dir_, (sum(y) - y[dir_]) % 2) for y, dir_ in face}) == 4
            for e in face:
                edges[e].update(face - {e})
            faces += 1
    counts = set()
    for half, d in ((1, 4), (2, 3), (0, 7)):
        def height(edge):
            t = edge[0][0]
            return min(d, max(0, min(t, dims[0] - t) - half))

        for e, nbr in edges.items():
            assert len(nbr) == 18
            assert all(abs(height(e) - height(f)) <= 1 for f in nbr)
            cross = [f for f in nbr if (height(e) - height(f)) % 2]
            ns = sum(f[1] > 0 for f in cross)
            nt = len(cross) - ns
            assert (ns <= 2 and nt <= 2) if e[1] else (ns <= 6 and not nt)
            counts.add((bool(e[1]), ns, nt))
            own = 1.0 if e[1] else 6 / KAPPA
            assert ns + nt * 6 / KAPPA <= KAPPA * own + 1e-12
    assert {(True, 2, 2), (False, 6, 0)} <= counts
    print(f"四维周期格 {faces} 张面、{len(edges)} 条边，三套层号，"
          f"TA10 的 κ={KAPPA:.9f}。")


def marginal(prob, keys):
    return np.bincount(keys, weights=prob)


def lift(prob, key):
    # 将一组变量的加权 L² 归一基嵌入全体自旋的欧氏空间。
    return np.eye(key.max() + 1)[key] * np.sqrt(prob / marginal(prob, key)[key])[:, None]


def check_dynamics():
    worst = 0.0
    cases = 0
    ranks = 0
    intervals = 0
    for widths in ((2, 2, 2), (2, 2, 2, 2), (2, 1, 1, 1, 2), (2, 1, 1, 1, 1, 2),
                   (1, 1, 1, 1, 1, 1, 1), (1,) * 8):
        d = len(widths) - 1
        heights = np.repeat(np.arange(d + 1), widths)
        n = len(heights)
        idx = np.arange(2 ** n)
        bits = ((idx[:, None] >> np.arange(n)) & 1)
        spin = 2 * bits - 1

        def key(mask):
            return bits[:, mask] @ (1 << np.arange(sum(mask)))

        for amplitude in (0.45, 1.2, 2.4):
            # 相邻层正势和任意端层势，含三体、四体相互作用。
            logp = np.zeros(len(idx))
            for mask in [heights == 0, heights == d] + [
                    (heights == j) | (heights == j + 1) for j in range(d)]:
                k = key(mask)
                logp += RNG.uniform(-amplitude, amplitude, size=1 + max(k))[k]
            logp += 0.05 * spin.sum(axis=1)
            prob = np.exp(logp - max(logp))
            prob /= prob.sum()
            u, v = [lift(prob, key(heights % 2 == parity)) for parity in (0, 1)]
            m, e = [lift(prob, key(heights == j)) for j in (0, d)]
            b = v.T @ u
            s = np.linalg.svd(b, compute_uv=False)
            raw = e.T @ m
            theta = np.linalg.svd(raw, compute_uv=False)
            ranks += sum(theta > 1e-8)
            h = [np.zeros((len(idx), len(idx))) for _ in range(2)]
            for j in range(n):
                flip = idx ^ (1 << j)
                den = prob + prob[flip]
                mat = h[heights[j] % 2]
                mat[idx, idx] += prob[flip] / den
                mat[idx, flip] -= np.sqrt(prob * prob[flip]) / den
            lam = np.linalg.eigvalsh(h[0] + h[1])
            close(lam[0], 0)
            lam[0] = 0
            # 这里按实际跨组邻接重新计 κ，二元层链允许最多四个邻居。
            cap = max(np.sum(np.abs(heights - t) == 1) for t in heights)
            assert cap <= KAPPA
            assert np.all(s <= cap / (cap + lam[:len(s)]) + 1e-10)
            bound = 1 / np.cosh(d * np.arccosh(1 + lam[:len(theta)] / cap))
            assert np.all(theta <= bound + 1e-10)
            # TA21 在每个内段先作真实边缘，再重建每一根边的热浴。
            for lo, hi in combinations(range(d + 1), 2):
                chosen = (heights >= lo) & (heights <= hi)
                marg = marginal(prob, key(chosen))
                state = np.arange(len(marg))
                heat = np.zeros((len(marg), len(marg)))
                for site in range(sum(chosen)):
                    alternate = state ^ (1 << site)
                    den = marg + marg[alternate]
                    heat[state, state] += marg[alternate] / den
                    heat[state, alternate] -= np.sqrt(marg * marg[alternate]) / den
                levels = np.maximum(0, np.linalg.eigvalsh(heat)[:len(theta)])
                upper = 1 / np.cosh((hi - lo) * np.arccosh(1 + levels / cap))
                assert np.all(theta <= upper + 1e-10)
                intervals += 1
            # 递推 Chebyshev 多项式，在全部端片基上验 TA12 和 TA13 的压缩。
            for j in range(len(theta)):
                alpha = cap / (cap + lam[j])
                old = u.T @ m
                cur = b @ old / alpha
                for step in range(2, d + 1):
                    stepmap = b if step % 2 else b.T
                    old, cur = cur, 2 * (stepmap @ cur) / alpha - old
                got = (e.T @ (v if d % 2 else u)) @ cur / cosh(d * acosh(1 / alpha))
                worst = max(worst, np.max(np.abs(got - raw)))
                close(got, raw, 2e-10)
            cases += 1
    print(f"TA11–14 奇偶距离 2 至 7，共 {cases} 组正势、{ranks} 个非零方向，"
          f"多项式压缩最大差 {worst:.3g}，TA21 复核 {intervals} 个内段。")


def normalized(p):
    a, b = p.sum(axis=1), p.sum(axis=0)
    ia, ib = a > 0, b > 0
    return p[ia][:, ib] / np.sqrt(np.outer(a[ia], b[ib]))


def list_select(joint, la):
    p, q = joint.sum(axis=1), joint.sum(axis=0)
    r = joint.diagonal()
    keep = (p * q > 0) & (r >= (1 - la / 4) * np.maximum(p, q))
    singular = np.linalg.svd(normalized(joint), compute_uv=False)
    assert keep.sum() <= (singular >= 1 - la - 1e-12).sum()
    assert p[~keep].sum() <= 8 * (1 - r.sum()) / la + 1e-11
    return keep


def check_lists():
    hits, kept = 0, 0
    for n in range(3, 16):
        for _ in range(16):
            p = RNG.dirichlet(np.ones(n))
            rows = RNG.dirichlet(np.ones(n), size=n)
            noise = RNG.uniform(0, 0.23, size=n)
            pair = np.diag(p * (1 - noise)) + (p * noise)[:, None] * rows
            kept += int(list_select(pair, 0.58).sum())
            # 给定 C，V → M → E → U。两侧各用不同噪声通道。
            left = RNG.dirichlet(np.ones(n + 1), size=n)
            right = RNG.dirichlet(np.ones(n - 1), size=n)
            j = left.T @ pair @ right
            s = np.linalg.svd(normalized(pair), compute_uv=False)
            for z in (0.12, 0.2, 0.31, 0.5, 0.72):
                low = j.sum(axis=0) <= z
                for r in (1, 2, 4):
                    # 每个内端取低后验号中最有利的 r 个。
                    mass = np.sort(j[:, low], axis=1)[:, -r:].sum()
                    upper = r * z * sum(s[:int(np.ceil(1 / z))] ** 2)
                    assert mass ** 2 <= upper + 1e-13
                    hits += 1
    assert kept > 0
    print(f"TA7 名单保留共 {kept} 个号，TA8 非均匀双端通道比较 {hits} 次。")


def check_coloring():
    m, r, b = 6, 2, 3
    masks = np.array([[i in subset for i in range(m)] for subset in combinations(range(m), r)])
    joint = masks / masks.sum()
    s = np.linalg.svd(normalized(joint), compute_uv=False)
    close(s ** 2, np.array([1] + [(m - r) / (r * (m - 1))] * (m - 1)))
    close(sum(s ** 2) * r, m)
    # 加入漏报、名单截空，以及 U 不在名单而碰巧通过的路径。
    true = 0.92 * joint + 0.08 / joint.size
    sets = masks.copy()
    erased = np.arange(len(sets)) % 5 == 4
    sets[erased] = False
    miss = (true * (~masks)).sum()
    failure, false, weights = 0.0, 0.0, 0
    for color in product(range(b), repeat=m):
        total = 0.0
        colors = np.array(color)
        for l in range(b):
            g = (colors == l)
            f = (sets[:, g].sum(axis=1) == 1)
            passed = true * f[:, None] * g[None, :]
            z = passed.sum()
            total += z
            false += passed[~sets].sum()
            if z:
                # 颜色、通过位给定后，名单命中的精确表有一个号对应一块。
                ideal = joint * f[:, None] * g[None, :]
                if ideal.sum():
                    vals = np.linalg.svd(normalized(ideal), compute_uv=False)
                    close(vals, np.ones(len(vals)))
                weights += 1
        assert total <= 1 + 1e-14
        failure += 1 - total
    failure, false = failure / b ** m, false / b ** m
    assert failure <= true[erased].sum() + miss + r / b + 1e-12
    assert 0 < false <= r * miss / b + 1e-12
    print(f"TA17–19 穷举 {b ** m} 张颜色表，{weights} 个正质量端片筛选，"
          f"错号通过率 {false:.8f}。")


if __name__ == "__main__":
    audit_walls()
    check_lattice()
    check_dynamics()
    check_lists()
    check_coloring()
    print("有限复算全部通过。未验证任一物理列上端。")
