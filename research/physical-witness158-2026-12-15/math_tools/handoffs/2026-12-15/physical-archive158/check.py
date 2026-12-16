"""第 158 轮 LP 有限表复算。无随机、无文件读写、无外部数据。"""

from fractions import Fraction
from itertools import product
from math import exp, fsum, log

import numpy as np


def normalize(v):
    v = np.asarray(v, dtype=float)
    return v / v.sum()


def kl(p, q):
    ok = p > 0
    return float(p[ok] @ np.log(p[ok] / q[ok]))


def close(a, b, tol=2e-9):
    assert np.max(np.abs(np.asarray(a) - np.asarray(b))) < tol, (a, b)


def conditional_decoder():
    """LP14–15。每行以一位潜变量区分共同背景和异常输出。"""
    count = 0
    for k in range(1, 7):
        base = normalize([4, 7 + k, 5])
        L = 8.0 + k / 8
        rows = []
        for j, mass in enumerate((0.015, 0.27, 0.61, 0.88)):
            err = normalize([1 + ((i - j) % 3 == 0) * (42 + k) for i in range(3)])
            rows.append(np.stack(((1 - mass) * base, mass * err)))
        rows = np.array(rows)
        Q = rows.sum(axis=1)
        U = rows[:, 0, :] + exp(-L) * rows[:, 1, :]
        z = U.sum(axis=1)
        for i, j in product(range(4), repeat=2):
            assert np.all(U[i] * z[j] <= Q[j] + 1e-13)
        for xi in (1e-8, 0.4, 2.2):
            chosen = Q[z >= z.max() * exp(-xi)]
            row = chosen.mean(axis=0)
            for i, scale in product(range(len(Q)), (-1.3, 0.0, 1.9)):
                tilt = np.exp(scale * np.array([[0.4, 0.2, -1.0], [1.0, 0.5, 0.6]]))
                actual = normalize(rows[i] * tilt)
                d = kl(actual, rows[i])
                cost = d + L * actual[1].sum()
                assert -log(z[i]) <= cost + 1e-12
                assert np.all(z[i] * U[i] <= exp(xi) * row + 1e-13)
                assert kl(actual.sum(axis=0), row) <= 2 * cost + xi + 1e-12
                count += 1
    return count


def submasks(a):
    b = a
    while b:
        yield b
        b = (b - 1) & a
    yield 0


def product_table(probs):
    states = np.arange(1 << len(probs))
    values = np.array([((states >> i) & 1).astype(float) for i in range(len(probs))])
    weights = np.prod(np.where(values.T > 0, probs, 1 - np.array(probs)), axis=1)
    return states, values, weights


def centered_action(probs, potentials, policy="mean"):
    """精确枚举所有允许锚点，或逐级选首末两种确定的允许路线。"""
    states, _, s = product_table(probs)
    family = set(b for a in potentials for b in submasks(a))
    order = sorted(family - {0}, key=lambda a: (-a.bit_count(), a))
    d0 = max(sum(bool(a & b) for b in order) - 1 for a in order)
    zeros = np.zeros(len(states))
    raw = {a: potentials.get(a, zeros).copy() for a in family}
    F = sum(raw.values(), start=zeros.copy())
    log_z = F.max() + log(float(s @ np.exp(F - F.max())))
    density = np.exp(F - log_z)
    d = float((density * s) @ (F - log_z))
    assert d > -1e-8

    # LP5 的局部差分及邻域熵上端。
    total = 0.0
    for i, p in enumerate(probs):
        bit = 1 << i
        neighborhood = 0
        for a in order:
            if bit & a:
                neighborhood |= a
        if not neighborhood:
            continue
        flip = F[states ^ bit] - F
        contrast = s @ (np.where(states & bit, 1 - p, p) * np.minimum(1, flip**2))
        ref = np.bincount(states & neighborhood, weights=s)
        real = np.bincount(states & neighborhood, weights=density * s)
        assert contrast <= 120 * kl(real, ref) + 2e-7
        total += contrast
    assert total <= 120 * len(probs) * d + 1e-6

    answers = []
    rejected = 0

    def finish(o, ws, prob):
        close(o + sum(ws.values()), F, tol=1e-7)
        clipped = {a: np.clip(w, -1, 1) for a, w in ws.items()}
        means = {a: float(s @ w) for a, w in clipped.items()}
        vs = {a: float(s @ (w * w)) for a, w in clipped.items()}
        small = [a for a in order if vs[a] <= 1 / (4 * (d0 + 1))]
        failure = {a: float(s @ (np.abs(ws[a]) > 1)) for a in small}
        ok = np.ones(len(states), dtype=bool)
        for a in small:
            ok &= np.abs(ws[a]) <= 1
        g = s[ok].sum()
        assert g > 0 and log(g) >= -4 * sum(failure.values()) - 1e-11
        for a in order:
            diff = float(s[ok] @ clipped[a][ok] / g) - means[a]
            assert diff >= -4 * sum(failure[b] for b in small if a & b) - 1e-11
        Z = sum(clipped.values()) - sum(means.values())
        assert float(s @ (Z * Z)) <= (d0 + 1) * sum(vs.values()) + 1e-11
        correction = sum(1 + np.max(np.abs(ws[a])) for a in order if a not in small)
        lower = o[0] + sum(means.values()) - 4 * (d0 + 2) * sum(vs.values()) - correction
        conditional = log(g) + (s[ok] @ F[ok]) / g
        assert lower <= conditional + 1e-7
        assert conditional <= log_z + 1e-7
        # 有限示例核对。该常数仅是测试阈值。
        assert 1 - exp(lower - log_z) <= 1e6 * max(0, d) + 2e-7
        answers.append((prob, lower))

    def recurse(pos, current, ws, prob):
        nonlocal rejected
        if pos == len(order):
            finish(current[0], ws, prob)
            return
        a = order[pos]
        choices = []
        for anchor in submasks(a):
            mass = float(s[(states & a) == anchor].sum())
            pieces = {}
            for b in submasks(a):
                sign = (-1) ** (a ^ b).bit_count()
                pieces[b] = sign * current[a][(states & b) | (anchor & (a ^ b))]
            w = sum(pieces.values())
            v = float(s @ np.minimum(1, w * w))
            choices.append((mass, v, w, pieces))
        v_avg = fsum(c[0] * c[1] for c in choices)
        allowed = [c for c in choices if c[1] <= 2 * v_avg + 1e-28]
        rejected += len(choices) - len(allowed)
        assert fsum(c[0] for c in allowed) >= 0.5 - 1e-13
        if policy == "first":
            allowed = allowed[:1]
        elif policy == "last":
            allowed = allowed[-1:]
        norm = fsum(c[0] for c in allowed)
        for mass, _, w, pieces in allowed:
            updated = current.copy()
            for b, value in pieces.items():
                if b != a:
                    updated[b] = current[b] - value
            recurse(pos + 1, updated, {**ws, a: w}, prob * mass / norm)

    recurse(0, raw, {}, 1.0)
    close(fsum(p for p, _ in answers), 1)
    lower = fsum(p * v for p, v in answers)
    return log_z, lower, d, len(answers), rejected


def check_interactions():
    paths = rejects = 0
    for scale, cancellation in product((1e-4, 0.007, 0.2, 2.5), (0.0, 2e4)):
        probs = [0.17, 0.41, 0.24, 0.69, 0.42, 0.35]
        _, (a, b, c, d, e, f), _ = product_table(probs)
        pots = {
            7: cancellation * (b + b * c) + scale * (0.7 * a - 1.6 * a * b * c),
            14: -cancellation * (b + b * c) + scale * b * c * d,
            56: scale * d * (e * f - 0.8),
            33: scale * (a - f) ** 2,
            18: -scale * e * b,
        }
        for route in ("first", "last"):
            r = centered_action(probs, pots, route)
            paths += r[3]
            rejects += r[4]

    # 独立种子中极罕见的负尾。未截断的 Jensen 下端损失超过 10。
    probs = [2e-6, 3e-6, 4e-6]
    _, (a, b, c), s = product_table(probs)
    pots = {3: -2e6 * (a + b - a * b), 6: -2e6 * (b + c - b * c)}
    r = centered_action(probs, pots)
    assert r[0] - float(s @ sum(pots.values())) > 10
    assert r[0] - r[1] < 0.002
    paths += r[3]
    rejects += r[4]

    # 全体锚点平均应保留交换种子坐标的对称性。
    for scale in (0.002, 0.17, 2.1):
        p = [0.27, 0.39]
        _, (a, b), _ = product_table(p)
        r = centered_action(p, {3: scale * (a - 0.9 * b + 2 * a * b), 1: 5 * a})
        rr = centered_action(p[::-1], {3: scale * (b - 0.9 * a + 2 * a * b), 2: 5 * b})
        close(r[:3], rr[:3])
        paths += r[3] + rr[3]
        rejects += r[4] + rr[4]
    assert rejects > 0
    return paths, rejects


def candidate_partition():
    """LP21–23a。两个均匀种子的阈值实现输出，每次保留阈值给出的精确块质量。"""
    scores = []
    for a, b in product((0.25, 0.5, 0.75), repeat=2):
        partition = 0.0
        for t, visible_weight in enumerate((2.0, 3.0)):
            actual = [0.25, 0.5] if t == 0 else [0.75, 0.5]
            candidate = [a, b] if t == 0 else [1 - a, 1 - b]
            _, _, posterior = product_table(actual)
            _, _, bins = product_table(candidate)
            F = np.log(visible_weight * posterior / bins)
            log_z, lower, delta, _, _ = centered_action(candidate, {3: F})
            close(exp(log_z), visible_weight)
            close(delta, kl(posterior, bins))
            partition += exp(lower)
        scores.append(partition)
        assert partition <= 5.0 + 1e-10
        if (a, b) == (0.25, 0.5):
            close(partition, 5.0)
    close(max(scores), 5.0)
    assert min(scores) < 4.0
    return len(scores)


def conditional_heat_bath(mu, states, mask):
    """给未更新的位。从 L²(mu) 变到欧氏空间的亏投影。"""
    outside = states & ~mask
    denom = np.bincount(outside, weights=mu)[outside]
    root = np.sqrt(mu / denom)
    proj = np.outer(root, root) * (outside[:, None] == outside[None, :])
    close(proj @ proj, proj)
    return np.eye(len(mu)) - proj


def check_survival():
    """先实际作 LP9 的平均，再以归一权计算两种更新和杀死过程。"""
    paths = count = cross = schedules = palindrome = 0
    for coupling in (0.3, 1.5, 3.0):
        table = {}
        probs = [2e-5, 0.37]
        _, (a, b), _ = product_table(probs)
        for i, j in product(range(2), repeat=2):
            c = coupling * (i == j)
            pol = 0.001 * (2 * i - 1)
            pots = {3: c + pol * b - (600 + 60 * j) * a * b, 1: -80 * a}
            r = centered_action(probs, pots)
            paths += r[3]
            table[i, j] = np.asarray(r[:3])
        states, bits, _ = product_table([0.5] * 5)
        scores = []
        for state in bits.astype(int).T:
            scores.append(sum(table[i, j] for i, j in zip(state, np.roll(state, 1))))
        energy, lower, costs = np.array(scores).T
        p, q = normalize(np.exp(energy)), normalize(np.exp(lower))
        ratio = np.exp(lower).sum() / np.exp(energy).sum()
        assert 0 <= 1 - ratio <= 500 * float(p @ costs)
        assert np.max(q / p) <= 1 / ratio + 1e-10
        assert np.abs(p - q).sum() / 2 <= 1 - ratio + 1e-10
        H = np.zeros((len(states), len(states)))
        other = normalize(p * np.exp(0.15 * np.sum(bits, axis=0)))
        other_H = np.zeros_like(H)
        sweeps = []
        for block in (1, 3):
            for i in range(5):
                mask = ((block << i) & 31) | ((block << i) >> 5)
                Hp = conditional_heat_bath(p, states, mask)
                Hq = conditional_heat_bath(q, states, mask)
                diff = np.diag(np.sqrt(p)) @ Hp @ np.diag(np.sqrt(p)) / ratio
                diff -= np.diag(np.sqrt(q)) @ Hq @ np.diag(np.sqrt(q))
                assert np.linalg.eigvalsh(diff).min() >= -1e-11
                H += Hq
                other_H += conditional_heat_bath(other, states, mask)
                sweeps.append((np.eye(len(states)) - Hq) * np.sqrt(q[None, :] / q[:, None]))
        sign = bits.mean(axis=0)
        f = np.array([sign, 1 - sign])
        w = np.minimum(1, np.maximum(4 * f - 2, 0))
        assert (np.count_nonzero(w, axis=0) <= 1).all()
        roots = w * np.sqrt(q)
        norms = np.sum(roots**2, axis=1)
        costs = np.diag(roots @ H @ roots.T)
        for schedule in (sweeps[:4], sweeps[::3], sweeps + sweeps[::-1], sweeps[5:] * 3):
            start_bad = q[f.max(axis=0) < 0.75].sum()
            stay = 0.0
            for row in w:
                initial = q * (row > 0)
                for kernel in schedule:
                    initial = (initial @ kernel) * (row > 0)
                stay += initial.sum()
            budget = sum(np.sum(q * f * (f - f @ kernel.T)) for kernel in schedule)
            assert stay >= 1 - start_bad - 16 * 25 * budget - 1e-10
            schedules += 1
        for t in (0.0, 0.08, 0.75, 2.0, 6.0, 20.0):
            total = 0.0
            for j, row in enumerate(w):
                keep = row > 0
                sub = H[np.ix_(keep, keep)]
                eig, vec = np.linalg.eigh(sub)
                initial = np.sqrt(q[keep])
                semigroup = (vec * np.exp(-t * eig)) @ vec.T
                survival = initial @ semigroup @ initial
                vector = row[keep] * initial
                witness = vector @ semigroup @ vector
                assert survival >= witness - 2e-11
                assert witness >= norms[j] * exp(-t * costs[j] / norms[j]) - 2e-11
                total += survival
                count += 1
                # LP28c。从 q 起，在另一可逆律下运行。
                K = other_H[np.ix_(keep, keep)]
                eig2, vec2 = np.linalg.eigh(K)
                F = (vec2 * np.exp(-t * eig2)) @ vec2.T
                mass = np.sqrt(other[keep])
                v = initial / mass
                actual = (v * v * mass) @ F @ mass
                symmetric = initial @ F @ initial
                assert actual >= symmetric - 2e-11
                cutoff = 1.5
                projection = vec2[:, eig2 <= cutoff]
                bound = exp(-t * cutoff) * np.linalg.norm(initial @ projection) ** 2
                assert symmetric >= bound - 2e-11
                certificate = vector / np.linalg.norm(vector)
                overlap = initial @ certificate
                energy = certificate @ K @ certificate
                gap = max(0.0, overlap - np.linalg.norm(initial) * np.sqrt(energy / cutoff))
                assert bound >= exp(-t * cutoff) * gap ** 2 - 2e-11
                cross += 1
            assert total >= norms.sum() * exp(-t * costs.sum() / norms.sum()) - 2e-11
            for rev, gen in ((q, H), (other, other_H)):
                sweep = np.eye(len(q))
                for i in range(5):
                    sweep = sweep @ (np.eye(len(q)) - conditional_heat_bath(rev, states, 1 << i))
                ev, vec = np.linalg.eigh(gen)
                heat = (vec * np.exp(-t * ev)) @ vec.T
                sandwich = sweep.T @ heat @ sweep
                transition = sandwich * np.sqrt(rev[None, :] / rev[:, None])
                close(transition.sum(axis=1), 1)
                assert transition.min() > 0
                joint = q[:, None] * transition
                # 轨道用全体五次平移中的最小编码。
                orbit = np.min([((states << i) & 31) | (states >> (5 - i)) for i in range(5)], axis=0)
                _, ids = np.unique(orbit, return_inverse=True)
                index = np.eye(ids.max() + 1)[ids]
                collapsed = index.T @ joint @ index
                null = np.outer(collapsed.sum(axis=1), collapsed.sum(axis=0))
                same = (sign > 0.5).astype(int)
                event = same[:, None] == same[None, :]
                match, chance = joint[event].sum(), np.outer(q, joint.sum(axis=0))[event].sum()
                assert kl(collapsed, null) >= match * log(1 / chance) - log(2) - 1e-10
                assert np.sum(collapsed**2 / null) >= match**2 / chance - 1e-10
                for row in w:
                    init = np.sqrt(q) * (row > 0)
                    assert joint[np.ix_(row > 0, row > 0)].sum() >= init @ sandwich @ init - 1e-10
                error = np.linalg.norm(roots @ (sweep.T - np.eye(len(q))))
                before = np.trace(roots @ heat @ roots.T)
                after = np.trace(roots @ sandwich @ roots.T)
                assert after >= before - 2 * error - 1e-10
                palindrome += 1
    return paths, count, cross, schedules, palindrome


def local_cost_counterexample():
    states, bits, _ = product_table([0.5] * 8)
    disagreements = (bits != np.roll(bits, -1, axis=0)).sum(axis=0)
    activity = bits.sum(axis=0)
    p = normalize(np.exp(-10.0 * disagreements))
    q = normalize(p * np.exp(activity))
    cost = kl(p, q)
    assert cost > 3.30 and q[0] < 0.00034 < 0.49 < p[0]
    max_cost = 0.0
    for mask in range(1, 255):
        key = states & ~mask
        ratio = np.bincount(key, weights=q)[key] / np.bincount(key, weights=p)[key]
        cond = float(p @ (np.log(p / q) + np.log(ratio)))
        assert cond > -1e-11
        max_cost = max(max_cost, cond)
    assert max_cost < 0.00002
    return cost, max_cost


def geometry():
    a = Fraction(51, 100)
    b = Fraction(139, 2)
    assert 1 / a < 2
    assert 4 / a + 3 < 12
    assert 3 / a + 2 * (5 - 11) < 0
    assert 120 + 2 < 124 < 125 < 128
    assert a * 128 - b < -4
    assert b < 70 and 6 * 70 == 420


if __name__ == "__main__":
    geometry()
    checks = conditional_decoder()
    paths, rejects = check_interactions()
    candidates = candidate_partition()
    aux, times, cross, schedules, palindrome = check_survival()
    global_cost, largest = local_cost_counterexample()
    print(f"LP14–15 局部行比较 {checks} 组")
    print(f"LP4–9 锚点路线 {paths + aux} 份，过滤 {rejects} 个候选")
    print(f"LP21–23a 条件行候选和粗场归一 {candidates} 组")
    print(f"LP24–28 条件热浴 30 组，杀死过程 {times} 组")
    print(f"LP28b–c 预排更新 {schedules} 组，异律起步 {cross} 组")
    print(f"LP28e–g 完整覆盖的轨道双端信息 {palindrome} 组")
    print(f"LP29 八位环 KL {global_cost:.8f}，254 个真子集最大条件 KL {largest:.8g}")
    print("LP 复算通过")
