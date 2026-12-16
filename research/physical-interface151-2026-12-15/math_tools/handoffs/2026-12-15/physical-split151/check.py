"""SP 有限复算。只用 numpy 和标准库，不读写外部数据。"""
from itertools import product
from math import erf, erfc, exp, pi, sqrt

import numpy as np


rng = np.random.default_rng(1512026)
tol = 3e-10
checks = 0


def equal(a, b):
    global checks
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)
    checks += 1


def leq(a, b):
    global checks
    if not np.all(np.asarray(a) <= np.asarray(b) + tol * (1 + np.abs(b))):
        raise AssertionError((a, b))
    checks += 1


def norm(a):
    return np.linalg.norm(a)


def op(a):
    return np.linalg.norm(a, ord=2)


def unit(a):
    return a / norm(a)


def tv(a, b):
    return np.abs(a - b).sum() / 2


def kernel(h, n):
    """h 个近一根，循环群的热核给各处非零动量，计数测度作底。"""
    g = unit(np.arange(h, dtype=float) + h + 1)
    eps = 0.30 / h
    flat = np.ones((n, n)) / n
    slow = (1 - eps) * np.eye(h) + eps * np.outer(g, g)
    k = np.kron(slow, flat)
    omega = np.exp(2j * pi * np.arange(n) / n)
    spectrum = []
    basis = []
    for i in range(h):
        c = 0.43 / (1 + i)**2
        exponents = (1 - omega.real) / (1 - omega[1].real)
        for j in range(1, n):
            v = np.kron(np.eye(h)[i], omega**j / sqrt(n))
            lam = (1 - eps) * c ** exponents[j]
            k += lam * np.outer(v, v.conj()).real
            spectrum.append(lam)
            basis.append(v)
    p0 = np.kron(np.eye(h), flat)
    g0 = np.kron(g, np.ones(n) / sqrt(n))
    a = np.array(basis).T
    eig = np.array(spectrum)
    equal(k @ g0, g0)
    equal(k @ a, a * eig)
    equal(a @ a.conj().T, np.eye(h*n) - p0)
    equal(k, k.T)
    leq(1e-14, k.min())
    leq(0, np.linalg.eigvalsh(k).min())
    equal(op(k), 1)
    return k, g0, p0, a, eig


def sign_test():
    h, n = 7, 5
    u, g, p0, basis, eig = kernel(h, n)
    lam = op(u)
    ix = np.arange(h*n) // n
    labels = np.minimum.outer(ix, ix)
    kernels = [u * (labels == i) for i in range(h)]
    equal(sum(kernels), u)
    heads, theta = [], []
    for part in kernels:
        w, vec = np.linalg.eigh(part)
        equal((w > .5).sum(), 1)
        heads.append(np.abs(vec[:, -1]))
        theta.append(w[-1])
        equal(part @ heads[-1], w[-1] * heads[-1])
    # 硬号截取后一般有负根
    leq(np.linalg.eigvalsh(kernels[0])[0], -1e-6)
    psi = basis[:, ::n-1] @ unit(1 + rng.random(h))
    r = np.abs(psi)
    z = psi / r
    equal(p0 @ r, r)
    equal(p0 @ psi, 0)
    v0 = np.array(heads).T
    theta = np.array(theta)
    order = np.argsort(-(r @ v0 + np.abs(theta - 1)))
    for cut in (0, 1, 3, 5):
        keep = order[cut:]
        d = v0[:, keep]
        t = theta[keep]
        gram = d.T @ d
        cross = gram - np.eye(len(keep))
        a = d.T @ r
        m = a @ a
        test = rng.random(h*n)
        leq(norm(t * (d.T @ test))**2,
            sum(norm(kernels[i] @ test)**2 for i in keep))
        leq(sum(norm(kernels[i] @ test)**2 for i in keep), norm(u @ test)**2)
        equal(op(cross), np.linalg.eigvalsh(cross)[-1])
        leq(op(cross), (lam / t.min())**2 - 1)
        rem = u @ d - d * t
        leq(0, rem.min())
        leq(op(rem)**2, (lam**2 - t.min()**2) * op(d)**2)

        signs = np.array(list(product((-1, 1), repeat=len(keep)))).T
        f = (d * a) @ signs
        v = u @ p0 @ f
        delta = .43
        clip = psi[:, None] * v / np.maximum(np.abs(v), delta * r[:, None])
        zv = z[:, None] * v
        leq(m - np.sqrt(2 * op(cross) * m), r @ np.abs(f))
        equal(np.mean(np.sum((v - f)**2, axis=0)),
              norm((u @ p0 @ d - d) * a)**2)
        leq(r @ np.abs(v) - delta, np.sum(zv.conj() * clip, axis=0).real)
        equal(p0 @ clip, 0)
        leq(norm(clip)**2, clip.shape[1])

        def energy(x):
            return np.sum(x.conj() * (x - u @ x), axis=0).real

        joint = np.outer(g, g) * u
        ratio = psi / g
        equal(np.sum(joint * np.abs(np.subtract.outer(ratio, ratio))**2),
              2 * energy(psi))
        leq(energy(clip), 2 * energy(psi) + 2 * energy(v) / delta**2)
        low = basis[:, eig > .01]
        cov = low.conj().T @ (z[:, None] * (u @ p0 @ d))
        equal(norm(low.conj().T @ zv)**2 / signs.shape[1], norm(cov * a)**2)
        leq(norm(cov * a)**2, a.max()**2 * low.shape[1] * op(d)**2)

        b = d @ d.T
        residue = u - b
        leq(np.abs(residue @ d), rem + d * np.abs(t - 1) + d @ cross)
        sq = residue @ residue
        equal(u @ u, b @ u + residue @ b + sq)
        q = u @ r
        right = unit(rng.random(h * n))
        for rank in (1, 3, 7):
            x, values, y = np.linalg.svd(sq)
            approx = (x[:, :rank] * values[:rank]) @ y[:rank]
            leq(norm(sq - approx), norm(residue)**2 / sqrt(rank))
            bound = (norm(d.T @ q) * norm(d.T @ u @ right)
                     + op(np.abs(residue @ d)) * op(d)
                     + norm(residue)**2 / sqrt(rank))
            leq(q @ np.abs(u @ u - approx) @ right, bound)
    print("SP4, SP10–22   positive heads, 212 sign choices, rank tails    ok")


def tensor_test():
    # 正交符号矩阵使三因子测试衰减，全变差却固定
    matrix = np.ones((1, 1))
    for _ in range(6):
        matrix = np.block([[matrix, matrix], [matrix, -matrix]])
    n = matrix.shape[0]
    signed = np.stack([matrix, -matrix], axis=1) / (2 * n*n)
    equal(signed.sum(axis=1), 0)
    equal(np.abs(signed).sum(), 1)
    equal(op(matrix) / n, 1 / sqrt(n))
    leq(0, 1 / (2 * n*n) + signed)
    # SP25 用两个原张量各自的平均误差，不把此误差乘分割格数
    data = rng.normal(size=(16, 7, 20))
    q = unit(1 + rng.random(16))**2
    p = unit(1 + rng.random(20))**2

    def average(prob, count):
        bins = np.arange(len(prob)) % count
        same = np.equal.outer(bins, bins)
        return prob[:, None] * same / (same @ prob)[None, :]

    left = average(q, 4)
    right = average(p, 3)
    equal(left @ left, left)
    equal(right @ right, right)
    dx = np.einsum("ij,jak->iak", left, data)
    dy = data @ right.T
    both = dx @ right.T
    leq(np.abs(data - both).sum(),
        np.abs(data - dx).sum() + np.abs(data - dy).sum())
    costs = []
    for i in range(4):
        for j in range(3):
            cell = data[np.arange(16) % 4 == i][:, :, np.arange(20) % 3 == j]
            costs.append(np.abs(cell.sum(axis=(0, 2))).sum())
    equal(np.abs(both).sum(), sum(costs))
    print("SP23–25        signed tensor and two conditional averages     ok")


def fourier(t, h, n, basis, weights, eta):
    """一端有限平移 Fourier 与独立谱分解分别给同一读数。"""
    size = h * n
    rows = np.arange(size).reshape(h, n)
    shifts = [np.roll(rows, -j, axis=1).ravel() for j in range(n)]
    orbit = np.array([t[:, move] for move in shifts])
    coeff = np.fft.ifft(orbit, axis=0)
    m = coeff[0].real
    ratios = np.abs(coeff[1:]) / m
    active = ratios.max(axis=0) >= eta
    p0 = np.kron(np.eye(h), np.ones((n, n)) / n)
    n_s = weights.sum()
    n_2s = weights @ weights
    equal(m, t @ p0)
    equal(np.trace(t - m), n_s)
    equal(norm(t - m)**2, n_2s)
    equal(coeff.sum(axis=0), t)
    for j in range(1, n):
        v = basis[:, j-1::n-1]
        equal(coeff[j], t @ v @ v.conj().T)
    for move in shifts:
        equal(active[:, move], active)
        equal(active[move, :], active)
    ell = np.abs(coeff[1:]).sum(axis=0)
    spectral = (np.abs(basis) * weights) @ np.abs(basis).T
    leq(ell, spectral)
    leq(np.sum(m * ell), n_s)
    leq(np.sum(t * ell), n_s)
    leq(t[active], (1 + 1 / eta) * ell[active])
    mass = np.sum(t[active]**2)
    equal(mass, norm(coeff[:, active])**2)
    leq(n_2s - eta * n_s, mass)
    leq(max(0, weights.max() - eta)**2, mass)
    leq(mass, n_2s + n_s / eta)
    residual = (t * ~active) @ (np.eye(size) - p0)
    leq(op(residual), eta)
    leq(norm(residual)**2, eta * n_s)
    return m, active, spectral


def open_bridge_test():
    h, n = 2, 3
    size = h*n
    k, g, p0, basis, eigen = kernel(h, n)
    k2 = k @ k
    t = k2 @ k2
    weights = eigen**4
    eta = .004
    m, active, spectral = fourier(t, h, n, basis, weights, eta)
    psi = basis[:, 0]
    r = np.abs(psi)
    phase = np.exp(2j*pi*np.arange(size) / n)
    equal(r * phase, psi)
    b = r @ t @ r
    z = norm(t)**2

    # 枚举前半弧五片，后半弧的和只用反向的 t
    paths = np.indices((size,)*5).reshape((5, -1))
    start, obs1, cut, obs2, end = paths
    raw = k[paths[:-1], paths[1:]].prod(axis=0)
    q = raw * r[start] * r[end] / b
    p = raw * t[end, start] / z
    equal(p.sum(), 1)
    equal(q.sum(), 1)
    weight = np.outer(r, r)
    ratio = np.full_like(t, np.inf)
    np.divide(t, weight, out=ratio, where=weight > 0)
    equal(q / p, z / (b * ratio[start, end]))
    equal(np.sum(q*q / p), z / b**2)
    leq(sum(q[q > 0] * np.log(q[q > 0] / p[q > 0])), np.log(z / b**2))
    for threshold in (.5, 1., 1.5, 2.):
        event = ratio[start, end] <= threshold
        leq(q[event].sum(), threshold / b)
        leq(b**2 * q[event].sum()**2 / z, p[event].sum())
        leq(p[event].sum(), threshold * b / z)
    # SP33、36 的分区上界允许任意真实非负 B'，取一个非平凡低秩项
    proxy = .61 * np.outer(g, g)
    remainder = t - proxy
    bj = np.linalg.norm(remainder, axis=0)
    for threshold in (.9, 2., 5.):
        leq(np.sum(weight * t * (ratio > threshold)),
            2 * r @ proxy @ r + 4 * norm(remainder)**2 / threshold)
        good = t <= threshold * np.outer(r, bj)
        leq(norm((t * ~good).T @ r),
            2 * norm(proxy.T @ r) + 4 * norm(bj) / threshold)
        leq(norm(t * good)**2, threshold * norm(bj))

    # 真实观测只记内点标签，先给两端，再加给中间一片
    j1, j2 = obs1 // n, obs2 // n
    ordered = np.zeros((size, size, h, h))
    split = np.zeros((size, size, size, h, h))
    np.add.at(ordered, (start, end, j1, j2), raw)
    np.add.at(split, (start, cut, end, j1, j2), raw)
    equal(ordered.sum(axis=(2, 3)), t)
    equal(split.sum(axis=1), ordered)
    conditional = ordered / t[:, :, None, None]
    single = np.stack([k[:, i*n:(i+1)*n] @ k[i*n:(i+1)*n, :] / k2
                       for i in range(h)], axis=-1)
    cond_split = (split / (k2[:, :, None] * k2[None, :, :])[:, :, :, None, None])
    equal(cond_split, single[:, :, None, :, None] * single[None, :, :, None, :])
    gaps = np.zeros_like(t)
    sigma = np.array([1., 0.])
    product_law = np.outer(sigma, sigma)
    for a, d in product(range(size), repeat=2):
        law = conditional[a, d]
        first = law.sum(axis=1)
        gaps[a, d] = tv(law, np.outer(first, first))
        leq(gaps[a, d], 3 * tv(law, product_law))
        split_cost = np.array([tv(cond_split[a, c, d], product_law)
                               for c in range(size)])
        joint_upper = [tv(single[a, c], sigma) + tv(single[c, d], sigma)
                       for c in range(size)]
        leq(split_cost, joint_upper)
        leq(tv(law, product_law), (k2[a] * k2[:, d]) @ split_cost / t[a, d])
    leq(np.sum(t**2 * active * gaps), (1 + 1/eta) * np.sum(spectral * t * gaps))
    outside = active & (gaps > .09)
    kept = active & ~outside
    lost = (t * ~kept) @ (np.eye(size) - p0)
    leq(op(lost), eta + norm(t * outside))
    leq(norm(lost), sqrt(eta * weights.sum()) + norm(t * outside))

    # 相位增量、条件信息及带符号推前
    step = phase[start].conj() * phase[end]
    for j in (-2, -1, 1, 2):
        v = r * phase**j
        equal(b * q @ step**j, np.vdot(v, t @ v))
        leq(weights[0]**(j*j), (b * q @ step**j).real)
    hit = np.isclose(step, 1)
    phase_mass = np.bincount(start[hit] % n, weights=q[hit], minlength=n)
    equal(phase_mass / phase_mass.sum(), np.ones(n) / n)
    probs = np.zeros((h, h, n, n))
    np.add.at(probs, (j1, j2, start % n, end % n), q)
    info = 0.
    for cell in probs.reshape((-1, n, n)):
        if cell.sum() == 0:
            continue
        prob = cell / cell.sum()
        independent = np.outer(prob.sum(axis=1), prob.sum(axis=0))
        equal(prob.sum(axis=1), np.ones(n)/n)
        equal(prob.sum(axis=0), np.ones(n)/n)
        nz = prob > 0
        info += np.sum(cell[nz] * np.log(prob[nz] / independent[nz]))
    leq(.5 * abs(q @ step)**2, info)
    contrast = z * p * (1 - m[start, end] / t[start, end])
    signed = np.zeros((h, h))
    np.add.at(signed, (j1, j2), contrast)
    from_modes = np.einsum("xyab,xi,yi,i->ab", ordered, basis, basis.conj(), weights)
    equal(signed, from_modes)
    equal(signed.sum(), weights @ weights)
    leq(np.abs(contrast).sum(), weights.sum())
    print("SP26–46, 52–56  7776 paths, exterior, phase, signed pushforward  ok")


def screen_test():
    report = []
    for h in (2, 4, 8, 16, 32):
        n = 5
        k, g, p0, basis, eig = kernel(h, n)
        eta = .08
        m, active, spectral = fourier(k, h, n, basis, eig, eta)
        # 对比误用的掩码。恒定正规核没有非零角色，按两端相位相等剪后却有。
        match = np.equal.outer(np.arange(h*n) % n, np.arange(h*n) % n)
        uniform = np.ones_like(k) / (h*n)
        nonzero = np.eye(h*n) - p0
        equal(op(uniform @ nonzero), 0)
        equal(op((uniform * match) @ nonzero), 1/n)
        mass = h * norm(k * active)**2 / norm(k)**2
        report.append((h, mass))
        leq(.1, mass)
        leq(mass, 10)
    print("SP48–50        translation screen and noninvariant mask      ok")
    print("h P(H)  " + "  ".join(f"h={h} → {mass:.6f}" for h, mass in report))


def orbit_test():
    h, n = 3, 5
    size = h * n
    k, g, p0, basis, eig = kernel(h, n)
    t = k @ k
    m1, m2 = k @ p0, t @ p0
    shifts = np.array([np.roll(np.arange(size).reshape(h, n), -i,
                               axis=1).ravel() for i in range(n)])
    f1 = np.array([k[:, move] / m1 for move in shifts])
    f2 = np.array([t[:, move] / m2 for move in shifts])
    equal(f1.mean(axis=0), np.ones_like(k))
    equal(f2.mean(axis=0), np.ones_like(k))
    middle = m1[:, :, None] * m1[None, :, :] / m2[:, None, :]
    convolved = []
    for angle in range(n):
        conv = np.mean([f1[j, :, :, None] * f1[(angle-j) % n, None, :, :]
                        for j in range(n)], axis=0)
        equal((middle * conv).sum(axis=1), f2[angle])
        convolved.append(conv)
    lower = np.min(convolved, axis=0)
    leq(np.sum(middle * lower, axis=1), f2.min(axis=0))
    for threshold in (.1, .3, .75, .95):
        leq((f2.min(axis=0) < threshold) * .5,
            np.sum(middle * (lower < 2 * threshold), axis=1))
    # 内点读原标签与读整相位的最坏配准 TV，二者不应混同
    def diameter(obs, count):
        probs = np.stack([k[:, obs == j] @ k[obs == j, :] / t
                          for j in range(count)], axis=2)
        # 对每一对慢标签穷举 25 组配准，不按单独的相位裁剪
        omega = np.zeros_like(t)
        for x, y in product(range(0, size, n), repeat=2):
            orbit = np.ix_(shifts[:, x], shifts[:, y])
            cells = probs[orbit].reshape((-1, count))
            equal(cells.sum(axis=1), np.ones(n*n))
            omega[orbit] = np.abs(cells[:, None] - cells[None, :]).sum(axis=2).max()/2
            tilt = t[orbit].ravel()**2
            tilt /= tilt.sum()
            default = np.ones(n*n) / (n*n)
            affinity = np.sqrt(default * tilt).sum()
            equal(affinity, 1 / np.sqrt(np.mean(f2[:, x, y]**2)))
            leq(1 - affinity, tv(default, tilt))
            eta = .03
            if np.max(np.abs(np.fft.fft(f2[:, x, y])[1:])) >= eta * n:
                leq(1 - 1 / sqrt(1 + eta**2), tv(default, tilt))
            leq(tv(default @ cells, tilt @ cells), omega[x, y])
        freq = np.fft.ifft(f2 * m2, axis=0)[1:]
        squares = (np.abs(freq)**2).sum(axis=0)
        leq(np.sum(omega * squares),
            np.sum(omega * m2 * np.abs(freq).sum(axis=0)))
        bad = omega > .5 * omega[0, 0]
        equal(norm((t * bad) @ (np.eye(size) - p0))**2, np.sum(squares[bad]))
        return omega[0, 0]

    coarse = diameter(np.arange(size) // n, h)
    full = diameter(np.arange(size) % n, n)
    leq(coarse, full)
    leq(.1, full)
    print(f"SP57–64c       orbit convolution, label TV {coarse:.5g}, "
          f"phase TV {full:.5g}    ok")


def gaussian_test():
    # 实零标记 Gaussian，单一热本征根仅在一个标签上有支撑。
    # 截断方差可直接积分，不使用蒙特卡洛。
    h, n = 12, 5
    t, g, p0, basis, eig = kernel(h, n)
    high = np.eye(h*n) - p0
    t2 = t @ t
    diag_zero = np.diag(t2 @ p0)
    diag_nonzero = np.diag(t @ high)
    diag_nonzero2 = np.diag(t2 @ high)
    d = 1 + (h - 1) * (1 - .30 / h)**2 * (-np.log(1 - .30 / h))
    c0 = erfc(1 / sqrt(2))
    equal(diag_zero, np.sum((t @ p0)**2, axis=1))
    equal(diag_nonzero, (np.abs(basis)**2) @ eig)
    equal(diag_nonzero2, (np.abs(basis)**2) @ eig**2)
    for j in (1, 4, 16, 128):
        active = diag_zero <= j * d * diag_nonzero
        leq(np.diag(t2)[active].sum(), j * d * eig.sum() + eig @ eig)
        equal(norm((t @ high)[~active])**2, diag_nonzero2[~active].sum())
        for i, lam in enumerate(eig):
            r = np.abs(basis[:, i])
            where = np.argmax(r)
            delta2 = j * d * lam
            a = sqrt(delta2 / diag_zero[where]) * r[where]
            # E min(1, Z²/a²) for Z ~ N(0,1)
            var = (erfc(a/sqrt(2)) +
                   (erf(a/sqrt(2)) - sqrt(2/pi) * a * exp(-a*a/2)) / a**2)
            leq(c0 * norm(r[~active])**2, var)
            leq(var, 1 / delta2)
            leq(var * (1 - lam), 2 * (-np.log(lam) + (d - 1) / delta2))
    print("SP65–68        one-slice screen and exact clipped moments    ok")


if __name__ == "__main__":
    sign_test()
    tensor_test()
    open_bridge_test()
    screen_test()
    orbit_test()
    gaussian_test()
    print(f"{checks} finite comparisons passed. No Wilson limit inferred.")

