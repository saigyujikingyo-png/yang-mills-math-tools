"""第 160 轮单圆角向读数。离线确定性复算。"""

from itertools import combinations, product
from math import pi
from pathlib import Path
import re

import numpy as np


rng = np.random.default_rng(160_1712)
ncheck = 0


def require(value):
    global ncheck
    arr = np.asarray(value)
    if not np.all(arr):
        raise AssertionError((arr.shape, np.argwhere(~arr)[:10]))
    ncheck += arr.size


def close(x, y, tol=4e-10):
    require(np.abs(np.asarray(x) - y) <= tol * (1.0 + np.abs(y)))


def mul(x, y):
    v, w = x[..., 1:], y[..., 1:]
    out = np.empty(np.broadcast_shapes(x.shape, y.shape))
    out[..., 0] = x[..., 0] * y[..., 0] - (v * w).sum(axis=-1)
    out[..., 1:] = x[..., :1] * w + y[..., :1] * v + np.cross(v, w)
    return out


def normalize(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def flat_rank():
    """平坦背景的协变旋度按格 Fourier 及伴随扭相直接求秩。"""
    pairs = list(combinations(range(4), 2))
    for length in (4, 6, 8):
        n = np.array(list(product(range(length), repeat=4)))
        for angles, central in [
            ([0., 0., 0., 0.], True),
            ([pi, pi, 0., 0.], True),
            ([0., 0., pi / 5, 0.], False),
            ([0.218, 1.13, pi, 0.], False),
        ]:
            total = 0
            for charge in (-2, 0, 2):
                d = np.exp(1j * (2 * pi * n + charge * np.array(angles)) / length) - 1
                curl = np.zeros((len(n), 6, 4), dtype=complex)
                for k, (i, j) in enumerate(pairs):
                    curl[:, k, j] = d[:, i]
                    curl[:, k, i] = -d[:, j]
                close((curl @ d[..., None])[..., 0], 0)
                ranks = np.linalg.matrix_rank(curl, tol=1e-9)
                require((ranks == 3) | (ranks == 0))
                total += ranks.sum()
            require(total == 9 * length**4 - (9 if central else 3))
    print("AG2 平坦旋度秩与全中心例外通过")


def lattice(length):
    vertices = np.arange(length**4).reshape((length,) * 4)
    faces = []
    for i, j in combinations(range(4), 2):
        faces.append(np.stack([4 * vertices + i, 4 * np.roll(vertices, -1, i) + j,
                               4 * np.roll(vertices, -1, j) + i, 4 * vertices + j],
                              axis=-1))
    return np.stack(faces, axis=-2).reshape(-1, 4)


def face_real(x):
    return (mul(x[:, 0], x[:, 1]) * mul(x[:, 3], x[:, 2])).sum(-1)


def weight(length, ell):
    k = np.arange(length)
    u = np.maximum(0., 1. - np.minimum(k, length - k) / ell)
    close(u.sum(), ell)
    w = (length / ell)**4 * np.einsum("a,b,c,d->abcd", u, u, u, u)
    close(w.mean(), 1.)
    return w


def angle_motion():
    """小格只验恒等式，半宽取值不用于删边概率。"""
    length = 8
    volume = length**4
    faces = lattice(length)
    theta = np.array([0.87, 0.21, 0.58, 1.22]) / length
    base = np.stack([np.cos(theta), np.sin(theta), theta * 0, theta * 0], axis=-1)
    base = np.tile(base, (volume, 1))
    close(face_real(base[faces]), 1.)
    beta = 5.
    noise = rng.normal(size=base.shape)
    high = 0.
    for eps in (0.05, 0.002, 0.0002):
        x = normalize(base + eps * noise)
        sf = 1 - face_real(x[faces])
        for edge in rng.choice(4 * volume, 9, replace=False):
            ids, slots = np.where(faces == edge)
            require(len(ids) == 6)
            four = x[faces[ids]].copy()
            projected = []
            for unit in np.eye(4):
                four[np.arange(6), slots] = unit
                projected.append(face_real(four))
            coefficients = np.array(projected).T
            old = x[edge]
            close(1 - coefficients @ old, sf[ids])
            force = coefficients.sum(0)
            axis = normalize(force)
            new = 2 * (axis @ old) * axis - old
            close(np.linalg.norm(new), 1.)
            four[np.arange(6), slots] = new
            sf_new = 1 - face_real(four)
            t = sf[ids].sum()
            close(sf_new.sum(), t)
            require(np.sum((old - new)**2) <= 8 * t + 1e-12)
            delta = sf_new - sf[ids]
            roots = np.array(np.unravel_index(ids // 6, (length,) * 4)).T
            for ell in (2, 3, 4):
                w = weight(length, ell)
                weights = np.stack([np.roll(w, tuple(y), axis=(0, 1, 2, 3)).ravel()
                                    for y in roots], axis=1)
                edge_y = tuple(np.unravel_index(edge // 4, (length,) * 4))
                reference = np.roll(w, edge_y, axis=(0, 1, 2, 3)).reshape(-1, 1)
                d = beta / np.sqrt(volume) * (weights @ delta)
                close(d, beta / np.sqrt(volume) * ((weights - reference) @ delta))
                close(d.mean(), 0.)
                ratio = np.mean(d**2) * volume * length**2 / (
                    (length / ell)**6 * (beta * t)**2)
                require(ratio <= 4 * 3**4)
                high = max(high, ratio)
    print("AG4、AG6、AG9 原面守恒及梯度比最大值", round(high, 8))


def profile(field, radius):
    centered = field - field.mean(axis=-1, keepdims=True)
    spread = (centered * centered).mean(-1, keepdims=True)
    return centered / np.sqrt(field.shape[-1] * (radius**2 + spread))


def finite_spectrum():
    """多壳可逆链分别保留壳和稀有附加固定方向。"""
    mass = np.array([.15, .30, .05, .499, .001])
    nj, nz = 6, 8
    cells = np.array(list(product(range(len(mass)), range(nj), range(nz))))
    s, j, z = cells.T
    rows = len(s)
    rho = mass[s] / nj / nz
    close(rho.sum(), 1.)
    b = np.eye(nj)[j]
    phase = rng.normal(size=(len(mass), nj, nz))
    yx = np.stack([np.roll(phase, offset, axis=2)[s, j, z]
                   for offset in range(nz)], axis=1)
    psi = profile(yx, .75)
    close(psi.sum(1), 0.)
    require((psi * psi).sum(1) <= 1)
    drift = rng.normal(size=yx.shape) * .1
    require(.75**2 * np.sum((psi - profile(yx + drift, .75))**2, axis=1)
            <= np.mean(drift**2, axis=1) + 1e-13)
    products = (b[:, :, None] * psi[:, None, :]).reshape(rows, -1)
    col = np.hstack([b, products])
    close(np.sum(col * col, axis=1), 1 + np.sum(psi * psi, axis=1))
    group = (s[:, None] == s).astype(float) / nj / nz
    group_j = ((s[:, None] == s) & (j[:, None] == j)).astype(float) / nz
    close(group @ products, 0.)
    close(group @ group, group)
    mask = (s == len(mass) - 1).astype(float)[:, None]
    fixed = group * (1 - mask) + group_j * mask
    close(fixed @ fixed, fixed)
    close(group @ fixed, group)
    excess = np.sum(rho[:, None] * ((fixed - group) @ col)**2)
    require(0 < excess <= 8 * mass[-1])
    wcol = np.sqrt(rho)[:, None] * col
    op2 = np.linalg.norm(wcol, ord=2)**2
    require(op2 <= 2 / nj)
    for a, c in ((.002, .03), (.015, .36), (.1, .67)):
        chain = a * fixed + (c - a) * group_j + (1 - c) * np.eye(rows)
        close(chain @ fixed, fixed)
        close(rho @ chain, rho)
        lam, vectors = np.linalg.eigh(chain)
        require((lam >= -1e-11) & (lam <= 1 + 1e-11))
        masses = ((vectors.T @ wcol)**2).sum(1)
        close(np.dot(1 - lam, masses), np.sum(wcol * (wcol - chain @ wcol)))
        res = np.sum(rho[:, None] * (col - fixed @ col)**2)
        for d in (.01, .08, .5, .8):
            window = (lam >= 1 - d - 1e-11) & (lam < 1 - 1e-9)
            trace = masses[window].sum()
            require(trace + 1e-10 >= res - np.dot(1 - lam, masses) / d)
            rank = np.linalg.matrix_rank(vectors[:, window].T @ wcol, tol=1e-9)
            require(trace <= rank * op2 + 1e-10)
            for m in (0, 2, 6, 25, 1024):
                corr = np.sum(wcol * (np.linalg.matrix_power(chain, m) @ wcol))
                plateau = np.sum(wcol * (fixed @ wcol))
                require(corr - plateau + 5e-10 >= (1 - d)**m * trace)
    # 平移压缩的复指数取高斯平均，复数差平方化为实核。
    dist2 = np.sum((psi[:, None, :] - psi[None, :, :])**2, axis=-1)
    kernel = np.exp(-dist2 / 2)
    norm2 = np.sum(group_j * (1 - kernel), axis=1)
    require(norm2 >= (1 - np.exp(-2)) / 2 * (psi * psi).sum(1) - 1e-12)
    for _ in range(8):
        a = rng.normal(size=nz)
        f = np.exp(1j * (psi @ a))
        t = f - group_j @ f
        close(group @ (t[:, None] * b), 0.)
        require(np.abs(t) <= 2.)
    print("AG8、AG11–15 有限链的固定空间、带内秩与压缩通过")


def lists_and_bins():
    """条件能量在每段一单位长区间上均匀，薄坏行集中到一个箱。"""
    for count in (80, 128, 256):
        centers = 4 * np.arange(count, dtype=float)
        for width in (1, 2, 4):
            for failure in (.01, .035, .085):
                nbin = count // width + 1
                sentinel = nbin - 1
                emission = np.zeros((count, nbin))
                emission[np.arange(count), np.arange(count) // width] = 1 - failure
                emission[:, sentinel] = failure
                joint = emission.T @ emission / count
                q = joint.sum(axis=1)
                close(q, joint.sum(axis=0))
                posterior_hit = np.zeros_like(emission)
                b = 1.
                # 解码区取各条件支持，空隙统一归零号。
                values = np.r_[centers, -100.]
                lengths = np.maximum(0., np.minimum(values[:, None] + b, centers + .5)
                                     - np.maximum(values[:, None] - b, centers - .5))
                lengths[:, 0] += 2 * b - lengths.sum(axis=1)
                flags = lengths >= .5
                require(flags.sum(1) <= 4 * b)
                require(flags[np.arange(count), np.arange(count)])
                posterior_hit[np.arange(count), np.arange(count) // width] = 1.
                posterior_hit[:, sentinel] = flags[-1]
                qgood = (posterior_hit * emission).mean(0)
                require(qgood.sum() >= 1 - 2 * failure)
                keep = (q <= 2 * qgood + 1e-14)
                require(not keep[-1])
                require(q[~keep].sum() <= 2 * (1 - qgood.sum()) + 1e-12)
                mismatch = 1 - np.trace(joint)
                conditional_mismatch = 1 - np.diag(joint) / q
                keep &= (conditional_mismatch <= np.sqrt(mismatch))
                require(np.sum(keep) == count // width)
                prod = q[:, None] * q
                event = np.diag(keep)
                require(prod[event].sum() <= q[keep].max() + 1e-12)
                for threshold in (1., 4., 16., 38.):
                    small = joint <= threshold * prod
                    require(joint[small].sum() <= 1 - joint[event].sum()
                            + threshold * prod[event].sum() + 1e-12)
                good = np.flatnonzero(keep)
                for _ in range(3):
                    f = np.zeros(nbin)
                    f[good] = rng.normal(size=len(good))
                    diff = np.sum(joint * (f[:, None] - f)**2)
                    require(diff <= 4 * np.sqrt(mismatch) * np.dot(q, f**2))
    print("AG17–21 分箱上界及罕见坏行删除通过")


def conditional_sum():
    """用半圆权求积和截断 Fourier 反演核对条件和的局部高斯尺度。"""
    nodes = 520
    theta = np.arange(1, nodes + 1) * pi / (nodes + 1)
    t = np.cos(theta)
    freq = np.linspace(0., 22., 2001)
    y = np.linspace(-4., 4., 81)
    cosine = np.exp(-1j * y[:, None] * freq[None, :])
    cosine[:, [0, -1]] *= .5
    norms = []
    for a in (4., 12., 50.):
        z = a * (1 - t)
        p = np.sin(theta)**2 * np.exp(-z)
        p /= p.sum()
        z = z - p @ z
        var = p @ z**2
        require(.5 < var < 2.)
        target = np.exp(-y**2 / (2 * var)) / np.sqrt(2 * pi * var)
        for n in (8, 32, 128):
            phi = np.exp(1j * np.outer(freq / np.sqrt(n), z)) @ p
            close(phi[0], 1.)
            estimate = (cosine @ phi**n).real * (freq[1] - freq[0]) / pi
            norms.append(np.max(np.abs(estimate - target)) * np.sqrt(n))
            require(norms[-1] < .35)
    print("AG24 条件和密度误差乘根号项数的最大值", round(max(norms), 8))


def exponential_tilt():
    """倾斜时保持原半圆权，检查标准化、逆变换及两端方差。"""
    theta = np.arange(1, 401) * pi / 401
    raw = np.sin(theta)**2
    for a in (0.02, .5, 2., 4., 13., 125.):
        z = a * (1 - np.cos(theta))
        p = raw * np.exp(-z)
        p /= p.sum()
        z0 = z - p @ z
        for t in np.linspace(-.5, .5, 9):
            q = 1 - t
            tilted = p * np.exp(t * z0)
            cgf = np.log(tilted.sum())
            tilted /= tilted.sum()
            direct = raw * np.exp(-q * z)
            direct /= direct.sum()
            close(tilted, direct)
            close(p, tilted * np.exp(cgf - t * z0))
            require(cgf >= -2e-14)
            mean = tilted @ z0
            var = tilted @ (z0 - mean)**2
            require(var <= 7.)
            if a >= 4:
                require(var >= .35)
                require(cgf - t * mean >= -mean**2 / .35 - 1e-13)
    print("AG24–27 指数倾斜、方差与撤回因子通过")


def change_scale():
    for li in (12, 16, 19):
        ell = 4
        box = rng.uniform(size=(2 * ell - 1,) * 4)
        local = []
        for lj in (li, 2 * li, 2 * li + 1):
            w = weight(lj, ell)
            slots = np.arange(1 - ell, ell) % lj
            support = np.ix_(*([slots] * 4))
            local.append(np.sum(w[support] * box) / lj**2)
        for lj, value in zip((li, 2 * li, 2 * li + 1), local):
            close(value / (lj / li)**2, local[0])
    for x in (32, 95, 130, 4096, 61000):
        alpha = 2**int(np.log2(x) / 2)
        require(x / 4 < alpha**2 <= x)
        for steps in range(6):
            length = x**(steps + 1)
            for _ in range(steps):
                length = length / alpha**2 + np.sqrt(x) * alpha
            require(length <= 2 * 4**steps * x)
    print("AG28–32 整格缩放与多项式区间回推通过")


def soft_bins():
    """近号尺度小于全号规模时的误差预算和软分箱。"""
    width, radius = 77, 4
    points = rng.integers(-400, 400, size=117)
    mass = rng.exponential(size=len(points))
    mass /= mass.sum()
    shifts = np.arange(width) + .5
    frac = (points[:, None] - shifts[None, :]) % width
    transition = (frac < radius) | (frac > width - radius)
    close(np.mean(mass @ transition), 2 * radius / width)
    offset = shifts[np.argmin(mass @ transition)]
    pos = np.arange(-600., 600., .5)
    raw = (pos - offset) / width
    indices = (np.floor(raw) + 12).astype(int)
    t = (pos - offset) % width
    left = np.maximum(radius - t, 0) / (2 * radius)
    right = np.maximum(radius - (width - t), 0) / (2 * radius)
    eye = np.eye(26)
    v = (eye[indices - 1] * left[:, None] + eye[indices + 1] * right[:, None]
         + eye[indices] * (1 - left - right)[:, None])
    close(v.sum(axis=1), 1.)
    require(v >= 0)
    require(np.linalg.norm(np.diff(v, axis=0), axis=1) <= .5 / radius)
    for n, x in ((17, 150000), (500, 600), (7000, 7000)):
        for eps in (.05, .2, .5):
            gamma, eta = eps / 10, eps / 8
            cost = 1 / x + n**(6 * gamma) / n**(2 - 2 * eta)
            gap = 1 / n + x / n**(3 - eps)
            require(cost / gap <= n / x)
    print("AG33–34 插值带、单纯形和小规模预算通过")


def manuscript():
    doc = Path(__file__).with_name("README.md")
    body = doc.read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{AG(\d+)\}", body)
    require([int(k) for k in tags] == list(range(1, 35)))
    require(body.count(r"\[") == body.count(r"\]"))
    require(body.count(r"\(") == body.count(r"\)"))
    for relative in re.findall(r"\]\((\.\./[^)]+)\)", body):
        require((doc.parent / relative).is_file())


if __name__ == "__main__":
    flat_rank()
    angle_motion()
    finite_spectrum()
    lists_and_bins()
    conditional_sum()
    exponential_tilt()
    change_scale()
    soft_bins()
    manuscript()
    print(f"通过 {ncheck} 项确定性比较，未使用生产样本。")
