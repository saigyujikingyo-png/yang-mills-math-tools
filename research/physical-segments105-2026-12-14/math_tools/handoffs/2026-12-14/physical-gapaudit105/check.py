"""第 105 轮小空间下端与真实八段压制的离线有限回归。只读，不联网。"""

from fractions import Fraction as Fr
from itertools import product
from math import ceil, cos, exp, log, pi, sqrt

import numpy as np


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def near(x, y, eps=1e-10):
    return np.allclose(x, y, rtol=eps, atol=eps)


def op(a):
    return float(np.linalg.norm(a, 2))


def hs2(a):
    return float(np.sum(np.abs(a) ** 2))


def quaternion(a, b):
    # 正号、负号各四个，次序 1,i,j,k。第三个二进制位为符号位。
    i, j = a % 4, b % 4
    sign = (a // 4) ^ (b // 4)
    if i and j and (i == j or (i - j) % 3 == 1):
        sign ^= 1
    return (i ^ j) + 4 * sign


def count_q8():
    mul = quaternion
    group = range(8)
    require(all(mul(mul(a, b), c) == mul(a, mul(b, c))
                for a, b, c in product(group, repeat=3)), "Q8 结合律")
    invert = {a: next(b for b in group if mul(a, b) == 0) for a in group}

    def conj(a, b):
        return mul(mul(a, b), invert[a])

    triples = [x for x in product(group, repeat=3)
               if all(mul(a, b) == mul(b, a) for a, b in product(x, repeat=2))]
    gamma_images = {tuple(a % 4 for a in x) for x in triples}
    orbits = {min(tuple(conj(a, b) for b in x) for a in group) for x in triples}
    framed = sum(all(mul(c, t) == mul(t, c) for t in x)
                 for x in triples for c in group)
    require((len(gamma_images), len(orbits), framed) == (22, 92, 8 * 92),
            "有限商、全共轭与四元组计数")
    print(f"Q8 交换三元组 {len(triples)}，m={len(gamma_images)}，"
          f"ν={len(orbits)}，有限商全数 64。")


def outer_action():
    # SU(3) 复共轭在中心上给出的有限子群 Z3 ⋊ C2。
    def mul(a, b):
        return ((a[0] + (-1) ** a[1] * b[0]) % 3, a[1] ^ b[1])

    def inv(a):
        return ((-(-1) ** a[1] * a[0]) % 3, a[1])

    def prod(*args):
        val = (0, 0)
        for a in args:
            val = mul(val, a)
        return val

    orbit = {min(a, tuple((-b) % 3 for b in a)) for a in product(range(3), repeat=3)}
    require(len(orbit) == 14, "复共轭下中心三元组的轨道数")
    rng = np.random.default_rng(10551)
    n = 3
    sites = list(product(range(n), repeat=2))
    s = {x: (0, int(rng.integers(2))) for x in sites}
    base = {(x, i): (int(rng.integers(3)), 0) for x in sites for i in range(2)}

    def step(x, i):
        return tuple((b + int(j == i)) % n for j, b in enumerate(x))

    def oriented(f):
        return {(x, i): prod(inv(s[x]), base[x, i],
                              (f[i] * int(x[i] == n - 1), 0), s[step(x, i)])
                for x in sites for i in range(2)}

    def faces(u):
        return [prod(u[x, 0], u[step(x, 0), 1], inv(u[step(x, 1), 0]), inv(u[x, 1]))
                for x in sites]

    def loop(u, x, i):
        edges = []
        for _ in range(n):
            edges.append(u[x, i])
            x = step(x, i)
        return prod(*edges)

    flat = oriented((0, 0))
    for f in product(range(3), repeat=2):
        u = oriented(f)
        require(faces(u) == faces(flat), "投影分支固定后中心缝的面乘积")
        admissible = []
        for r in product(range(2), repeat=len(sites)):
            t = dict(zip(sites, r))
            if all((t[x] ^ u[x, i][1] ^ t[step(x, i)]) == 0 for x, i in u):
                admissible.append(t)
        require(len(admissible) == 2, "装饰积分中逐个计入根标架")
        for x, i in u:
            restored = prod(s[x], loop(u, x, i), inv(s[x]), inv((f[i], 0)))
            require(restored == loop(base, x, i), "共轭后有序读数的共同坐标")
    print("复共轭外作用 m=1，ν=14。二维有限子群回归中 9 种中心缝均通过。")


def common_seams():
    # 有限模型 (Z3 ⋊ C2) × Q8。以 Z3 模拟单位分支。
    # 三层 4²、12²、36² 共用实坐标。两个切口的 Q8 分量 i,j 不交换。
    unit = (0, 0, 0)
    rng = np.random.default_rng(10568)
    side, center = 36, (0, 18)
    strides = (1, 3, 9)

    def mul(a, b):
        return ((a[0] + (-1) ** a[1] * b[0]) % 3,
                a[1] ^ b[1], quaternion(a[2], b[2]))

    def inv(a):
        return ((-(-1) ** a[1] * a[0]) % 3, a[1], a[2] ^ (4 if a[2] % 4 else 0))

    def prod(*args):
        val = unit
        for a in args:
            val = mul(val, a)
        return val

    def proj(a):
        return (0, a[1], a[2])

    def conj_class(a):
        return min(prod(g, a, inv(g)) for g in group)

    def point(i):
        return list(product(range(0, side, i), repeat=2))

    def step(x, axis, i):
        return tuple((b + i * int(j == axis)) % side for j, b in enumerate(x))

    def inside(x):
        return min(x[0], side - x[0]) <= 11 and abs(x[1] - center[1]) <= 11

    group = list(product(range(3), range(2), range(8)))
    classes = {a: conj_class(a) for a in group}
    require(all(prod(a, inv(a)) == unit for a in group), "有限模型逆元")
    frames = {x: (0, int(rng.integers(2)), int(rng.integers(8))) for x in point(1)}
    r = {(i, x): frames[x] for i in strides for x in point(i)}
    r[1, center] = mul(frames[center], (0, 1, 2))
    r[3, center] = mul(frames[center], (0, 0, 3))
    v = {(i, x, a): (int(rng.integers(3)), 0, 0)
         for i in strides for x in point(i) for a in (0, 1)}
    v[1, center, 0] = (1, 1, 1)
    v[3, center, 0] = (2, 1, 3)
    f1, f2 = (1, 0, 1), (2, 0, 2)
    require(mul(f1, f2) != mul(f2, f1), "两份提升相互不交换")

    def field(f):
        def t(x):
            return inv(f) if inside(x) and x[0] > side // 2 else unit

        u, seam = {}, {}
        for (i, x, a), value in v.items():
            y = step(x, a, i)
            z = prod(t(x), f if y[0] < x[0] else unit, inv(t(y)))
            seam[i, x, a] = z
            u[i, x, a] = prod(inv(r[i, x]), value, z, r[i, y])
            require(prod(r[i, x], u[i, x, a], inv(r[i, y]), inv(z)) == value,
                    "全层切口的逐边反解")
        # 最粗有序圈的共同读数。此层无任何坏边。
        labels = []
        for x in point(9):
            h = prod(*(u[9, step(x, 0, 9 * j), 0] for j in range(4)))
            s = prod(inv(proj(t(x))), r[9, x])
            labels.append(prod(s, h, inv(s), inv(f)))
        return u, seam, labels

    def face(e, i, x):
        return prod(e[i, x, 0], e[i, step(x, 0, i), 1],
                    inv(e[i, step(x, 1, i), 0]), inv(e[i, x, 1]))

    def line(e, i, x, a):
        return prod(*(e[i // 3, step(x, a, j * i // 3), a] for j in range(3)))

    def checks(f):
        u, cut, labels = field(f)
        surfaces, match, bad = [], [], []
        for i in strides:
            for x in point(i):
                require(face(cut, i, x) == unit, "每层切口严格平坦")
                g = face(u, i, x)
                surfaces.append(classes[g])
                if proj(g) != unit:
                    bad.append(("面", i, x))
                if i > 1:
                    for a in (0, 1):
                        require(cut[i, x, a] == line(cut, i, x, a),
                                "粗根直线逐层相乘")
                        h = mul(u[i, x, a], inv(line(u, i, x, a)))
                        match.append(classes[h])
                        if proj(h) != unit:
                            bad.append(("边", i, x, a))
        require(any(a[0] == "面" for a in bad) and any(a[0] == "边" for a in bad),
                "异常样例同时有两种见证")
        return labels, surfaces, match, bad

    data = checks(f1)
    require(data == checks(f2) == checks(unit), "三份切口保持全部面、直线价及有序标记")
    print(f"三层同切口，非交换提升和外作用同时存在，共 {len(data[-1])} 个异常位置。")


def affinity_pushforward():
    rng = np.random.default_rng(10557)
    for _ in range(24):
        p = rng.exponential(size=(5, 7))
        left = rng.dirichlet(np.ones(3), size=5)
        right = rng.dirichlet(np.ones(4), size=7)
        new = left.T @ p @ right
        require(near(np.sum(new), np.sum(p)), "两端核保持总质量")
        require(op(np.sqrt(new)) + 1e-12 >= op(np.sqrt(p)), "平方根核的压缩单调性")
        a = rng.exponential(size=p.shape)
        require(hs2(np.sqrt(a) - np.sqrt(p)) <= np.sum(np.abs(a - p)),
                "总变差转平方根核误差")
    print("独立端点概率核对未归一联合律的平方根算子范数单调性通过。")


def transfer_ring():
    # K 是懒惰环行走两步。以下逐项在有理数上验算。
    def multiply(a, b):
        return [[sum(x * y for x, y in zip(row, col))
                 for col in zip(*b)] for row in a]

    for n in (8, 16, 32):
        walk = [[Fr(2 if i == j else int((i - j) % n in (1, n - 1)), 4)
                 for j in range(n)] for i in range(n)]
        k = multiply(walk, walk)
        b = sum(v * v for row in k for v in row)
        require(b == Fr(70 * n, 256), "环上热迹")
        # 密度平方根为两个相邻点上的 1/√2，以计数测度为底。
        cells = [(j, (j + 1) % n) for j in range(n)]
        ratios = [2 * k[x][y] for j in range(n)
                  for x in cells[j] for y in cells[(j + 1) % n]]
        require(min(ratios) == Fr(1, 8), "邻箱的核与密度平方根积之比")
        # 任何质量至少 1/16 的事件含有至少一个邻箱点对。
        weighted = min(k[x][y] ** 2 for x in cells[0] for y in cells[1])
        require(weighted == Fr(1, 256), "BΠ 的阈值下端")
        f = [Fr(int(i in cells[0])) for i in range(n)]
        factor = Fr(1, 128)
        for j in range(1, n // 2 + 1):
            kf = [sum(a * v for a, v in zip(row, f)) for row in k]
            f = [(x + y) / 2 for x, y in zip(f, kf)]
            require(all(f[i] >= factor ** j for i in cells[j]), "逐步正传播")
        require(sum(f[i] for i in cells[n // 2]) / 2 >= factor ** (n // 2),
                "端点交积")
    print("有理环核 B/n=70/256，BΠ 邻箱阈值恒为 1/256，三种环长的传播均通过。")


def lie_distance():
    rng = np.random.default_rng(10516)

    def bracket_defect(x):
        return sqrt(sum(float(np.sum(np.cross(x[i], x[j]) ** 2))
                        for i in range(4) for j in range(i)))

    ratios = []
    for scale in (1, 1e-2, 1e-5):
        w = np.array([[scale, 0., 0.], [0., scale, 0.], [0., 0., 0.], [0., 0., 0.]])
        require(near(sqrt(bracket_defect(w)), scale), "紧李代数 1/2 次指数样例")
        for _ in range(40):
            x = np.outer(rng.normal(size=4), rng.normal(size=3))
            x += scale * rng.normal(size=(4, 3))
            u, s, vt = np.linalg.svd(x, full_matrices=False)
            y = np.outer(u[:, 0] * s[0], vt[0])
            c = bracket_defect(x)
            require(near(c * c, sum(s[i] ** 2 * s[j] ** 2
                                    for i in range(3) for j in range(i))),
                    "二阶余子式")
            ratios.append(float(np.linalg.norm(x - y) / sqrt(c)))
            for t in (0., .25, .5, .75, 1.):
                defect = bracket_defect((1 - t) * x + t * y)
                require(defect <= c * 1.00001, "到最近秩一方向的线段")
    print(f"su(2) 最近交换四元组回归，距离/√括号范数最大 {max(ratios):.6f}。")


def time_covariance(n, phi, drop):
    k = np.arange(n)
    k = k[k != 0] if drop else k
    p = (2 * np.pi * k + phi) / n
    t = np.arange(n // 4, n // 4 + n // 8 + 1)
    basis = np.exp(1j * np.outer(t, p)) / sqrt(n)
    return (basis / (4 * np.sin(p / 2) ** 2)) @ basis.conj().T


def compare_covariances():
    def symmetric_divergence(a, b):
        result = .5 * (np.trace(np.linalg.solve(a, b))
                       + np.trace(np.linalg.solve(b, a)) - 2 * len(a))
        require(abs(result.imag) < 1e-7, "复化协方差散度为实")
        return float(result.real)

    results = []
    for n in (32, 64, 128, 256):
        a = time_covariance(n, .8, False)
        b = time_covariance(n, .8, True)
        c = time_covariance(n, 0., True)
        singular = np.linalg.svd(a - b, compute_uv=False)
        require(singular[1] < singular[0] * 1e-10, "删一模的秩")
        results.append((symmetric_divergence(a, b), symmetric_divergence(a, c)))
    require(max(x for row in results for x in row) < 30, "固定角的单带散度")
    print("时间模 0.8 对同扭角删模、对零扭角删模的双向散度")
    print("  " + "，".join(f"({x:.6f}, {y:.6f})" for x, y in results))


def angle_potential():
    # 取单色扭角 (π,0,0)。离散角差应趋于 2/π² 乘第一指标为奇数的倒四次和。
    vals = []
    for n in (8, 16, 32, 64):
        def omega_sum(phi):
            k = np.arange(n)
            d = 4 * np.sin(np.pi * k / n) ** 2
            d0 = 4 * np.sin((2 * np.pi * k + phi) / (2 * n)) ** 2
            lap = d0[:, None, None] + d[None, :, None] + d[None, None, :]
            return float(np.sum(2 * np.arcsinh(.5 * np.sqrt(lap))))
        vals.append(n * (omega_sum(np.pi) - omega_sum(0.)))
    m = 80
    l = np.arange(-m, m + 1)
    left = 2 / pi ** 2 * sum(
        float(np.sum(1.0 / (j * j + l[:, None] ** 2 + l[None, :] ** 2) ** 2))
        for j in l if j % 2)
    # 最大范数为 r 的整壳有 24r²+2 点。
    right = left + 2 / pi ** 2 * (24 / m + 2 / (3 * m ** 3))
    require(left < vals[-1] < right and max(abs(x - vals[-1]) for x in vals) < .1,
            "扭角 Fourier 格和")
    print("单色 π 角真空差 " + "，".join(f"{v:.7f}" for v in vals) +
          f"。倒四次和截断的浮点包围 [{left:.7f}, {right:.7f}]。")


def su2_loops():
    # 真实 SU(2) 场的一阶展开，以 exp(i x·σ) 为局部参数。
    rng = np.random.default_rng(10531)
    dims = (5, 4, 6, 7)
    i, t, t2 = 1, 1, 5
    x = rng.normal(size=(*dims, 4, 3))
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    phi = .83
    g = np.diag(np.exp([1j * phi, -1j * phi]))

    def field(h):
        xi = x[..., i, :] * h
        length = np.linalg.norm(xi, axis=-1)
        mat = 1j * np.einsum("...i,ijk->...jk", xi, pauli)
        u = (np.cos(length)[..., None, None] * np.eye(2)
             + np.sinc(length / np.pi)[..., None, None] * mat)
        u[:, -1, ...] = u[:, -1, ...] @ g
        return u

    def report(u, time):
        v = u[:, :, :, time]
        loop = np.eye(2)
        for j in range(dims[i]):
            loop = loop @ np.roll(v, -j, axis=i)
        return float(np.mean(2 - np.trace(loop, axis1=-2, axis2=-1).real))

    b = 2 * np.sin(phi) * dims[i] / np.prod(dims[:3])
    z = x[..., i, 2]
    linear = b * np.sum(z[..., t2] - z[..., t])
    electric = (np.roll(z, -1, axis=3) - z
                - np.roll(x[..., 3, 2], -1, axis=i) + x[..., 3, 2])
    require(near(linear, b * np.sum(electric[..., t:t2])), "时间望远镜与空间差分")
    err = []
    for h in (.001, .0005, .00025):
        u = field(h)
        err.append(abs(report(u, t2) - report(u, t) - linear * h))
        v = u.copy()
        v[:, -1, ...] *= -1
        require(near(report(v, t), 4 - report(u, t)), "中心乘法交换两份读数")
    require(all(3.8 < err[j] / err[j + 1] < 4.2 for j in (0, 1)), "一阶展开余量")
    print("SU(2) 真实绕圈余量减半比 " +
          "，".join(f"{err[j] / err[j + 1]:.5f}" for j in (0, 1)) + "。")


def free_variance():
    # 自由四维无扭转，删真零模，一种颜色。
    rows = []
    for n in (8, 16, 32, 64):
        lap = 4 * np.sin(np.pi * np.arange(n) / n) ** 2
        den = lap[:, None, None] + lap[None, :, None] + lap[None, None, :]
        den[0, 0, 0] = np.inf
        one_loop = float(np.sum(1 / den)) / n ** 2
        averaged = float(np.sum(1 / lap[1:])) / n ** 2
        require(near(averaged, (n * n - 1) / (12 * n * n)), "片平均导数方差")
        rows.append((one_loop, averaged))
    require(rows[-1][0] > 7 * rows[0][0] and rows[-1][1] < 1 / 12,
            "单根圈与平均量的不同增长")
    print("单根圈与所有起点平均的自由方差")
    print("  " + "，".join(f"({x:.5f}, {y:.5f})" for x, y in rows))


def segment_checks():
    # Q=A²。中心标签 y 的一步核是 A[:,y] A[y,:]。
    report = []
    for n in (12, 20, 28, 36, 44):
        j = np.arange(n)
        phi = 2 * np.pi * j / n
        obs = np.stack([np.cos(phi), np.sin(phi)], axis=1)
        epsilon = 2 * pi / n
        delta = np.max(np.abs(obs[:, None] - obs[None, :]), axis=2)
        d = np.exp(-.46 * np.sin(phi) ** 2)
        a = np.eye(n) * .60 + .20 * (np.roll(np.eye(n), 1, 0) + np.roll(np.eye(n), -1, 0))
        a *= np.outer(d, d)
        a /= np.linalg.eigvalsh(a)[-1]
        q = a @ a
        ev = np.linalg.eigvalsh(q)
        require(near(ev[-1], 1) and ev[0] > 0, "正谱与首值")
        labels = [delta[:, i] < .45 for i in (0, n // 2)]
        bad = ~(labels[0] | labels[1])
        r0, r1, r_bad = [a[:, m] @ a[m, :] for m in (*labels, bad)]
        s0, s1 = r0 + r_bad, r1 + r_bad
        require(near(s0, np.roll(s1, (n // 2, n // 2), (0, 1))), "中心半移等价")
        require(near(q, r0 + r1 + r_bad), "重构 Q")
        mgf = a @ (q * np.exp(delta / epsilon)) @ a
        require(op(mgf) <= exp(2) + 1e-10, "两段增量指数矩")
        p = ceil(1 / epsilon)
        up = np.linalg.matrix_power(s0, p)
        vp = np.linalg.matrix_power(s1, p)
        block = np.concatenate([up, vp], axis=1)
        gram = block.T @ block
        diag = np.block([[up @ up, np.zeros_like(q)], [np.zeros_like(q), vp @ vp]])
        e1 = op(block @ block.T - np.linalg.matrix_power(q, 2 * p))
        e2 = op(gram - diag)
        require(near(e2, op(up @ vp)), "交叉块")
        require(ev[-2] ** (2 * p) >= 1 - 2 * (e1 + e2) - 1e-12, "极小极大估计")
        u = np.roll(np.eye(n), n // 2, axis=0)
        z = np.zeros_like(u)
        action = np.block([[z, u], [u, z]])
        require(near(u @ block, block @ action), "带中心作用的块行交织")
        character_vals = []
        for sign in (-1, 1):
            data = np.vstack([np.eye(n // 2), sign * np.eye(n // 2)]) / sqrt(2)
            wk = np.linalg.eigvalsh(data.T @ q @ data) ** (2 * p)
            character_vals.append(wk)
        discrepancy = np.max(np.abs(character_vals[0] - character_vals[1]))
        require(discrepancy <= 2 * (e1 + e2) + 1e-11, "两电扇区逐根热权差")
        # 八段展开，矩阵形式核对两个伴随位置，另验有限 Cotlar 和界。
        if n == 12:
            pairs = [(j[:, None] == i) * (delta >= .5 * epsilon) * q for i in range(n)]
            ws = [a @ x @ a for x in pairs]
            row = np.zeros(n)
            for i, w in enumerate(ws):
                for k, v in enumerate(ws):
                    x, y = pairs[i], pairs[k]
                    c1 = np.trace(x @ q @ y.T @ q @ y @ q @ x.T @ q)
                    c2 = np.trace(x.T @ q @ y @ q @ y.T @ q @ x @ q)
                    require(near(c1, hs2(w @ v.T)) and near(c2, hs2(w.T @ v)), "八段记录")
                    row[i] += sqrt(max(op(w @ v.T), op(w.T @ v)))
            require(op(sum(ws)) <= max(row) + 1e-12, "有限交叉乘积求和")
        report.append((n, -log(ev[-2]), op(r_bad), op(mgf)))
    require(max(z[2] for z in report) < .96, "远角收缩")
    require(report[-1][1] < report[0][1] * 1e-3, "有限双阱劈裂")
    print("有限双阱的环长、次根能量、远区范数、增量矩范数")
    for n, e2, bad, w in report:
        print(f"  {n:2d}  {e2:.7e}  {bad:.7f}  {w:.7f}")


def character_caps():
    # 在循环群上用热行走检验相位截断和最短可见中心元。
    for order in range(2, 11):
        e = np.eye(order)
        k = .5 * e + .25 * (np.roll(e, 1, axis=1) + np.roll(e, -1, axis=1))
        d2 = [Fr(j * (order - j), order * order) for j in range(order)]
        for j in range(1, order):
            require(min(d2[i] for i in range(order) if i * j % order) == d2[1],
                    "SU(q) 中心生成元最短对数的平方")
            phase = 2 * pi * j * np.arange(order) / order
            w = np.exp(1j * phase)
            cap = np.maximum(np.cos(phase) - cos(2 * pi * min(j, order - j) / (3 * order)), 0)
            require(near(cap @ np.roll(cap, 1), 0) and np.linalg.norm(cap) > 0,
                    "非平凡电字符的相隔两帽")
            energy = np.real(w.conj() @ (e - k) @ w)
            require(cap @ (e - k) @ cap <= energy + 1e-10, "相位截断的能量损失")
    print("循环群 2 至 10 阶的字符截断及 SU(q) 对数长度通过。")


def cooling():
    # 正谱不等式 (65) 的有理数区间下端。不依赖格点近似或随机数。
    def poly(a):
        return a * a * (1 - a) ** 2

    require(Fr(3 * 25 + (64 - 4) * 12, 25 * 64) < Fr(1, 2),
            "中心至少四元的平均下端")
    require(Fr(3 * 25 + (27 - 4) * 12, 25 * 27) < Fr(2, 3),
            "中心三元的平均下端")
    require(poly(Fr(13, 10)) > Fr(29, 200), "大 b 的单项下端")
    require(Fr(51, 100) ** 2 >= Fr(26, 100), "倍时长区间覆盖")
    for lo, hi, span, target in ((26, 40, 645, 1480), (40, 51, 725, 1457)):
        left, right, far = Fr(lo, 100), Fr(hi, 100), Fr(span, 1000)
        require(right ** 12 <= far ** 25 and Fr(13, 10) * far < 1, "有理外包")
        candidates = []
        for i in range(300):
            b0 = 1 + Fr(i, 1000)
            b1 = b0 + Fr(1, 1000)
            z = poly(b0 * left)
            lower = poly(b0) + min(z, poly(b1 * right)) + 3 * min(z, poly(b1 * far))
            candidates.append(lower)
        lower = min(candidates)
        require(lower > Fr(target, 10000) > Fr(29, 200), "U 的严格有理下端")
        print(f"倍时长区间 [{left},{right}] 的最低证书 {lower}，i={candidates.index(lower)}。")

    # 有限阿贝尔群上的非负率给条件负定谱。保留一组方向不对称的例子。
    rng = np.random.default_rng(10563)
    for order in (2, 3, 4, 5):
        elements = np.array(list(product(range(order), repeat=3)))
        chars = np.exp((2j * pi / order) * (elements @ elements.T))
        for _ in range(12):
            rate = np.exp(5 * rng.normal(size=len(elements)))
            a = (1. - chars.real) @ rate
            a /= np.max(a)
            require(np.sum(a >= .48) >= 4, "四个电扇区首能同阶")
            vals = np.exp(-.3 * a)
            p = vals @ chars / len(elements)
            require(np.min(p.real) >= -1e-12 and np.max(np.abs(p.imag)) < 1e-12,
                    "有限扭曲迹的正性")
            require(near((1 - chars.real) @ p.real, 1 - vals), "有限群 Fourier 反演")
            r = 2 * log(100 / 51) * rng.uniform(1, 2)
            y = np.exp(-r * a / 2)
            aa, bb, cc = np.sum(y ** 2), np.sum(y ** 4), np.sum(y ** 3)
            u = aa * aa / bb * (1 - cc * cc / (aa * bb))
            require(near(u, aa / bb * np.sum(y ** 2 * (1 - cc / bb * y) ** 2))
                    and u > .145, "电扇区的倍时长样例")
    print("四组有限中心、方向不对称的非负跳率样例通过。")


def additive_counterexample():
    # A=[[1-p,p],[p,1-p]]，Q=A²。精确退出概率 p=e^{-ℓ²}。
    # 有限 H 幂长记录可与两个孤立类极接近，却有巨大指数矩。
    ell = 24
    log_p = -ell ** 2
    log_record_error = 2 * log(2) + 6 * ell + log_p
    log_jump = exp(ell / 2) + log_p
    require(log_record_error < -400 and log_jump > 1e5, "加性尾反例")
    print(f"反例的长记录误差对数上端 {log_record_error:.2f}，"
          f"加权跳变对数下端 {log_jump:.1f}。")


def main():
    count_q8()
    outer_action()
    common_seams()
    affinity_pushforward()
    transfer_ring()
    lie_distance()
    compare_covariances()
    angle_potential()
    su2_loops()
    free_variance()
    segment_checks()
    character_caps()
    cooling()
    additive_counterexample()
    print("全部有限回归通过。未作物理极限数值证明。")


if __name__ == "__main__":
    main()
