#!/usr/bin/env python3
"""第 105 轮独立离线复算。只用标准库与 NumPy，不读原稿脚本，不写文件。"""
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
import numpy as np


def close(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def positive_logdet(a):
    sign, d = np.linalg.slogdet(a)
    close(sign, 1.)
    return d


def rot(v):
    """Ad(exp(v))，单位四元数模型中的三维旋转。"""
    x, y, z = v
    a = 2 * np.array([[0., -z, y], [z, 0., -x], [-y, x, 0.]])
    t = 2 * np.linalg.norm(v)
    return np.eye(3) + np.sinc(t/np.pi)*a + 0.5*np.sinc(t/(2*np.pi))**2 * (a @ a)


def connected_components():
    # G=SU(2) × S3. F=C2 × S3, G/G0=S3.
    s3 = list(permutations(range(3)))
    m = [[s3.index(tuple(p[q[k]] for k in range(3))) for q in s3] for p in s3]
    h = range(6)
    inv = [next(a for a in h if m[i][a] == 0) for i in h]
    def act(a, f):
        return tuple(m[m[a][i]][inv[a]] for i in f)
    triples = [f for f in product(h, repeat=3)
               if all(m[i][j] == m[j][i] for i, j in combinations(f, 2))]
    reps = {min(act(a, f) for a in h) for f in triples}
    orbit_sizes = Counter()
    for f in reps:
        orbit = sorted({act(a, f) for a in h})
        # 允许相邻片标记不同，由时间边的真实分支把后片标号带回前片。
        z = np.array([[sum(act(a, y) == x for a in h) for y in orbit]
                      for x in orbit], dtype=object)
        orbit_sizes[len(orbit)] += 1
        assert int(z[0, 0]) * len(orbit) == 6
        for t in (2, 3, 6, 13):
            assert np.trace(np.linalg.matrix_power(z, t)) == 6**t
            # 时间和空间自由边的原 Haar 均是完整群的概率 Haar。
            for ns in (2, 5):
                weight = F(6**t, 6**(t*(3*ns+1)))
                assert weight == F(1, 6**(3*ns*t))
    assert len(reps)*8 == 168
    assert sorted(orbit_sizes) == [1, 2, 3]
    # 缝上有非中心的有限元，用 h_b 补偿。三者必须彼此交换。
    lengths = (2, 3, 4)
    b = (1, 1, 3)
    mismatches = 0
    for f in reps:
        def h_b(y):
            v = 0
            for i in range(3):
                if y[i]+b[i] >= lengths[i]:
                    v = m[v][f[i]]
            return v
        for y in product(*(range(q) for q in lengths)):
            for i in range(3):
                yp = tuple((y[j]+(i == j)) % lengths[j] for j in range(3))
                raw = f[i] if (y[i]+b[i]) % lengths[i] == lengths[i]-1 else 0
                expected = f[i] if y[i] == lengths[i]-1 else 0
                mismatches += raw != expected
                assert m[m[h_b(y)][raw]][inv[h_b(yp)]] == expected
    assert mismatches > 0
    # SU(3) ⋊ C2，非恒等分支按复共轭作用。F=C3，轨道 f↔-f。
    classes = {min(f, tuple((-a) % 3 for a in f)) for f in product(range(3), repeat=3)}
    assert len(classes) == 14
    assert sum(F(3, 2 if f == (0, 0, 0) else 1) for f in classes) == F(3**4, 2)
    X = np.diag([1j, 1j, -2j])
    invariant = lambda Y: 1j*np.trace(Y @ Y @ Y)
    assert invariant(X) == -invariant(X.conj()) != 0
    print(f"有限分支    S3 三元组轨道按大小计数 {dict(sorted(orbit_sizes.items()))}，"
          f"去掉 h_b 会错 {mismatches} 处，外自同构例的投影有别")


def gauge_jacobian():
    # 小空间图 S=4。以点规变零均值水平坐标、x、z、A、k 为原变量。
    lengths = (2, 2, 1)
    sites = list(product(*(range(a) for a in lengths)))
    s = len(sites)
    d = 3
    n = s*d
    dirs = []
    for i in range(3):
        index = [sites.index(tuple((x[j]+(i == j)) % lengths[j] for j in range(3)))
                 for x in sites]
        dirs.append(np.eye(s)[index])
    scalar_grad = np.vstack([r-np.eye(s) for r in dirs])
    lam = np.linalg.eigvalsh(scalar_grad.T @ scalar_grad)
    assert lam[0] < 1e-12 < lam[1]
    scalar_grad = np.kron(scalar_grad, np.eye(d))
    mean = np.kron(np.ones((s, 1)), np.eye(d))
    horiz = np.linalg.qr(mean, mode="complete")[0][:, d:]
    harmonic = np.kron(np.eye(3), mean)
    blocked = np.column_stack((scalar_grad @ horiz, harmonic))
    transverse = np.linalg.qr(blocked, mode="complete")[0][:, blocked.shape[1]:]
    assert transverse.shape == (3*n, 2*(s-1)*d)
    xp = np.sin(np.arange(9)+.13)
    zp = np.cos(np.arange(transverse.shape[1])*1.3+.62)
    ap = np.sin(np.arange(horiz.shape[1])*2.5+.39)
    # 在 exp(Y) 处使用左平凡化 dexp=∫_0^1 Ad(exp(tY)) dt。
    # 右乘任意中心元的微分完全相同。用求积计算而不代入行列式公式。
    points, weights = np.polynomial.legendre.leggauss(12)
    def dexp(y):
        return sum(w*rot((p+1)*.5*y) for p, w in zip(points, weights))*.5
    def jac(t, k):
        mat = np.zeros((4*n, 4*n))
        yy = t*(harmonic @ xp + transverse @ zp).reshape(-1, d)
        aa = t*(horiz @ ap).reshape(-1, d)
        horizontal_end = n-d
        xz_end = 3*n
        a_end = 4*n-d
        xz = np.column_stack((harmonic, transverse))
        for i, p in enumerate(dirs):
            for v in range(s):
                u = np.argmax(p[v])
                row = slice((i*s+v)*d, (i*s+v+1)*d)
                y = yy[i*s+v]
                mat[row, :horizontal_end] = (horiz[d*v:d*v+d] -
                                             rot(y) @ horiz[d*u:d*u+d])
                mat[row, horizontal_end:xz_end] = dexp(y) @ xz[row]
        for v, a in enumerate(aa):
            row = slice(3*n+v*d, 3*n+v*d+d)
            vv = slice(v*d, v*d+d)
            # 仅此块依赖 k 及下一片规变。保留它以检查三角分解。
            u = (v+1) % s
            mat[row, :horizontal_end] = horiz[vv] - rot(a) @ k @ horiz[u*d:u*d+d]
            mat[row, xz_end:a_end] = dexp(a) @ horiz[vv]
            mat[row, a_end:] = rot(a)
        sign, logvol = np.linalg.slogdet(mat)
        assert abs(sign) == 1
        return logvol
    k = rot([.11, .36, -.74])
    ref = jac(0., k)
    # 尚未除去 K_f 纤维 S^(D/2) vol(K_f)，亦未乘回 dk 的 vol(K_f)。
    expected = 2*d*np.log(s) + .5*d*np.log(lam[1:]).sum()
    close(ref, expected)
    errors = []
    for t in (0.01, 0.005, 0.0025):
        close(jac(t, k), jac(t, np.eye(3)))
        errors.append(abs(jac(t, k)-ref))
    assert abs(errors[1]/errors[2]-4.) < .05
    print("切片体积    log J(0) 误差 %.2g，非零背景余项减半比 %.6f" %
          (abs(ref-expected), errors[1]/errors[2]))


def far_complex():
    # 由不对易实 O 换至可对易但非实的 U，使用高频实空间的复化。
    lengths, t, d = (2, 1, 1), 12, 3
    s = prod(lengths)
    alpha = np.array([.33, -.25, .8])
    eps = .004
    real = [rot([eps*(i+1), -eps*(i == 0), phi/2]) for i, phi in enumerate(alpha)]
    energy = max(np.linalg.norm(a @ b - b @ a) for a in real for b in real)
    assert energy > 1e-4
    phases = np.array([.002, -.005, .001])
    unitary = [np.exp(1j*q)*rot([0., 0., phi/2]) for q, phi in zip(phases, alpha)]
    assert np.max(abs(unitary[0].imag)) > 1e-4
    st = np.roll(np.eye(t), -1, axis=0)
    time = st - np.eye(t)
    vals, modes = np.linalg.eigh(time.T @ time)
    cutoff = .7
    hi = modes[:, vals >= cutoff**2]
    # 输入按方向、时间、位置、颜色排。输出按 6 个面方向依次排。
    def curl(o):
        shifts = [np.block([[np.zeros((d,d)), np.eye(d)], [o[0], np.zeros((d,d))]]),
                  np.kron(np.eye(s), o[1]), np.kron(np.eye(s), o[2])]
        op = [np.kron(np.eye(t), a-np.eye(d*s)) for a in shifts]
        op.append(np.kron(time, np.eye(d*s)))
        return np.block([[op[i]*(j == k) - op[j]*(i == k) for k in range(3)]
                         for i, j in combinations(range(4), 2)])
    basis = np.kron(np.eye(3), np.kron(hi, np.eye(d*s)))
    a = curl(real) @ basis
    b = curl(unitary) @ basis
    mask = np.tile(np.repeat(np.isin(np.arange(t), [0, t-1]), d*s), 6)
    zero_indices = np.tile(np.repeat(np.arange(t) == 0, d*s), 3)
    con = np.vstack((basis[zero_indices], a[mask]))
    _, singular, vh = np.linalg.svd(con, full_matrices=True)
    z = vh[(singular > 1e-9).sum():].T
    assert z.shape[1] > 0
    close(a[mask] @ z, 0.)
    close((a[~mask] @ z).T @ (a[~mask] @ z), z.T @ a.T @ a @ z)
    assert np.linalg.svd(b, compute_uv=False).min() >= cutoff
    rel = np.linalg.norm(a-b, ord=2)/cutoff
    assert rel < .2
    def log_j(c):
        return .5*positive_logdet(c.conj().T @ c)
    assert abs(log_j(a @ z)-log_j(b @ z)) <= -z.shape[1]*np.log1p(-rel)
    # Wilson 的复颜色所有联合角都保留，绝不把共轭频率再次对半。
    expected = 0.
    for color, l, j in product((-1, 0, 1), range(s), range(t)):
        v = 2*np.pi*j/t
        q = abs(np.expm1(1j*v))
        if q < cutoff:
            continue
        spatial = (phases + color*alpha + np.array([2*np.pi*l, 0., 0.]))/lengths
        delta = q*q + np.linalg.norm(np.expm1(1j*spatial))**2
        expected += np.log(q) + np.log(delta)
    close(log_j(b), expected)
    print("远区压缩    实高频维数 %d，删缝后 %d，复酉全色 log J 残差 %.2g" %
          (basis.shape[1], z.shape[1], abs(log_j(b)-expected)))


# 非平凡的一行，整数系数均除以 12。其余五行是本方向的 1/2。
# 路径用 ±1,…,±4，面方向用 0,…,3；水平上限和形状只在有限恒等式中使用。
PAIRS = list(combinations(range(4), 2))
SIGNED = list(product(permutations(range(4)), product((-1, 1), repeat=4)))
SLOTS = [(3, (), (0, 1)), (3, (1, -2, -3, 4), (0, 1)),
         (4, (-3, 2, -2, 1), (0, 2)), (-4, (), (0, 2))]


def face_matrix(p):
    """仅此函数使用 H2 的频率公式，实空间算子另用逐步路径组成。"""
    m = np.eye(6, dtype=complex)
    for perm, sign in SIGNED:
        row = np.zeros(6, dtype=complex)
        for c, word, (i,j) in SLOTS:
            a, b = perm[i], perm[j]
            mu = PAIRS.index(tuple(sorted((a, b))))
            angle = sum((1 if step > 0 else -1)*sign[abs(step)-1]*p[perm[abs(step)-1]]
                        for step in word)
            if sign[i] < 0:
                angle -= p[a]
            if sign[j] < 0:
                angle -= p[b]
            row[mu] += c*sign[i]*sign[j]*(1 if a < b else -1)*np.exp(1j*angle)
        old = PAIRS.index(tuple(sorted((perm[0], perm[1]))))
        term = np.outer(row.conj(), row)
        term[old, old] -= 36
        m += term/(144*384)
    return m


def edge_correlations():
    """沿负向步先移基点再取负。在线性边上积累平方，过程中不调用面符号。"""
    gram = Counter()
    for perm, sign in SIGNED:
        row = Counter()
        old = Counter()
        for index, (c, word, (i,j)) in enumerate(SLOTS):
            pos = [0]*4
            square = (i+1, j+1, -i-1, -j-1)
            for k, step in enumerate(word+square):
                inp = abs(step)-1
                a = perm[inp]
                v = (1 if step > 0 else -1)*sign[inp]
                if v == -1:
                    pos[a] -= 1
                if k >= len(word):
                    row[(a, tuple(pos))] += c*v
                    if not index:
                        old[(a, tuple(pos))] += 6*v
                if v == 1:
                    pos[a] += 1
        for coeff, terms in [(1, row), (-1, old)]:
            for (i, a), value in terms.items():
                for (j, b), weight in terms.items():
                    diff = tuple(y-x for x, y in zip(a, b))
                    gram[i, j, diff] += coeff*value*weight
    return {a: c for a, c in gram.items() if c}


def mixed_grid():
    # 三维空间的一条非平凡周期，另两条取 1，检验卷绕字及负向步。
    # 这些长度只检验有限代数，绝不据此推出原盒的渐近式。
    assert len(SIGNED) == 384
    t, s, d = 4, 3, 3
    n = t*s*d
    theta = .78
    O = rot([0., 0., theta/2])
    H = np.roll(np.eye(s), -1, axis=0)
    U = [np.kron(np.eye(t), np.kron(H, np.eye(d))), np.eye(n), np.eye(n)]
    shift = np.roll(np.eye(n), -s*d, axis=0)
    shift[-s*d:, :s*d] = np.kron(H, O)
    U.append(shift)
    grad = [m-np.eye(n) for m in U]
    curl = np.block([[grad[i]*(j == a)-grad[j]*(i == a) for a in range(4)]
                     for i, j in PAIRS])
    gram = curl.T @ curl
    powers = {i: np.linalg.matrix_power(U[0], i) for i in range(-5, 6)}
    times = {i: np.linalg.matrix_power(U[3], i) for i in range(-5, 6)}
    moments = edge_correlations()
    ops = {}
    for (i, j, diff), val in moments.items():
        key = diff[0], diff[3]
        if key not in ops:
            ops[key] = powers[key[0]] @ times[key[1]]
        gram[i*n:i*n+n, j*n:j*n+n] += val/(144*384)*ops[key]
    close(gram, gram.T)
    close(gram @ np.vstack(grad), 0.)
    # 每时、每色，零均值标量和空间横向。这里空间方向 0 以外的梯度为零。
    mean = np.kron(np.eye(t), np.kron(np.ones((s, 1))/np.sqrt(s), np.eye(d)))
    nonzero = np.linalg.qr(mean, mode="complete")[0][:, t*d:]
    fast = np.kron(np.eye(4)[:, 1:], nonzero)
    slow = np.kron(np.eye(4)[:, :3], mean)
    assert fast.shape[1] == 3*(s-1)*t*d
    mix = np.linalg.norm(fast.T @ gram @ slow, ord=2)
    close(mix, 0.)
    jac = positive_logdet(nonzero.T @ grad[0].T @ grad[0] @ nonzero)
    numerical = .5*(jac-positive_logdet(fast.T @ gram @ fast))
    eig = np.linalg.eigvalsh(slow.T @ gram @ slow)
    max_mix = 0.
    predicted = [0., 0.]
    slow_expected = []
    close(face_matrix(np.zeros(4)), np.eye(6))
    for l, color, j in product(range(s), (-theta, 0., theta), range(t)):
        k = 2*np.pi*l/s
        for b in (1, 0):
            v = (2*np.pi*j + color + b*k)/t
            p = np.array([k, 0., 0., v])
            M = face_matrix(p)
            assert np.linalg.eigvalsh(M).min() >= .75-1e-12
            P = np.expm1(1j*p)
            q4 = abs(P[3])**2
            if l == 0:
                e3, b3 = M[2, 2].real, M[0, 0].real
                close(M, np.diag([e3 if j == 3 else b3 for i, j in PAIRS]))
                if b == 1:
                    slow_expected.extend([q4*e3]*3)
                continue
            max_mix = max(max_mix, np.max(abs(M-np.diag(M.diagonal()))))
            wedge = np.array([[P[i]*(a == j)-P[j]*(a == i) for a in range(4)]
                              for i, j in PAIRS])
            aug = wedge.conj().T @ M @ wedge + np.outer(P, P.conj())
            predicted[b] += np.log(np.vdot(P, P).real) - .5*positive_logdet(aug)
    close(numerical, predicted[1])
    close(eig, sorted(slow_expected))
    assert (eig < 1e-12).sum() == 3
    assert max_mix > 1e-5
    assert abs(predicted[0]-predicted[1]) > 1e-6
    print("实格行平方  快慢交叉范数 %.2g，非零空间模 log det 残差 %.2g，"
          "漏平移误差 %.4g，最大跨面项 %.4g" %
          (mix, abs(numerical-predicted[1]), abs(predicted[0]-predicted[1]), max_mix))


def qmul(a, b):
    u, v = a[..., 1:], b[..., 1:]
    return np.concatenate((a[..., :1]*b[..., :1]-np.sum(u*v, axis=-1, keepdims=True),
                           a[..., :1]*v+b[..., :1]*u+np.cross(u, v)), axis=-1)


def nonlinear():
    # 扭转覆盖线上逐个读有向步。第 3 个时间轴频率之外也保留 k 的角。
    T = 5
    angle = .69
    O = rot([0., 0., angle/2])
    N = T*3
    shift = np.roll(np.eye(N), -3, axis=0)
    shift[-3:, :3] = O
    vals, vecs = np.linalg.eig(shift)
    # SO(3) 此旋转的三角互异。构造 m(U)，含真正的时间零模。
    close(vecs.conj().T @ vecs, np.eye(N), 2e-8)
    mm = np.array([face_matrix(np.array([0., 0., 0., np.angle(q)]))[2, 2].real
                   for q in vals])
    m = ((vecs*mm) @ vecs.conj().T).real
    close(m @ shift, shift @ m)
    assert abs(mm[abs(vals-1.) < 1e-10][0]-1.) < 1e-12
    perm = np.array([p for p, _ in SIGNED])
    sign = np.array([v for _, v in SIGNED])
    channels = len(perm)
    identity = np.array([1., 0., 0., 0.])
    inverse = np.array([1., -1., -1., -1.])
    def action(x):
        rows = []
        for q in (-2, -1, 0, 1, 2):
            X = x @ np.linalg.matrix_power(O, q).T
            r = np.linalg.norm(X, axis=-1, keepdims=True)
            lifted = np.concatenate((np.cos(r), np.sinc(r/np.pi)*X), axis=2)
            rows.append(np.concatenate((lifted, np.tile(identity, (T, 1, 1))), axis=1))
        extended = np.concatenate(rows, axis=0)
        def walk(start, word):
            pos = start.copy()
            v = np.broadcast_to(identity, (channels, T, 4))
            for step in word:
                a = abs(step)-1
                axis = perm[:, a]
                orient = sign[:, a]*(1 if step > 0 else -1)
                change = (axis == 3)*orient
                pos += np.minimum(change, 0)
                edge = extended[pos[:, None] + np.arange(T), axis[:, None]]
                v = qmul(v, np.where(orient[:, None, None] > 0, edge, edge*inverse))
                pos += np.maximum(change, 0)
            return v, pos
        starts = np.full(channels, 2*T, dtype=int)
        direct = np.zeros(channels)
        for k, (i, j) in enumerate(PAIRS):
            plaq, _ = walk(starts, (i+1,j+1,-i-1,-j-1))
            direct += .75*np.sum((plaq-identity)**2, axis=(1,2))
            if k:
                direct += .25*np.sum(plaq[..., 1:]**2, axis=(1,2))
        row = np.zeros((channels, T, 3))
        for c, word, (i, j) in SLOTS:
            first, end = walk(starts, word)
            square, _ = walk(end, (i+1,j+1,-i-1,-j-1))
            row += (c/12)*qmul(qmul(first, square), first*inverse)[..., 1:]
        return direct + np.sum(row**2, axis=(1,2))
    pattern = .5*np.sin(np.arange(9*T)*1.212+.3).reshape(T, 3, 3)
    def bound(x):
        dx = np.diff(np.concatenate([x, x[:1] @ O.T]), axis=0)
        c = 2*np.array([np.cross(x[:, i], x[:, j]) for i,j in combinations(range(3),2)])
        e = dx.transpose(1,0,2).reshape(3,-1)
        kinetic = np.sum((e @ m)*e)
        r = max(np.linalg.norm(y) for y in x)
        den = (r*r*np.sum(dx**2)+r*np.linalg.norm(c)*np.linalg.norm(dx)+r*np.sum(c**2))
        return kinetic + np.sum(c**2), den
    ratios, single = [], []
    for a in (.04, .02, .01):
        x = a*pattern
        real_pos, real_neg = action(x), action(-x)
        close(real_pos.mean(), real_neg.mean(), 2e-12)
        predicted, den = bound(x)
        ratios.append(abs(real_pos.mean()-predicted))
        single.append(np.max(abs(real_pos-real_neg)))
        # 向完全交换的常三元组靠近。此时不能用总范数四次方代替 c^2。
        y = a*a*pattern
        y[..., 2] += a*np.array([.7, 1.1, -.4])
        predicted, den = bound(y)
        assert abs(action(y).mean()-predicted) < 5*den
    assert abs(ratios[-2]/ratios[-1]-16) < .08
    assert abs(single[-2]/single[-1]-8) < .08
    print("扭转常模    384 通道的非线性余项减半比 %.6f，单通道奇部 %.6f" %
          (ratios[-2]/ratios[-1], single[-2]/single[-1]))


def bridge_and_exponents():
    # 变化的瞬时零方向；每步均有非平凡核，块协方差与二次型无需交换。
    ratios = []
    for N in (2, 5, 11, 21):
        L, vol = 9., 1024.
        dt = 1/(N*L)
        q = np.arange(1, N+1)
        c = np.kron(np.minimum.outer(q, q)*dt/vol, np.eye(3))
        b = np.zeros_like(c)
        for k in range(N):
            y = L*rot([.23*k, .11, -.47*k])[:, 0]
            sl = slice(3*k, 3*k+3)
            b[sl, sl] = 2*vol*dt*(L*L*np.eye(3)-np.outer(y,y))
        sq = np.linalg.cholesky(c)
        eig = np.linalg.eigvalsh(sq.T @ b @ sq)
        assert eig.min() > -1e-12
        close(eig.sum(), 2*(1+1/N))
        charge = np.exp(-.5*np.log1p(eig).sum())
        assert charge < 1/np.sqrt(3)
        ratios.append(charge)
        # 非中心高斯配方，非零均值只能进一步减小积分。
        m = np.tile(np.array([.21, -.17, .31]), N)
        h = np.linalg.inv(c)
        residual = h - h @ np.linalg.solve(h+b, h)
        assert m @ residual @ m > 0
        assert not np.allclose(c @ b, b @ c)
    # 固定 T、δ 的远壳下端 L^(-dT) 最终超过任意固定指数上界。
    assert 9*5*np.log(10**7) < 10**7/1000
    gamma, a, s = F(1, 400), F(1, 1000), F(1, 80)
    assert min(s, F(1,24)-s, F(13,384)-s) > gamma
    assert gamma/2-a == F(1, 4000)
    assert F(1, 6)-2*a == F(247, 1500)
    assert F(1, 3)-a-gamma > 0
    assert F(1, 3)-gamma + gamma/4 < F(1, 3)-gamma/2
    # τ 上端 β^(1/8) 时，快模三次、慢模混合和 Hessian 项。
    assert F(1, 3)+F(1, 8)-F(1, 2) == F(-1, 24)
    assert F(1, 8)-F(1, 6) == F(-1, 24)
    # 加强 (D) 的幂次，以 Γ 记。
    assert 5-8 < 0 and F(4+8)+F(5, 2)-24 < 0
    print("桥与时窗    变零方向的单块上端最大 %.6f，H6 最窄吸收余量 1/4000" % max(ratios))


def bands():
    # 三个观测带、非交换 S3，状态由一个颜色和一个径向标号组成。
    s3 = list(permutations(range(3)))
    def act(v, z):
        return 3*(z//3)+v[z % 3]
    Q = np.array([[2 + (i//3 == j//3) + (3 + (i//3 == j//3))*(i%3 == j%3)
                   for i in range(6)] for j in range(6)], dtype=object)
    G = [np.linalg.matrix_power(Q, i) for i in (1, 2, 3)]
    x, y = (0,3,0), (0,3,0)
    def total(v, k):
        return (G[0][act(v[0], y[0]), act(v[1], x[1])]*
                G[1][act(v[1], y[1]), act(v[2], x[2])]*
                G[2][act(v[2], y[2]), act(k, act(v[0], x[0]))])
    left = F(sum(total(v,k) for v in product(s3, repeat=3) for k in s3), 6**4)
    wrong = F(sum(total(v,s3[0]) for v in product(s3, repeat=3)), 6**3)
    right = prod(F(sum(G[i][y[i], act(k, x[(i+1)%3])] for k in s3), 6)
                 for i in range(3))
    assert left == right and wrong != right
    print(f"带间平均    独立空隙与原缝的有理值 {left}，把原缝钉住则为 {wrong}")


def local_counterexamples():
    # C5 若只要求积分 Q 逐核非负，Y 之外允许负核。
    # β=N², ε=2^(-N)，j=β。以一维算子作直接有理数反例。
    N = 24
    beta = N*N
    j = beta
    c1, c2 = F(2), F(-1)
    assert c1+c2 == 1
    eps = F(1, 2**N)
    discrepancy = (c1+eps)**j-c1**j
    assert discrepancy >= j*2**(j-1)*eps > 2**500
    # 局部项只有逐场绝对收敛：f_n=n 1_{0<x<1/n}。
    # f_1+Σ_{n≥1}(f_{n+1}−f_n) 逐点为零，逐项积分之和为一。
    def f(n, x):
        return n*(0 < x < F(1,n))
    def average(n):
        return n*F(1,n)
    for x in (F(0), F(1,2), F(1,17), F(2,19), F(1)):
        assert f(1,x)+sum(f(i+1,x)-f(i,x) for i in range(1,40)) == 0
    assert average(1)+sum(average(i+1)-average(i) for i in range(1,40)) == 1
    print("条件反例    仅总核非负的 C5 偏差 > 2^500，逐点绝对收敛例的两种平均分别为 0、1")



def short_time_window():
    # 有限桥样本。沿同一交换轴的主分量可达 τ^(-1)，实际括号只需 τ^(-1/2)。
    random = np.random.default_rng(20261214)
    O = rot([0., 0., .51])
    def c(x):
        return 2*np.stack([np.cross(x[:, i], x[:, j]) for i,j in combinations(range(3), 2)],
                          axis=1)
    max_cost, max_width = 0., 0.
    crude = 0.
    for h, T in product((0, 2, 5, 8), (16, 64, 256)):
        n = 2
        tau = F(1, 2**(2*h))
        delta = tau/T
        beta = (n*delta)**(-3)
        assert beta*delta**4/tau == F(1, n**3*T)
        assert beta*delta**3 == F(1, n**3)
        tau = float(tau)
        length = 4*T
        a = np.sqrt(tau)*random.normal(size=(3,3))*.12
        a[:, 2] += np.array([.52, -.31, .13])/tau
        walk = np.vstack([np.zeros((1,9)), np.cumsum(random.normal(size=(length,9)), axis=0)])
        time = np.arange(length+1)/length
        bridge = (walk-time[:,None]*walk[-1]).reshape(-1,3,3)*np.sqrt(tau/length)
        path = a + time[:,None,None]*(a @ O.T-a)+bridge
        close(path[-1], a @ O.T)
        grid = path[:-1:4]
        plus = np.concatenate((grid[1:], grid[:1] @ O.T))
        minus = np.concatenate((grid[-1:] @ O, grid[:-1]))
        q = .8*grid+.1*(plus+minus)
        close(np.linalg.norm(minus-grid), np.linalg.norm(plus-grid))
        assert np.linalg.norm(q-grid) <= .2*np.linalg.norm(plus-grid)+1e-10
        def root_potential(y):
            return np.sqrt(tau/len(y))*np.linalg.norm(c(y))
        fine = root_potential(path[:-1])
        disc, filtered = root_potential(grid), root_potential(q)
        width = np.sqrt(tau)*np.linalg.norm(c(q).reshape(T, -1), axis=1).max()
        max_width = max(max_width, width)
        max_cost = max(max_cost, np.sqrt(T)*max(abs(fine-disc), abs(disc-filtered)))
        crude = max(crude, np.sqrt(tau)*np.linalg.norm(q.reshape(T,-1), axis=1).max()**2)
    assert max_width < 100 and max_cost < 50 and crude > 10**6
    # r=H^(1/6)，β/(c_G H)=1+1/log H 的反向对照。
    assert F(3, 2)*(F(1,4)-F(3,4)*F(1,6)) == F(3,16)
    print("短时桥段    √τ 乘最大括号 %.5g，粗界 %.4g，√T 乘势能平方根差 %.5g" %
          (max_width, crude, max_cost))


def long_time_segments():
    # 增长时间下的各项幂。m_* 只按固定 a 选，不将 τ 放入多项式。
    for a in (F(1,100), F(1,8), F(1,6)-F(1,1000)):
        h = min(F(1,6)-a, (F(1,3)-a/2)/8)
        gamma, sigma = h/4, h/2
        assert min(sigma, F(1,6)-a-sigma, (F(1,3)-a/2)/8-sigma) > gamma
        assert a-F(1,6) < 0
    # 显式常数检查 (G3) 到 (G6) 的坏邻域吸收。只检验有限代数。
    J, K, star, delta = 27, 7., 2.**18, 2.**-40
    eta = 1/32
    p = 1+1/(4*eta)
    u = 7*delta + 49*delta*star + 343*p*delta*star*K
    v = 343*p*delta**2*star**2
    assert u < .01 and v < 1e-8
    for bad in ((0,), (3,17), (0,1,26), tuple(range(27))):
        L = 1.+np.arange(J)%5
        D = .5+np.arange(J)%4
        A = 2.+np.arange(J)%4
        for j in bad:
            L[j], D[j], A[j] = star/(j+1), 7+11*j, 3**(j%12)
        near = {(j+r)%J for j in bad for r in range(-6,7)}
        assert len(near) <= 13*len(bad)
        spent = 0.
        for j in range(J):
            hood = [(j+r)%J for r in range(-3,4)]
            if not set(hood).intersection(bad):
                continue
            l, dd, aa = L[hood].sum(), D[hood].sum(), A[hood].sum()
            spent += delta*(l+l*l+l*l*dd+l*aa)+np.sqrt(delta)*l*np.sqrt(dd*aa)
        allowed = sum(.5*A[j]+u*L[j]+(v/delta*D[j] if D[j] > K else 0.) for j in near)
        assert spent <= allowed
    # 非对称半段核。精确保留指数衰减，再比较累计相对误差。
    H = np.array([[F(3,8), F(1,8)], [F(1,8), F(3,8)]], dtype=object)
    P = np.array([[0, 1], [1, 0]], dtype=object)
    z, bad = F(1, 10**5), F(1, 10**13)
    G = np.diag(np.array([1, 1+z], dtype=object)) @ H
    for j in (2, 9, 21, 57):
        trace = lambda h: np.trace(np.linalg.matrix_power(h,j) @ P)
        y = trace(H)
        assert y == F(1,2)**j-F(1,4)**j
        assert 1 <= trace(G)/y <= (1+z)**j
        relative_bad = (trace(G+bad*H)-trace(G))/y
        assert 0 <= relative_bad <= (1+z+bad)**j-(1+z)**j
    print("长时桥段    坏段的六邻域吸收通过，非对称有理核拼接至 57 段")


def seam_locality():
    # 三站点、两颜色，各时刻保留零均值。颜色矩阵随时间变化且不与 O 对易。
    T, M = 27, 3
    a = .53
    O = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    basis = np.linalg.qr(np.ones((3,1)), mode="complete")[0][:,1:]
    P = basis.T @ np.roll(np.eye(3), -1, axis=0) @ basis
    D = 4
    size = D*T
    def setup(shift, color):
        A = np.zeros((size, size))
        for j in range(T):
            c = np.array([[1.1+.2*np.sin(j), .17*np.cos(j)], [.17*np.cos(j), 2+.1*np.cos(j)]])
            q = slice(j*D, (j+1)*D)
            A[q, q] = np.kron(np.eye(2), c)
        U = np.roll(np.eye(size), -D, axis=0)
        U[-D:, :D] = np.kron(shift, color)
        B = U-np.eye(size)
        A += .41*B.T @ B
        p = np.eye(size) - A/4.5
        sigma = sum(np.linalg.matrix_power(p, j) for j in range(M+1))/4.5
        return p, sigma, B
    p0, s0, b0 = setup(np.eye(2), O)
    pb, sb, bb = setup(P, O)
    pn, sn, bn = setup(P, np.eye(2))
    for l in range(M+1):
        close(np.trace(np.linalg.matrix_power(p0, l)), np.trace(np.linalg.matrix_power(pb, l)))
    cut = 12
    gauge = np.kron(np.eye(T), np.eye(D))
    gauge[cut*D:, cut*D:] = np.kron(np.eye(T-cut), np.kron(P.T, np.eye(2)))
    supp = [0,1,2,3,4,20,21,T-1]
    ids = np.concatenate([np.arange(j*D,(j+1)*D) for j in supp])
    compressed = np.ix_(ids,ids)
    close((gauge @ sb @ gauge.T)[compressed], s0[compressed])
    assert np.max(abs((sb-s0)[compressed])) > .01
    # 固定两个局部二次型的 Wick 乘积。第一个跨原缝，第二个在下一段。
    def wick(s, b):
        x, y = b[-D:], b[D:2*D]
        return (np.trace(x @ s @ x.T)*np.trace(y @ s @ y.T) +
                2*np.linalg.norm(x @ s @ y.T)**2)
    val = wick(sb,bb)
    close(val, wick(s0,b0))
    wrong_seam = abs(wick(sb,b0)-val)
    wrong_color = abs(wick(sn,bn)-val)
    assert wrong_seam > 1e-4 and wrong_color > 1e-6
    # 严格整数反例：达到整圆步数后，恰有正向、反向两种整圈路径区分两缝。
    def nearest(shift):
        u = np.roll(np.eye(T*3, dtype=np.int64), -3, axis=0)
        u[-3:,:3] = np.roll(np.eye(3,dtype=np.int64), -shift, axis=0)
        return u + u.T
    first, second = nearest(0), nearest(1)
    f = g = np.eye(T*3, dtype=np.int64)
    for _ in range(T):
        assert np.trace(f) == np.trace(g)
        f, g = f @ first, g @ second
    assert np.trace(f)-np.trace(g) == 6*T
    print("空间移缝    协方差压缩和 Wick 乘积通过，漏移缝偏差 %.5g，误移颜色偏差 %.5g，"
          "首次绕行差 %d" % (wrong_seam, wrong_color, 6*T))


def outer_and_moments():
    # 二阶分支作交换，模拟 SU(3) ⋊ C2。K 逐核非负但有负特征值。
    K = np.array([[1,3], [3,1]], dtype=object)
    C = np.array([[0,1], [1,0]], dtype=object)
    one = np.eye(2, dtype=object)
    projection = (one+C)*F(1,2)
    assert np.array_equal(K @ C, C @ K)
    for base in ((0,0,0), (1,0,2)):
        orbit = sorted({base, tuple((-a) % 3 for a in base)})
        def kernel(x, y):
            value = np.zeros_like(K)
            for sigma, g in ((1, one), (-1, C)):
                if x == tuple(sigma*a % 3 for a in y):
                    value += K @ g
            return value
        raw = np.block([[kernel(x, y) for y in orbit] for x in orbit])*F(1,2)
        projected = K @ (projection if len(orbit) == 1 else one)
        # 行和 4 与逐核非负一道给精确范数。两个压缩的完整幂迹不同。
        assert all(v == 4 for v in raw.sum(axis=1))
        for q in (2,4,12,30):
            target = 4**q + (2**q if len(orbit) == 2 else 0)
            assert np.trace(np.linalg.matrix_power(raw, q)) == target
            assert np.trace(np.linalg.matrix_power(projected, q)) == target
    # 固定能级双根滤波。簇内单项偏差为 h，中心只偏移 h²。
    target = F(1,2)
    p = lambda x: (x-1)**2*(x-F(1,4))**2
    assert p(1) == p(F(1,4)) == 0 and p(target) > 0
    for power in (8,16,32):
        h = F(1, 2**16)
        xy = [target+h+h*h, target-h+h*h]
        scaled = lambda k: sum((x/target)**power*p(x)/p(target)*(x-target)**k for x in xy)
        assert h*h <= scaled(2) <= 3*h*h
        assert abs(scaled(1)) <= 8*power*h*h
        assert sum(x-target for x in xy) == 2*h*h
        assert abs(sum(x**power for x in xy)-2*target**power) < 10*power**2*h*h
    print("投影与能级  两个限制的最大本征值均为 4，二次迹分别为 16、20。双根矩过滤通过")


def heat_constant():
    # R104 的 Mellin 积分在 z=0 处先扣极点，再求有限部分。
    x, w = np.polynomial.legendre.leggauss(88)
    r = (1+x)*.5
    weights = w*.5
    v = r[None,:]
    rho = r[:,None]
    h = ((1-rho)*(1-rho*v)*(1-v)/(1+v+rho*v)**3) @ weights
    regular = np.sum(weights*(h-.25)/r)
    derivative = np.sum(weights*(1-r)*np.log1p(r)/(1+r)**3)
    kappa = regular + derivative - (1.5-np.euler_gamma+np.log(2))/4
    close(kappa, (np.euler_gamma+np.log(2))/4-1., 2e-12)
    # 与径向截断不同，前三列的谱范数截断会留下一段角体积。
    t = np.pi*(np.arange(32768)+.5)/32768
    inner = -2*np.mean(np.sin(t)**2*np.log(np.sin(t)))
    # q 积分按对数间隔做，未使用反导数公式。
    logxi = -12.
    edges = np.linspace(logxi, np.log(40.), 27)
    outer = logxi
    for a, b in zip(edges[:-1], edges[1:]):
        q = np.exp(a + (b-a)*r)
        outer += (b-a)*np.sum(weights*q**3*np.cosh(q)/np.sinh(q)**3)
    close(inner+outer, 1., 2e-11)
    close(kappa+inner+outer, (np.euler_gamma+np.log(2))/4, 2e-11)
    print("热迹常数    κ₁=%.12f，内外余段之和 %.12f，合并 %.12f" %
          (kappa, inner+outer, kappa+inner+outer))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请勿使用 python -O，脚本依赖 assert。")
    connected_components()
    gauge_jacobian()
    far_complex()
    mixed_grid()
    nonlinear()
    bridge_and_exponents()
    short_time_window()
    long_time_segments()
    seam_locality()
    outer_and_moments()
    bands()
    local_counterexamples()
    heat_constant()
    print("通过。仅复算列明的有限恒等式、反例及数值，不代替渐近证明。")
