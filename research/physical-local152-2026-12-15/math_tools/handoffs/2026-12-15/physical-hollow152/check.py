"""HO 第 152 轮有限复算。仅用标准库和 NumPy，无外部输入输出文件。"""

from fractions import Fraction as Fr
from itertools import product
import math
import os

# 不需要在小矩阵上启动多条 BLAS 线程。
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np


def close(a, b, eps=2e-10):
    np.testing.assert_allclose(a, b, rtol=eps, atol=eps)


def exact_four_cycle():
    """以有理数直接枚举所有偶端点，区分给定轨道和给定代表。"""
    k = [Fr(w, 64) for w in (53, 4, 3, 4)]
    c = k[0] - k[2]
    cos = (1, 0, -1, 0)
    powers = [[Fr(1), Fr(0), Fr(0), Fr(0)]]
    for _ in range(10):
        powers.append([sum(powers[-1][j] * k[(l-j) % 4] for j in range(4))
                       for l in range(4)])
    for i, p in enumerate(powers):
        assert sum(p) == 1 and p[0] - p[2] == c**i
    costs = []
    for b in range(4):
        post = [k[z] * k[(b-z) % 4] / powers[2][b] for z in range(4)]
        assert sum(post) == 1
        costs.append(sum(post[z] * (1-c*cos[z]) for z in range(4)))
    assert sum(d*p for d, p in zip(costs, powers[2])) == 1 - c*c
    assert max(costs) > 1 - c*c > min(costs)
    count = 0
    for q in range(1, 6):
        # 选更紧的有理阈值，q(1-c^2) <= -log(c^(2q))。
        cut = 2*q*(1-c*c)
        mass_open, mass_circle = Fr(0), Fr(0)
        for jumps in product(range(4), repeat=q):
            count += 1
            if sum(costs[i] for i in jumps) <= cut:
                w = math.prod(powers[2][i] for i in jumps)
                mass_open += w
                # 统一第一片取零后，乘回它在计数测度下的四个选择。
                mass_circle += 4*w*powers[2*q][sum(jumps) % 4]
        assert Fr(1, 2) <= mass_open <= 1
        assert mass_open**2 <= mass_circle <= 4*sum(a*a for a in powers[2*q])
    print("HO32–37  有理四循环，偶片相对位移表", count)


def finite_transfer():
    """两个标签、九个角。跳标签要伴随位移。生成矩阵实对称。"""
    n = 9
    size = 2*n
    idx = np.arange(size)
    phase = np.exp(2j*np.pi*np.arange(n)/n)
    shifts = (idx[None, :]//n)*n + (idx[None, :] + np.arange(n)[:, None]) % n
    mat = np.zeros((size, size))

    def link(a, b, w):
        mat[a, a] -= w
        mat[b, b] -= w
        mat[a, b] += w
        mat[b, a] += w

    for a in range(n):
        link(a, (a+1) % n, .15)
        link(a+n, n+(a+1) % n, 1.35)
        link(a, n+(a+2) % n, .28)
        link(a, n+(a-1) % n, .07)
    mat[n:, n:] -= .31*np.eye(n)
    vals, vec = np.linalg.eigh(mat)
    dt = .12

    def heat(j):
        return (vec*np.exp(j*dt*vals)) @ vec.T

    def coeff(A, mode=0):
        return np.einsum("k,ikj->ij", phase**mode, A[:, shifts])/n

    T, M, V, P = [{} for _ in range(4)]
    for j in range(1, 17):
        T[j] = heat(j)
        assert T[j].min() > 0
        M[j] = coeff(T[j]).real
        V[j] = coeff(T[j], 1)
        P[j] = V[j]/M[j]
        assert np.max(abs(P[j])) <= 1 + 1e-11
        for l in range(n):
            close(P[j][:, shifts[l]], P[j]*np.conj(phase[l]))
            close(P[j][shifts[l]], P[j]*phase[l])
        if j > 1:
            for table in (T, M, V):
                close(table[j-1] @ table[1], table[j])
    return n, shifts, phase, mat, dt, T, M, V, P, coeff


def posterior_and_slope(data):
    """先按两端所有配准直接枚举，再用两段 Fourier 核重算。"""
    n, shifts, phase, mat, dt, T, M, V, P, coeff = data
    s = 8
    vals, vec = np.linalg.eigh(mat)
    # 每个谱项的导数绝对值在最短时间最大，直接求逐点上界。
    def majorant(mode):
        r = np.zeros_like(mat)
        for l, lam in enumerate(vals):
            r += abs(lam)*math.exp(dt*lam)*abs(coeff(np.outer(vec[:, l], vec[:, l]), mode))
        return r

    rm = majorant(0)
    rv = majorant(1)
    lm = M[1] + s*dt*rm
    D = ((2*rv + rm) @ lm + lm @ rm)/M[s]
    moments = {t: (abs(V[t])**2 / M[t]) @ M[s-t] / M[s] for t in range(1, s)}
    pairs = 0
    for t in range(1, s):
        assert (moments[t] >= abs(P[s])**2 - 1e-10).all()
        if t > 1:
            slope = (moments[t-1] - moments[t])/dt
            assert (slope >= -1e-10).all() and (slope <= D + 1e-10).all()
        for x, y in product((0, n), repeat=2):
            first = T[t][shifts[:, x]]
            last = T[s-t][shifts[:, y]]
            full = first[:, None, :] * last[None, :, :] / (n*n*M[s][x, y])
            mu = full.sum(axis=(0, 1))
            close(full.sum(), 1.)
            close(mu, M[t][x]*M[s-t][:, y]/M[s][x, y])
            F = np.einsum("a,abz->z", phase.conj(), full)/mu
            close(F, P[t][x])
            close(np.einsum("a,b,abz->", phase.conj(), phase, full), P[s][x, y])
            close(mu @ abs(F)**2, moments[t][x, y])
            basis = np.array([abs(F)*(F/abs(F))**j for j in range(1, 5)]).T
            close(mu @ basis, np.zeros(4))
            close(basis.conj().T @ (mu[:, None]*basis), np.eye(4)*moments[t][x, y])
            for u in range(t+1, s):
                joint = (M[t][x, :, None] * T[u-t] * M[s-u][None, :, y])/M[s][x, y]
                close(joint.sum(axis=1), mu)
                close(F @ joint, P[u][x]*joint.sum(axis=0))
                loss = np.sum(joint*abs(F[:, None]-P[u][x][None, :])**2)
                close(loss, moments[t][x, y] - moments[u][x, y])
                # 固定前后两层的标签，模拟钉墙。钉后要重新做 Gram 归一。
                for a, b in product((0, 1), repeat=2):
                    rows, cols = slice(a*n, (a+1)*n), slice(b*n, (b+1)*n)
                    law = joint[rows, cols]
                    law = law/law.sum()
                    f, g = F[rows], P[u][x][cols]
                    cost = np.sum(law*abs(f[:, None]-g[None, :])**2)
                    h = basis[rows]
                    close(law.sum(axis=1) @ h, np.zeros(4))
                    close(h.conj().T @ (law.sum(axis=1)[:, None]*h), np.eye(4)*abs(f[0])**2)
                    pred = (law.T @ h)/law.sum(axis=0)[:, None]
                    actual = (law[:, :, None]*abs(h[:, None, :]-pred[None, :, :])**2).sum(axis=(0, 1))
                    assert (actual <= cost*np.arange(1, 5)**2 + 1e-10).all()
                    pairs += 1
    print("HO4–10、18、27  四时点预测及条件方差，钉值组合", pairs)


def actual_endpoints(data):
    """HO31d–n。只移动实际开桥中的内部两张片，保留起末实得代表。"""
    n, shifts, _, mat, dt, T, M, V, P, coeff = data
    s = 8
    c = 1
    w_plus = sum(abs(coeff(T[c], l)) for l in range(n))
    assert (w_plus + 1e-12 >= T[c]).all()
    assert np.linalg.norm(w_plus, 2) <= 1+np.trace(T[1]-M[1])+1e-10
    B = {j: T[s-c-j] @ w_plus for j in range(2, 7)}
    L = {j: (abs(V[j])**2 / M[j]) @ B[j] for j in range(2, 7)}
    max_loss = np.zeros_like(mat)
    ngram = 0
    ntest = 0
    for t in range(2, 6):
        for u in range(t+1, 7):
            close(T[u-t] @ B[u], B[t])
            for x in range(2*n):
                f = P[t][x]
                y_loss = abs(f[:, None]-P[u][x][None, :])**2
                # 原起点不动，仅在末端用 w_plus。对角公共平移须保留差平方。
                true = T[t][x] @ (T[u-t]*y_loss) @ T[s-u]
                bound = T[t][x] @ (T[u-t]*y_loss) @ B[u]
                close(bound, M[t][x] @ (T[u-t]*y_loss) @ B[u])
                close(bound, L[t][x]-L[u][x])
                assert (true <= bound+2e-11).all()
                max_loss[x] = np.maximum(max_loss[x], true/((u-t)*dt*T[s][x]))
                ntest += len(f)
                if x % n != 0:
                    continue
                # 双侧实得代表的内段似然比，逐对筛选两端层标签。
                col = np.array([np.ones_like(f), f, abs(f)*(f/abs(f))**2]).T
                zeta = np.maximum(abs(P[t-1][x]), 1e-30)
                prev = np.array([P[t-1][x], zeta*(P[t-1][x]/zeta)**2]).T
                reverse = T[t-1][x, :, None]*T[1] / T[t][x][None, :]
                predictors = reverse.T @ prev
                for y in range(2*n):
                    ref = M[t][x, :, None]*T[u-t]*M[s-u][:, y]/M[s][x, y]
                    law = T[t][x, :, None]*T[u-t]*T[s-u][:, y]/T[s][x, y]
                    close(ref.sum(), 1.)
                    close(law.sum(), 1.)
                    ratio = ((T[t][x]/M[t][x])[:, None] *
                             (T[s-u][:, y]/M[s-u][:, y])[None, :] *
                             M[s][x, y]/T[s][x, y])
                    close(ref*ratio, law)
                    for a, b in product((0, 1), repeat=2):
                        rows, cols = slice(a*n, (a+1)*n), slice(b*n, (b+1)*n)
                        w = law[rows, cols]
                        base = ref[rows, cols]
                        Z = w.sum()/base.sum()
                        normalized = w.sum(axis=1)/w.sum()
                        gram = col[rows].conj().T @ (normalized[:, None]*col[rows])
                        cc = .23
                        kept = (base*(ratio[rows, cols] >= cc)).sum(axis=1)/base.sum()
                        lower = (cc/Z)*col[rows].conj().T @ (kept[:, None]*col[rows])
                        assert np.linalg.eigvalsh(gram-lower).min() >= -1e-10
                        # HO31i 真实前一步条件平均相对于候选 F 的误差。
                        errors = normalized @ abs(predictors[rows]-col[rows, 1:])**2
                        step = abs(P[t-1][x, :, None]-P[t][x, None, rows])**2
                        current = np.sum(step*reverse[:, rows]*normalized[None, :])
                        assert (errors <= current*np.array([1, 4])+1e-10).all()
                        ngram += 1
    # 用谱项的导数逐项取模控制所有时刻。非正谱保证最短时刻已足够。
    vals, vec = np.linalg.eigh(mat)
    RT = np.zeros_like(mat)
    RM = np.zeros_like(mat)
    RV = np.zeros_like(mat)
    for l, lam in enumerate(vals):
        block = (abs(lam)*math.exp(dt*lam))*np.outer(vec[:, l], vec[:, l])
        RT += abs(block)
        RM += abs(coeff(block))
        RV += abs(coeff(block, 1))
    D = ((2*RV+RM) @ (T[1]+s*dt*RT) + (M[1]+s*dt*RM) @ RT) @ w_plus
    assert (D+1e-10 >= T[s]*max_loss).all()
    close(np.max(max_loss[shifts[1]][:, shifts[1]]-max_loss), 0.)
    print("HO31d–n  实得端片逐时差商", ntest, "项，条件 Gram 与再预测", ngram, "组")



def localized_predictors(data):
    """HO31s–v 对任一不变删集的上端，以及条件平均的模长控制。"""
    n, _, _, _, _, T, M, V, P, coeff = data
    s, a, a0 = 8, 2, 1
    times = range(a, s-a+1)
    w = np.maximum.reduce([sum(abs(coeff(T[t], j)) for j in range(n))
                           for t in times])
    vals, basis = np.linalg.eigh(V[a])
    active = vals > 1e-10
    v = (abs(basis[:, active])*vals[active]) @ abs(basis[:, active].T)
    for t in times:
        assert (v+1e-10 >= abs(V[t])).all() and (w+1e-10 >= T[t]).all()
    H = abs(P[s]) >= .91*np.linalg.norm(V[s], 2)
    assert H.any() and not H.all()
    cuts = 0
    for t in times:
        for D in range(1, n+1):
            # 模态先取零，再取正负交错，剩余项逐一取模。
            inside = sorted(range(n), key=lambda k: min(k, n-k))[:D]
            tail = sum(abs(coeff(T[t], k)) for k in range(n) if k not in inside)
            error = np.maximum(0., T[t]-D*M[t])
            assert (error <= tail+1e-10).all()
            cuts += 1
    print("HO31x  真实核相对平移均值的截断上端", cuts, "组")
    steps = 0
    for erase in (0, 1):
        C = (np.arange(2*n)//n == erase)
        ell = np.linalg.norm((T[a0]-M[a0])[:, C])
        N = np.trace(T[2*(a-a0)]-M[2*(a-a0)])
        assert np.linalg.norm(v[:, C]) <= math.sqrt(N)*ell+1e-10
        envelope = (v*C) @ w
        mx = np.zeros_like(T[s])
        for t in times:
            residual = ((T[t]*abs(P[t])**2)*C) @ T[s-t]
            assert (residual <= envelope+1e-11).all()
            mx = np.maximum(mx, residual)
            for x in range(2*n):
                f, prev = P[t][x], P[t-1][x]
                reverse = T[t-1][x, :, None]*T[1]/T[t][x, None, :]
                raw = abs(prev)[:, None]*(prev/abs(prev))[:, None]**np.arange(1, 19)
                pred = reverse.T @ raw
                assert (abs(pred) <= (reverse.T @ abs(prev))[:, None]+1e-10).all()
                # 不同谐波共用模长的界。右端不含次数。
                local = (abs(f)**2*C) @ (T[t][x, :, None]*T[s-t])
                jump = np.sum(reverse*abs(prev[:, None]-f)**2, axis=0)
                bound = 2*(local + (jump*T[t][x]) @ T[s-t])
                leak = ((T[t][x]*C)*abs(pred.T)**2) @ T[s-t]
                assert (leak <= bound+1e-11).all()
                steps += leak.size
        assert np.sum(H*T[s]*mx) <= (np.linalg.norm(H*T[s])*math.sqrt(N)*ell
                                      *np.linalg.norm(w, 2)+1e-10)
    print("HO31s–v  不变删集、所有内步的上界及按模长估计，逐项", steps)


def selection_and_windows():
    """实际增长的循环上直接求奇异值、角读数命中率和独立误报率。"""
    tests = 0
    worst_hit = 1.
    smallest = 1e6
    for b in (64, 256, 1024):
        n = b
        k = np.arange(n)
        roots = (n**2/(2*math.pi**2))*np.sin(math.pi*k/n)**2

        def transition(t):
            p = np.fft.ifft(np.exp(-t*roots)).real
            assert p.min() > -1e-13
            p = np.maximum(p, 0)
            return p/p.sum()

        # 母桥总时长 2，起点为零，末点为一圈的八分之一。
        a, y = transition(1), n//8
        assert math.exp(-2*roots[1]) > .3
        for r in (1, 4):
            d = r/b
            angle_count = math.isqrt(b//r)
            inner = transition(d)
            end = transition(1-d)
            Q = a[:, None]*inner[(k[None, :]-k[:, None]) % n]*end[(y-k) % n]
            close(Q.sum(), transition(2)[y])
            Q /= Q.sum()
            p, v = Q.sum(axis=1), Q.sum(axis=0)
            s = np.linalg.svd(Q/np.sqrt(p[:, None]*v), compute_uv=False)
            close(s[0], 1.)
            # 这里的 0.8、0.25 仅为本有限例的阈值。
            rank = np.count_nonzero(s[1:]**2 >= .8)
            smallest = min(smallest, rank/math.sqrt(b/r))
            assert rank >= math.floor(.25*math.sqrt(b/r))
            bins = ((-k) % n)*angle_count//n
            hist = np.bincount(bins, weights=p, minlength=angle_count)
            keep = hist[bins] <= 5./angle_count
            delta = (bins[:, None]-bins[None, :]) % angle_count
            event = keep[:, None] & ((delta <= 1) | (delta == angle_count-1))
            hit = Q[event].sum()
            fake = (p[:, None]*v)[event].sum()
            assert hit > .8 and fake <= 15/angle_count + 1e-10
            worst_hit = min(worst_hit, hit)
            positive = Q > 0
            info = (Q[positive]*np.log(Q[positive]/(p[:, None]*v)[positive])).sum()
            assert info >= hit*math.log(1/fake)-math.log(2)-1e-9
            # HO31y。此例模长处处超过门槛，两个相邻点随机舍入即可。
            off = ((-k) % n)*angle_count/n - bins
            report = np.zeros((n, angle_count))
            report[k, bins] = 1-off
            report[k, (bins+1) % angle_count] = off
            real = report.T @ Q
            close(real.sum(axis=0), v)
            ref = (p @ report)[:, None]*v
            ok = real > 0
            label_info = np.sum(real[ok]*np.log(real[ok]/ref[ok]))
            assert -.0000001 <= label_info <= info+1e-9
            assert label_info >= math.log(angle_count)-3
            tests += 1
    print("HO31o–r、31y  增长循环", tests, "组，最小归一秩、最小命中率 %.4g %.4g" %
          (smallest, worst_hit))


def partition_envelope():
    """比较选取读数前后的端点分割。"""
    rng = np.random.default_rng(31)
    for _ in range(16):
        U = rng.normal(size=(6, 7))+1j*rng.normal(size=(6, 7))
        T = rng.random((7, 7))
        R = rng.random((7, 8))
        q, p = rng.random(6), rng.random(8)
        kernel = rng.uniform(-2, 2, (57, 7, 7))*T
        D = (U @ kernel @ R)*q[None, :, None]*p
        # P 和 Q 作用在密度上，各列和为一。
        def average(x):
            same = (np.arange(len(x))[:, None]//2 == np.arange(len(x))[None, :]//2)
            mat = same*x[:, None]**2
            return mat/mat.sum(axis=0)
        a, b = average(q), average(p)
        cost = lambda z: abs(z).max(axis=0).sum()
        left = cost(D-a @ D)
        right = cost(D-D @ b.T)
        assert cost(D-a @ D @ b.T) <= left+right+1e-9
        v = q[:, None]*U
        assert left <= 2*(abs(v-a @ v) @ T @ R @ p).sum()+1e-9
    print("HO31j  自适应选择的两次端点分割", 16*57, "张表")



def many_anchors(data):
    n, _, _, _, _, T, M, V, P, coeff = data
    c = abs(P[2])
    d = 1-((T[1]*P[1].real) @ T[1])/T[2]
    avg = coeff(T[2]*d).real/M[2]
    direct = ((M[1]*(1-abs(P[1])**2)) @ M[1])/M[2]
    close(avg, direct)
    assert (avg <= 2*(1-c) + 1e-10).all()
    count = 0
    for q in (2, 3, 4):
        s = 2*q
        prod_mean = np.linalg.matrix_power(abs(V[2]), q)/M[s]
        assert (prod_mean >= abs(P[s])-1e-10).all()
        eta = .91*np.linalg.norm(V[s], 2)
        H = abs(P[s]) >= eta
        B = np.sum(H*M[s]**2)
        assert H.any() and not H.all()
        assert (np.linalg.norm(V[s], 2)-eta)**2 <= B + 1e-10
        # 第一个角取零，乘回 n。其余所有偶片含实际角。
        rest = np.indices((2*n,)*q).reshape(q, -1)
        total = hit = hit_circle = 0.
        for x0 in (0, n):
            seq = np.vstack((np.full(rest.shape[1], x0), rest))
            I = (seq[:-1], seq[1:])
            E = (seq[0], seq[-1])
            weights = n*np.prod(T[2][I], axis=0)
            mu = H[E]*weights*M[s][E]
            chosen = H[E] & (np.prod(c[I], axis=0) >= eta/2) & (d[I].sum(axis=0) <= 4*math.log(2/eta))
            total += mu.sum()
            hit += mu[chosen].sum()
            hit_circle += (weights*T[s][E])[chosen].sum()
            count += len(chosen)
        close(total, B)
        assert hit + 1e-9 >= B*eta/(2*(2-eta))
        assert hit*hit <= B*hit_circle + 1e-9
        assert hit_circle <= B + np.trace(T[2*s]-M[2*s]) + 1e-9
    print("HO32–37  两标签九角，逐一核对偶片表", count)


def coding():
    """独立角信号经短桥的直接信息，单个份额则完全无信息。"""
    gaps = []
    for m in (2, 4, 8, 16, 32):
        q, n = m*m, 8*m
        # 循环连续时间最近邻游走，单步扩散时长与 1/q 同阶。
        k = np.arange(n)
        phase = np.exp(2j*np.pi*k/n)
        roots = np.exp(-4*.7*np.sin(np.pi*k/n)**2)
        kernel = np.fft.ifft(roots).real
        close(kernel.sum(), 1.)
        assert kernel.min() >= -1e-13
        rho = kernel**2/(kernel @ kernel)
        shifts = 8*np.arange(m)
        prob = np.array([np.roll(rho, l) for l in shifts])
        ref = prob.mean(axis=0)
        cost = 1 - (phase[shifts, None]*(roots[1]*phase.conj())[None, :]).real
        one = np.sum(prob*cost)/m
        assert q*one < 1.
        ix = prob > 0
        info = np.sum(prob[ix]*np.log(prob[ix]/np.broadcast_to(ref, prob.shape)[ix]))/m
        test_exp = np.sum(ref[None, :]*np.exp(-q*cost))/m
        assert info + 1e-10 >= -q*one - math.log(test_exp)
        assert test_exp <= 3/math.sqrt(q)
        # 给每个角另掺一份独立均匀角，公开两个加法份额中的一个。
        a = (k[:, None] + k[None, :]) % n
        single = np.stack([(p[a]/n).sum(axis=0) for p in prob])
        close(single, np.ones((m, n))/n)
        gaps.append(math.log(m)-info)
    assert all(-1e-10 <= g <= 1 for g in gaps)
    print("HO38–41  信号试算 q=4 至 1024，单个信号最大熵差 %.6g" % max(gaps))


def quat(a, b):
    ab = np.sum(a[..., 1:]*b[..., 1:], axis=-1, keepdims=True)
    v = a[..., 0:1]*b[..., 1:] + b[..., 0:1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((a[..., 0:1]*b[..., 0:1]-ab, v), axis=-1)


def sphere_ward():
    """在实际三球电面上，用有限的前侧混合直接求导、复算得分。"""
    rng = np.random.default_rng(152)
    n = 7
    signs = np.array([1., -1., -1., -1.])
    worst1 = worst2 = 0.
    count = 0

    def haar(shape):
        a = rng.normal(size=shape+(4,))
        return a/np.linalg.norm(a, axis=-1, keepdims=True)

    for beta in (.4, 2., 5., 11.):
        for _ in range(12):
            z = haar((n,))
            previous = haar((n,))
            links = haar((n, n))
            old = np.array([np.roll(previous, a, axis=0) for a in range(n)])
            transported = quat(quat(links, old), np.roll(links, -1, axis=1)*signs)
            prior = rng.normal(size=n)
            phase = np.exp(-2j*np.pi*np.arange(n)/n)
            frame = quat(np.eye(4)[None, 1:, :], z[:, None, :])

            def tilted(target):
                e = prior+beta*np.einsum("ijk,jk->i", transported, target)
                w = np.exp(e-e.max())
                return e.max()+math.log(w.sum()), w/w.sum()

            ell, weights = tilted(z)
            mean = weights @ phase
            score = beta*np.einsum("aek,elk->ael", transported, frame).reshape(n, -1)
            score -= weights @ score
            cov = score.T @ (weights[:, None]*score)
            grad = score.T @ (weights*(phase - mean))
            diag = np.einsum("a,aek,ek->e", weights, transported, z)
            hess = cov - beta*np.diag(diag.repeat(3))
            C = hess + (beta+1e-7)*np.eye(3*n)
            assert np.linalg.eigvalsh(C-cov).min() >= -1e-11
            for mask in (np.ones(n, dtype=bool), np.arange(n) % 2 == 1, np.arange(n) < 1):
                keep = mask.repeat(3)
                sub = C[keep][:, keep]
                value = np.vdot(grad[keep], np.linalg.solve(sub, grad[keep])).real
                assert value <= 1-abs(mean)**2 + 2e-11
                count += 1
                h = rng.normal(size=(n, 3)) * mask[:, None]
                h /= np.linalg.norm(h)
                tangent = np.einsum("ej,ejk->ek", h, frame)
                lengths = np.linalg.norm(h, axis=1, keepdims=True)

                def sample(time):
                    target = z*np.cos(time*lengths) + time*tangent*np.sinc(time*lengths/np.pi)
                    l, w = tilted(target)
                    return l, w @ phase

                step = 1e-3
                lm2, fm2 = sample(-2*step)
                lm1, fm1 = sample(-step)
                lp1, fp1 = sample(step)
                lp2, fp2 = sample(2*step)
                fd1 = (fm2-8*fm1+8*fp1-fp2)/(12*step)
                fd2 = (-lm2+16*lm1-30*ell+16*lp1-lp2)/(12*step**2)
                worst1 = max(worst1, abs(fd1-h.ravel() @ grad))
                worst2 = max(worst2, abs(fd2-h.ravel() @ hess @ h.ravel()))
    assert worst1 < 1e-6 and worst2 < 1e-5
    print("HO19–23  三球电面及自由边子阵", count,
          "组，梯度、Hessian 最大差 %.3g %.3g" % (worst1, worst2))


def independent_layers():
    """一对相邻时间层用积分直接核对 LY 预测平滑和 HO31 的费用。
    真实电面 exp(beta*x·y)。两侧各用有限个三球点作离散积分。
    用高斯混合解析公式对中间路径求预测及噪声平均的梯度。
    """
    nodes, weights = np.polynomial.legendre.leggauss(10)
    time_grid = .5+.25*nodes
    # 四维球点都在同一大圆，第三、四个高斯方向自动积掉。
    gh, gw = np.polynomial.hermite.hermgauss(22)
    grid = np.array(list(product(np.sqrt(2)*gh, repeat=2)))
    w_noise = np.outer(gw, gw).ravel()/math.pi
    angle = 2*np.pi*np.arange(6)/6
    x = np.column_stack([np.cos(angle), np.sin(angle)])
    y = x @ np.array([[.8, -.6], [.6, .8]])
    a = np.exp(.45*np.cos(angle))
    b = np.exp(-.65*np.sin(angle))
    xx = np.repeat(x, len(x), axis=0)
    yy = np.tile(y, (len(x), 1))

    for beta in (.5, 1.5, 3.):
        joint = a[:, None]*np.exp(beta*(x @ y.T))*b[None, :]
        joint /= joint.sum()
        f = np.cos(angle)+.3*np.sin(2*angle)
        f -= joint.sum(axis=1) @ f
        mean_y = (f @ joint)/joint.sum(axis=0)
        D = np.sum(joint*(f[:, None]-mean_y[None, :])**2)
        smoothed = np.zeros(len(xx))
        gx = np.zeros_like(xx)
        gy = np.zeros_like(yy)
        for t, w in zip(time_grid, weights/2):
            points = ((1-t)*xx+t*yy)[:, None, :] + math.sqrt(t*(1-t)/beta)*grid[None, :, :]
            logits = beta/t*(points @ x.T) + np.log(a)
            posterior = np.exp(logits-logits.max(axis=-1, keepdims=True))
            posterior /= posterior.sum(axis=-1, keepdims=True)
            u = posterior @ f
            grad = beta/t * ((posterior*f) @ x - u[:, :, None]*(posterior @ x))
            grad = np.einsum("aji,j->ai", grad, w_noise)
            gx += (1-t)*w*grad
            gy += t*w*grad
            smoothed += w*(u @ w_noise)
        # 嵌入到单位三球后，另外两个坐标上的导数为零。
        gx -= np.sum(gx*xx, axis=1, keepdims=True)*xx
        gy -= np.sum(gy*yy, axis=1, keepdims=True)*yy
        energy = joint.ravel() @ np.sum(gx**2+gy**2, axis=1)
        val = smoothed.reshape(joint.shape)
        loss = np.sum(joint*(val-f[:, None])**2)
        cost_x = np.sum(joint*(val-(joint*val).sum(axis=0)/joint.sum(axis=0))**2)
        cost_y = np.sum(joint*(val-((joint*val).sum(axis=1)/joint.sum(axis=1))[:, None])**2)
        assert loss <= D + 1e-5 and energy <= 48*beta*D
        assert energy/beta+cost_x+cost_y <= 104*D + 1e-6
        assert abs(np.sum(joint*val)) < 3e-4
    print("HO31  两层高斯桥、梯度及两向重抽，三组数值求积")


def obstruction():
    """HO42 的有限算子独立对角化和 HO44 的量级。"""
    for h in (4, 7, 11):
        L = math.log(h)**2
        eps = h**(-.25)
        c = eps**2/(1+L)
        # 正交归一坐标。循环分量上的计数基须除以 sqrt(h)。
        J = np.kron(np.eye(h), np.ones((h, 1))/math.sqrt(h))
        P = np.kron(np.ones((h, h))/h, np.eye(h))
        R = np.kron(np.eye(h), np.roll(np.eye(h), 1, axis=1))
        I = np.eye(h*h)
        B = np.block([[-c*np.eye(h), eps*J.T], [eps*J, -I-L*(I-P)-h*h*(2*I-R-R.T)]])
        ev, vec = np.linalg.eigh(B)
        roots = np.linalg.eigvalsh([[-c, eps], [eps, -1]]).tolist()
        roots += [0., -(1+L+c)]*(h-1)
        for n in range(1, h):
            val = -1-4*h*h*math.sin(math.pi*n/h)**2
            roots.extend([val]+[val-L]*(h-1))
        close(ev, np.sort(roots))
        T = (vec*np.exp(.4*ev)) @ vec.T
        assert T.min() > 0
        weight = (h-1)*eps**2 / ((1+L)**2 + eps**2)
        slow = np.sum(vec[h:, abs(ev) < 1e-9]**2)
        close(slow, weight)
        assert np.trace(T[h:, h:]) >= weight
    factors = [2.**(p/2)/(1+(p*math.log(2))**2)**2 for p in (32, 64, 128, 256)]
    assert min(np.diff(factors)) > 0 and factors[-1] > 1e27
    print("HO42–44  三份完整对角化，四组 h 倍量级因子", ["%.3g" % v for v in factors])


if __name__ == "__main__":
    exact_four_cycle()
    data = finite_transfer()
    posterior_and_slope(data)
    actual_endpoints(data)
    partition_envelope()
    selection_and_windows()
    localized_predictors(data)
    many_anchors(data)
    coding()
    sphere_ward()
    independent_layers()
    obstruction()
    print("HO 有限复算通过。未生成四维原历史。")

