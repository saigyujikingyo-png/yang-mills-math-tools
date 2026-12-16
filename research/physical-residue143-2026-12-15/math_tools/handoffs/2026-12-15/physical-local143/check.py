#!/usr/bin/env python3
"""LL1–20 的有限算例。固定种子，使用 NumPy，无外部输入，不写文件。"""
from fractions import Fraction
from itertools import combinations, product
from math import exp, log, prod, sqrt
import os

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

RNG = np.random.default_rng(143142)
TOL = 4e-9


def close(a, b):
    err = np.max(np.abs(a - b))
    assert err < TOL, err
    return err


def pos(a):
    assert np.linalg.eigvalsh((a+a.T)*.5)[0] > -TOL


def spectral(w, v, func):
    return (v * func(w)) @ v.T


def digits(n):
    return ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)


def lift(p, key):
    mass = np.bincount(key, weights=p)
    return np.eye(mass.size)[key] * np.sqrt(p / mass[key])[:, None]


def checks_scalar():
    count = 0
    for d, j in product(range(1, 36), range(-48, 49)):
        x = Fraction(j, 48)
        old, cur = 0, 1
        for _ in range(1, d):
            old, cur = cur, 2*x*cur-old
        # 不约分 sin 的商，按第二类多项式递推。
        assert (3+(d*d-1)*(1-x*x))*cur**2 <= 3*d*d
        count += 1
    print("LL18 有理比较", count)


def tilted_layers():
    """先积掉两侧的带零权旧端片，再逐位生成新端片和内段的真实热浴。"""
    count = nr = slow = 0
    worst = 0.
    for widths in ((2, 2), (2, 1, 2), (2, 2, 1, 2), (2, 1, 1, 1, 2),
                   (2, 1, 1, 1, 1, 2), (1,)*7, (1,)*8):
        d = len(widths)-1
        height = np.repeat(np.arange(d+1), widths)
        n = len(height)
        bits = digits(n)
        labels = [bits[:, height == j] @ (1 << np.arange(w))
                  for j, w in enumerate(widths)]
        cap = max(np.sum(np.abs(height-j) == 1) for j in range(d+1))
        for regime, scale in enumerate((.4, 1.15, 2.6, 5.)):
            energies = np.zeros(len(bits))
            for i in range(d):
                k, l = labels[i:i+2]
                tab = RNG.uniform(-1, 1, size=(int(k.max()+1), int(l.max()+1)))
                if regime >= 2:
                    # 产生接近一的非常数方向。
                    tab = .1*tab + 1.2*np.where(np.indices(tab.shape).sum(0) % 2, -1., 1.)
                energies += scale*tab[k, l]
            for j, weight in [(0, [1, 0, .2, .4]), (-1, [0, .6, 0, 1])]:
                old = RNG.uniform(.15, 2., size=(4, 1 << widths[j]))
                boundary = np.asarray(weight) @ old
                energies += np.log(boundary[labels[j]])
            p = np.exp(energies-energies.max())
            p /= p.sum()
            size = len(p)
            eye = np.eye(size)
            heat = [np.zeros((size, size)) for _ in range(2)]
            row = np.arange(size)
            for i in range(n):
                col = row ^ (1 << i)
                den = p + p[col]
                h = heat[height[i] % 2]
                h[row, row] += p[col]/den
                h[row, col] -= np.sqrt(p*p[col])/den
            gen = sum(heat)
            close(gen @ np.sqrt(p), 0.)
            eig, vec = np.linalg.eigh(gen)
            eig = np.maximum(0., eig)
            M, E = [lift(p, key) for key in (labels[0], labels[-1])]
            groups = []
            for parity in (0, 1):
                sel = (height % 2 == parity)
                groups.append(lift(p, bits[:, sel] @ (1 << np.arange(sel.sum()))))
            U, V = groups
            B = V.T @ U
            T = E.T @ M
            sigma = np.linalg.svd(T, compute_uv=False)
            # TA13 用真热浴的同序号变分值。
            upper = 1/np.cosh(d*np.arccosh(1+eig[:len(sigma)]/cap))
            assert np.all(sigma <= upper+TOL)
            nr += np.count_nonzero(sigma > 1e-8)
            # 递推 p(D)g，两次项之间在相应奇偶空间相减。
            now = groups[d % 2].T @ E
            prev = np.zeros(((U if d % 2 else V).shape[1], E.shape[1]))
            for step in range(1, d):
                block = B.T if (d+step) % 2 == 0 else B
                prev, now = now, 2*(block@now)-prev
            v = V @ (now/d)
            u = np.linalg.solve(eye+heat[1]/cap, v)
            worst = max(worst, close(M.T@v, T.T), close(M.T@u, T.T))
            pos(u.T @ (heat[1]-heat[0]) @ u)
            energy = u.T@gen@u
            pos(v.T@v-u.T@u-energy/cap)
            pos((cap/2)*v.T@(eye-U@U.T)@v-energy)
            tau = (2*d*d+1)/(3*cap)
            pos(np.eye(E.shape[1])-u.T@u-tau*energy)
            pos(M.T@np.linalg.solve(eye+tau*gen, M)-T.T@T)
            for loss in (.01, .08, .23, .5):
                theta = 1.
                hot = spectral(eig, vec, lambda x: np.exp(-theta*tau*x/loss))
                w, a = np.linalg.eigh(T.T@T)
                F = M@a[:, w >= (1-loss)**2]
                lim = exp(-theta*(2-loss)/(1-loss)**2)
                pos(F.T@hot@F-lim*np.eye(F.shape[1]))
                slow += F.shape[1]-1
            # 直接复算 LL5、6。此正层链每位的异层邻点不超过四。
            weight = np.zeros_like(gen)
            weight2 = np.zeros_like(gen)
            for i in range(n):
                col = row ^ (1 << i)
                den = p+p[col]
                x = height[i]/d
                for mat, alpha in [(weight, x), (weight2, x*x)]:
                    mat[row, row] += alpha*p[col]/den
                    mat[row, col] -= alpha*np.sqrt(p*p[col])/den
            pos((weight2@gen+gen@weight2)/2 + 6*gen/d**2-weight@weight)
            g = np.sqrt(p)[:, None]*np.eye(2)[labels[0]%2]
            f = np.sqrt(p)[:, None]*np.eye(2)[labels[-1]%2]
            h = np.linalg.solve(eye+d*d*gen, f)
            a = np.sum(f*(f-h))
            close(a, np.sum((f-h)**2)+d*d*np.sum(h*(gen@h)))
            assert a <= 7*np.sum((f-g)**2)+TOL
            count += 1
    assert slow > 0
    print(f"LL5–6、17–20，TA13，{count} 组内段，{nr} 个非零方向，"
          f"LL20 非常数检验 {slow} 项，配对最大差 {worst:.3g}")


def matrix_at(p, sym):
    """从概率加权的欧氏基转到逐状态坐标。"""
    return sym*np.sqrt(p[None, :]/p[:, None])


def pair(p, channel):
    joint = p[:, None]*channel
    J = joint/np.sqrt(np.outer(p, joint.sum(0)))
    K = J @ J.T
    close(K @ np.sqrt(p), np.sqrt(p))
    w, vec = np.linalg.eigh(np.eye(len(p))-K)
    assert min(w) >= -TOL and max(w) <= 1+TOL
    return K, np.clip(w, 0, 1), vec


def repeat(p, K, joint, r, w, vec):
    """枚举每次重新读取截面的单条轨迹。矩阵 K 使用欧氏坐标。"""
    pv = joint.sum(1)
    z_given_v = joint.T/p[:, None]
    n_checks = 0
    for j, threshold, lag in product((2, 3, 4), (.24, .75, 1.15), (1, 9)):
        A = r**j >= threshold*p**(j-1)
        R = np.linalg.matrix_power(K, lag)
        markov = matrix_at(p, R)
        F = (A.T*z_given_v).sum(1)
        s = p@F
        # 给 c 的分量由 1_V 支撑，这里链状态本身就是 V。
        h = (p*(F**2))@np.diag(markov)
        limit = .21
        cutoff = vec[:, w <= limit]
        mat = np.diag(np.sqrt(p)*F)
        low = np.linalg.norm(cutoff.T@mat)**2
        err = np.linalg.norm((np.eye(len(p))-cutoff@cutoff.T)*np.sqrt(p))**2
        assert sqrt(low) >= s-sqrt(s*err)-TOL
        assert h >= low*(1-limit)**lag-TOL
        same = (p*F**j)@(np.diag(markov)**(j-1))
        base = true = 0.
        for path in product(range(len(pv)), repeat=j):
            if not np.all(A[list(path)], axis=0).any():
                continue
            base += np.prod(pv[list(path)])
            law = p*z_given_v[:, path[0]]
            for step in path[1:]:
                law = (law@markov)*z_given_v[:, step]
            true += law.sum()
        assert base <= 1/threshold+TOL
        if s > 0:
            assert same >= s*(h/s)**(j-1)-TOL
        assert true >= same-TOL
        n_checks += 1
    return n_checks


def disintegration(p, z_given_v, u_given_z, channel, global_spec, cuts, times):
    """给定某一删后记录，以实得字母的概率逐项积分，含条件与共用两种窗。"""
    m = len(p)
    K, w, vec = pair(p, channel)
    joint = z_given_v.T*p
    z = joint.sum(1)
    r = joint / z[:, None]
    P = joint/np.sqrt(np.outer(z, p))
    trajectories = repeat(p, K, joint, r, w, vec)
    vu = joint.T @ u_given_z
    old = vu / vu.sum(0)
    # LL4 的第一项在每一个 (c,z) 上验算。
    for j in range(len(z)):
        close(np.sum(r[j, :, None]*u_given_z[j]*old/r[j, :, None]), 1.)
    h = matrix_at(p, spectral(w, vec, lambda value: 1/(1+value)))
    H = matrix_at(p, np.eye(m)-K)
    energy = np.sum(p[:, None]*h*(H@h))
    a = 1 - p@np.diag(h)
    close(a, np.sum(p[:, None]*(np.eye(m)-h)**2)+energy)
    assert a <= 2*(1 - p@np.diag(channel))+TOL
    assert np.min(h) > -TOL
    close(h.sum(1), 1.)
    close(p@h, p)
    delta = 1/m
    b = np.eye(m)+delta*p
    scores, losses = [], []
    for t in times:
        heat = spectral(w, vec, lambda value: np.exp(-t*value))
        Rb = matrix_at(p, heat)@b
        LL9 = np.sum(p[:, None]*h**2*np.log(b/Rb))
        assert LL9 <= t*energy+TOL
        rhat = r @ Rb / (1+delta)
        cost = np.sum(joint*np.log(r/rhat))
        survival = p @ np.log((1+delta)/np.diag(Rb))
        assert cost <= survival+TOL
        assert survival <= t*a+log(1+delta)+3*a*log(4*m/(3*delta*a))+TOL
        S = np.trace(P @ heat @ heat @ P.T)
        scores.append(S)
        assert np.sum(z[:, None]*rhat**2/p) <= S+TOL
        losses.append(np.sum(vu*np.maximum(0, np.log(old/(p[:, None]*S)))))
        assert losses[-1] <= 4+2*cost+TOL
        if t >= 2:
            n = int(t/2)
            assert t == 2*n
            assert S <= np.trace(P@np.linalg.matrix_power(K, 2*n)@P.T)+m*exp(-2*n)+TOL
    moments = []
    rare = 0
    for cutoff in cuts:
        # LL13 先保持原线性压缩。
        sub = vec[:, w <= cutoff]
        Q = np.sum((P@sub)**2)
        for t, S in zip(times, scores):
            assert S <= Q+m*exp(-2*t*cutoff)+TOL
        # 在束内重新正交化，另验共同无条件谱表。
        for version, (mass, eig, vectors) in enumerate(((p, w, vec), global_spec)):
            F = vectors[:, eig <= cutoff]
            u = matrix_at(mass, F@F.T)
            fail = np.diag(u)**2 < .25
            rare += int(fail.sum())
            if not version:
                assert p[fail].sum() <= 4*(1+1/cutoff)*a+TOL
            E = F/np.sqrt(mass)[:, None]
            gram = E.T@(p[:, None]*E)
            root = np.linalg.cholesky(gram)
            basis = np.linalg.solve(root, E.T).T
            close(basis.T@(p[:, None]*basis), np.eye(F.shape[1]))
            b0 = p@(u*u)
            moments.append(b0.sum())
            Dj = []
            for j in range(len(z)):
                matrix = basis.T@(r[j, :, None]*basis)
                value = np.linalg.eigvalsh(matrix)[-1]
                Dj.append(value)
                assert np.all(r[j]*~fail <= 4*b0*value+TOL)
                # LL15 第二项按真实 (V,Z) 分布积分。
                assert np.sum(r[j, ~fail]**2/(4*b0[~fail]*value)) <= 1+TOL
            avg = z@Dj
            assert avg <= F.shape[1]+TOL
            assert np.sum(z[:, None]*(r@basis)**2) <= avg+TOL
    return np.log(scores), np.asarray(moments), rare, np.asarray(losses), trajectories


def posterior_chain():
    count = rare = paths = 0
    bits = digits(4)
    m = len(bits)
    cuts = (.002, .05, .2, .5, .975)
    times = (.125, 1., 16., 48.)
    for noise in (.014, .04, .12):
        prior = RNG.uniform(.2, 2., size=m)
        prior /= prior.sum()
        f = np.where(np.eye(2) == 1, 1-noise, noise)
        channel = np.prod(f[bits[:, None, :], bits[None, :, :]], axis=2)
        _, eig, vectors = pair(prior, channel)
        global_spec = prior, eig, vectors
        z_given_v = [f[bits[:, j]] for j in range(4)]
        obs = [z_given_v[j]@f for j in range(4)]
        joint = prior[:, None]*np.prod([obs[j][:, bits[:, j]] for j in range(4)], axis=0)
        prob_u = joint.sum(0)
        totals = np.zeros((m, len(times)))
        forecast = prior@np.maximum(0., np.log(m*prior))-np.sum(joint*np.log(joint/prob_u))
        bound = np.full(len(times), forecast)
        # 同一 v、u、z 上独立重算非均匀后验。
        posterior = np.zeros((5, m, m))
        posterior[0] = joint/prob_u
        r_at = np.zeros((4, m, m, m))
        for i in range(4):
            # 第 i 步保持 u 的第 i+1 至末位，删掉 u_i。
            price = np.zeros(2*len(cuts))
            for suffix in range(1 << (3-i)):
                mask = (np.arange(m) >> (i+1)) == suffix
                p = joint[:, mask].sum(1)
                weight = p.sum()
                p /= weight
                posterior[i+1][:, mask] = p[:, None]
                cond = p[:, None]*z_given_v[i]
                r_at[i][:, mask, :] = (cond/cond.sum(0))[:, bits[:, i]][:, None, :]
                logs, moments, nr, losses, n_paths = disintegration(
                    p, z_given_v[i], f, channel, global_spec, cuts, times)
                paths += n_paths
                price += weight*moments
                bound += weight*losses
                totals[mask] += logs
                count += 1
                rare += nr
            assert np.max(price) <= 1+TOL
        # 逐个完整 U 合并同场四个费用，不以四个边缘期望之积代替。
        loss = prob_u@np.maximum(log(m)-totals, 0.)
        assert np.all(loss <= bound+TOL)
        for j in (2, 3, 4):
            q = j/(j-1)
            left = right = 0.
            for i in range(4):
                left += (j*np.log(r_at[i])-(j-1)*np.log(posterior[i+1][:, :, None]))*q**(3-i)/(j-1)
                right += np.log(r_at[i]/posterior[i][:, :, None])*q**(4-i)
            close(left, right+q**4*np.log(posterior[0][:, :, None])-np.log(prior[:, None, None]))
    assert rare > 0
    print(f"LL4、7–16，共 {count} 份条件表，{count*len(times)} 个时长，"
          f"{2*count*len(cuts)} 个谱窗，低投影失准字母 {rare} 项")
    print(f"LL21–24，{paths} 组固定时距轨迹，{9*m**3} 项同场后验乘积")


def controls():
    # 各位独立重抽的低窗在无序的正负对上不可线性读出，但能测其二阶矩。
    for n in range(2, 10):
        x = 2*digits(n)-1
        f = np.column_stack((np.ones(len(x)), x))
        close(f.T@f/len(x), np.eye(n+1))
        v = f[:len(f)//2]
        w = f[::-1][:len(f)//2]
        close(np.sum(((v+w)/2)**2, axis=1), 1.)
        second = (v[:, :, None]*v[:, None, :]+w[:, :, None]*w[:, None, :])/2
        close(np.linalg.eigvalsh(second)[:, -1], n)
        # 给定一枚独立哑位，条件二阶矩恒等于单位矩阵。
        for copy in (f, f[::-1]):
            close(np.linalg.eigvalsh(copy.T@copy/len(copy))[-1], 1.)
    for theta, m in product((.25, 1., 2.), (10**4, 10**6, 10**8)):
        s = 1+(m-1)*exp(-2*theta)
        assert abs(log(m/s)-2*theta) < exp(2*theta)/m
        assert 1+Fraction(m-1, m*m) < 1+Fraction(1, m)
    print("8 组独立热浴符号，9 组时长斜率对照")


def wilson():
    # S³ 点积在归一 Haar 下的密度正比于 sqrt(1-x²)。
    theta = np.arange(1, 129)*np.pi/129
    x = np.cos(theta)
    mass = np.sin(theta)**2*(2/129)

    def phi(F):
        r = np.linalg.norm(F)
        tilted = mass*np.exp(r*x)
        p = tilted/tilted.sum()
        center = p@x
        transverse = (1-p@(x*x))/3
        close(r*transverse, center)
        assert p@((x-center)**2) <= transverse+TOL
        assert transverse <= .25+TOL
        return log(tilted.sum())

    def staple():
        v = RNG.normal(size=4)
        return v/np.linalg.norm(v)

    for beta, n in product((0., .03, .08, .11, .39, 1.6, 4., 13.), range(32)):
        shared = sum(staple() for _ in range(5))
        a, b = beta*(shared+staple()), beta*(shared+staple())
        cost = np.sum((a-b)**2)/8
        logA = phi((a+b)/2)-(phi(a)+phi(b))/2
        assert logA >= -beta**2/8-TOL
        for xi in (.01, .2, .5, 1.):
            c = phi(a+xi*(a-b))-(1+xi)*phi(a)+xi*phi(b)
            assert -TOL <= c <= xi*(1+xi)*cost+TOL
    print("LL26–27，S³ 原六钉 256 组，指数矩 1024 项")


def nested():
    # 先按最小表直接枚举每一份独立观测。
    direct = count = 0
    for M, l in ((2, 1), (4, 2), (5, 3)):
        subsets = [set(s) for s in combinations(range(M), l)]
        for h in range(1, 5):
            R = Fraction(M**(h-1), l**h)
            total, second = Fraction(0), Fraction(0)
            for row in product(subsets, repeat=h):
                ratio = R*len(set.intersection(*row))
                total += ratio
                second += ratio**2
                direct += 1
            assert total == len(subsets)**h
            assert second/total == R + Fraction(l-1, l)**h / Fraction(M-1, M)**(h-1)
    # 再用有理数检查四室的共同指数和所有刷新表。
    for j, b in product(range(2, 7), range(2, 5)):
        k = [b**((j**i-(j-1)**i)*(j-1)**(4-i)) for i in range(5)]
        assert k[0] == 1 and k[-1] == b**(j**4-(j-1)**4)
        qs = Fraction(j, j-1)
        assert Fraction((j-1)**4, j**4-(j-1)**4) == 1/(qs**4-1)
        assert prod(Fraction(M, l) for l, M in zip(k, k[1:])) == k[-1]
        for l, M in zip(k, k[1:]):
            R = [None]+[Fraction(M**(h-1), l**h) for h in range(1, j+1)]
            assert R[j] == b**((j-1)**4)
            moments = [None]+[R[h]+Fraction(l-1, l)**h/Fraction(M-1, M)**(h-1)
                              for h in range(1, j+1)]
            for refresh in product((0, 1), repeat=j-1):
                points = [0]+[i+1 for i, flag in enumerate(refresh) if flag]+[j]
                moment = prod(moments[r-q] for q, r in zip(points, points[1:]))
                assert moment <= 2**j*R[j]
                count += 1
    print(f"LL28–29，独立子集 {direct} 组，四室刷新表 {count} 项，均为有理数")


if __name__ == "__main__":
    assert __debug__
    checks_scalar()
    tilted_layers()
    posterior_chain()
    controls()
    wilson()
    nested()
