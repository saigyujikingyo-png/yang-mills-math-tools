"""第 142 轮的确定性有限复算。运行 python3 -B check.py，需要 NumPy。

仅检验离散代数、概率恒等式、有限层示例和尺度对照。
不向原 Wilson 表、物理极限或共同正隙外推。
"""
from fractions import Fraction as F
from itertools import product
from math import exp, gcd, log, log1p, pi, sqrt

import numpy as np


def close(x, y, atol=2e-10, rtol=2e-10):
    if not np.allclose(x, y, atol=atol, rtol=rtol):
        raise AssertionError((x, y))


def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def multiply(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i+j] += a*b
    return trim(r)


def derivative(p):
    return [j * a for j, a in enumerate(p) if j] or [F(0)]


def advance_roots(p, s):
    p = list(p)
    for _ in range(len(p) - 1):
        for i, a in enumerate(derivative(p)):
            p[i] += s*a
    return p


def negative_remainder(p, q):
    p = list(p)
    while len(p) >= len(q) and any(p):
        a = p[-1] / q[-1]
        for j in range(1, len(q)+1):
            p[-j] -= a * q[-j]
        trim(p)
    return [-x for x in p]


def real_simple_count(p):
    """Sturm 链在无穷两端的变号数。先核对最大公因子为常数。"""
    chain = [p, derivative(p)]
    while len(chain[-1]) > 1:
        chain.append(negative_remainder(chain[-2], chain[-1]))
    assert chain[-1][0] != 0

    def changes(sign):
        signs = [q[-1] * sign**(len(q)-1) > 0 for q in chain]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return changes(-1) - changes(1)


def check_polynomials():
    cases = broken = 0
    for d in range(1, 8):
        for z in (F(-3), F(-1, 2), F(-1, 16), F(1, 16), F(1, 2), F(1), F(3)):
            for e in (F(0), F(1, 64), F(1, 2)):
                p = [F(1)]
                for i in range(d):
                    p = multiply(p, [-((i % 3)-1)*z - (i % 2)*e, F(1)])
                s = z**4 + z**(4*d+4)
                out = advance_roots(p, s)
                assert real_simple_count(out) == d
                cases += 1
    # 真多项式 (u-z+z^8)^2 在 z 的 8 阶截断后可出现复根。
    for z in map(F, ("1/128", "1/16", "1/8", "1/4", "1/2", "3/4", "1", "3/2", "2")):
        g = z-z**8
        q = [z*z, -2*g, F(1)]
        broken += int(g*g < z*z)
        out = advance_roots(q, 2*(z**4+z**12))
        assert real_simple_count(out) == 2
        if z <= F(1, 4):
            # 两个输出根相对 g 的最大误差不超过 10 z^4。
            discriminant = out[1]**2 - 4*out[0]
            assert abs(-out[1]/2-g) < 5*z**4
            assert discriminant < 100*z**8
        cases += 1
    assert broken >= 6
    print("PK11  有理 Sturm 计数", cases, "截断后先出现复根的情形", broken)


def check_hermitian():
    cases = 0
    for a in (0., 1e-4, .5, 1., 3.):
        for z in (-3., -.1, .1, .4, 2., .2+.3j, -.5-.1j):
            # 伴随矩阵表示 u²-a²-z²。上半面零点先用秩一投影消掉。
            r = a*a+z*z
            M = np.array([[0, r], [1, 0]], dtype=complex)
            G = 2*np.diag([1, r])
            F0 = sqrt(2)*np.diag([1, z-1j*a])
            F1 = sqrt(2)*np.diag([1, z+1j*a])
            projection = np.diag([0., 1.])
            B_inv = (z+1j*a)/(z-1j*a)
            close((np.eye(2)+(B_inv-1)*projection) @ F0, F1)
            close(sqrt(2)*np.diag([1, z-1j*a]) @ F1, G)
            close(G @ M, M.T @ G)
            H = F1 @ M @ np.linalg.inv(F1)
            close(H, np.array([[0, z-1j*a], [z+1j*a, 0]]))
            close(H @ H, r*np.eye(2))
            if np.isreal(z):
                close(H, H.conj().T)
            cases += 1
    print("PK11  Hermite 矩阵、有理消零与多项式化", cases)


def check_collision():
    # 真实频率在简并及避免交叉时的二阶界。t-epsilon 不固定。
    counts = 0
    b, gamma, slope, a = .8, .4, -1., 2.
    eye = np.eye(2)
    max_variance_ratio = 0.
    for gap, t in product((0., 1e-8, 1e-3, .01, .1, .3), (1., 3., 29., 97., 300.)):
        for v in np.linspace(-.5, .5, 65):
            z = 1j*v
            H = ((a+slope*z+b*z*z/2)*eye
                 + np.array([[gamma*z, gap], [gap, -gamma*z]]))
            ev = np.linalg.eigvals(H)
            assert max(ev.real) <= a + gap - b*v*v/2 + 1e-12
            ratio = sum(np.exp(t*(ev-a-gap))) / (1+exp(-2*t*gap))
            exact = (np.exp(t*(slope*z+b*z*z/2))
                     * np.cosh(t*np.sqrt(complex(gap**2+gamma**2*z*z)))
                     / np.cosh(t*gap))
            close(ratio, exact, atol=5e-11)
            assert abs(ratio) <= exp(-b*t*v*v/2)+1e-11
            counts += 1
        second = b*t + gamma**2*t*(t if gap == 0 else np.tanh(t*gap)/gap)
        assert second >= b*t
        max_variance_ratio = max(max_variance_ratio, second/t)
    assert max_variance_ratio > 40
    print("PK5–12  首根碰撞与避免交叉", counts, "方差除 t 最大值", round(max_variance_ratio, 6))


def check_cycles():
    # 8 个有三个颜色的坐标。非常数颜色权 1/2，直接按轨道给各个余类计重。
    n = 8
    full = set(product(range(3), repeat=n))
    weights = np.zeros((n, n+1), dtype=int)
    while full:
        first = min(full)
        orbit = {first[j:]+first[:j] for j in range(n)}
        full.difference_update(orbit)
        k = sum(c != 0 for c in first)
        for m in range(0, n, n//len(orbit)):
            weights[m, k] += 2**(n-k)
    total = int(weights.sum())
    assert total == 4**n
    cases = 0
    for ell, v in product(range(n), np.linspace(-.75, .75, 13)):
        phase = np.exp(2j*pi*ell*np.arange(n)/n)
        observed = phase @ weights @ np.exp(1j*v*np.arange(n+1))/total
        p = n//gcd(ell, n)
        predicted = ((1+2*(np.exp(1j*v)/2)**p)**(n//p))/2**n
        close(observed, predicted)
        cases += 1
    print("PK13  整数余类和长度谱的联合特征函数", cases, "构形", 3**n)


K = 64
X = 4.
LOG2 = log(2.)
ELL = 1/K


def binomial(n, p):
    """从众数向两侧递推，避免大二项式系数溢出。"""
    mode = int((n+1)*p)
    k = np.arange(n+1)
    result = np.ones(n+1)
    right = k[mode+1:]
    left = k[:mode][::-1]
    result[mode+1:] = np.cumprod((n+1-right)/right*(p/(1-p)))
    result[:mode] = np.cumprod((left+1)/(n-left)*((1-p)/p))[::-1]
    return result/result.sum()


def w(y):
    return 16*2.**(-y)


def log_active(t, y):
    # AL28 活动项相对于平台 2^(Kt) 的对数。
    return K*y*log1p(w(t)) + K*t*(log1p(w(y))-LOG2)


def wall(t, y):
    # 双墙上 Kt 条独立链的对面端点相同数。真实活动条件下的律、得分。
    n, s = K*t, y/2
    j = np.arange(n+1)
    same = (1+w(s))**2/(17*(1+w(y)))
    law = binomial(n, same)
    a0 = K*log1p(w(t))
    score = a0 - j*LOG2*w(s)/(1+w(s)) + (n-j)*LOG2/(2**s-1)
    log_kernel_ratio = (ELL*a0 + j*log((1+w(s+ELL))/(1+w(s)))
                        + (n-j)*log((1-2.**(-s-ELL))/(1-2.**(-s))))
    log_a = np.logaddexp(0., log_active(t, y+ELL)) - np.logaddexp(0., log_active(t, y))
    assert log_a <= 0
    return law, score, log_kernel_ratio, log_a


def variance(law, values):
    mean = np.sum(law * values)
    return np.sum(law * (values-mean)**2)


def check_peak():
    atom, variance_ratio, width_signal = [], [], []
    frequency_checks = shape_checks = 0
    for t in (32, 64, 128, 256, 512):
        n = K*t
        j = np.arange(n+1)
        dual = binomial(n, .5)
        mu = K*log1p(w(t))-LOG2*j
        square_weight = dual*np.expm1(ELL*mu)**2
        active = square_weight/square_weight.sum()
        atom.append(sqrt(t)*active[n//2])
        variance_ratio.append(variance(active, mu)/t)
        assert .09 < atom[-1] < .11
        assert 7 < variance_ratio[-1] < 8
        assert max(active) < .12/sqrt(t)
        for v in (0., .002, .01, .03, .12, .25, .6):
            # PK3 的玩具模型。直接的特征函数与三个迹差比较。
            direct = np.sum(active * np.exp(1j*v*mu))
            def tilted(s):
                return np.exp(s*K*log1p(w(t)) + n*np.log((1+np.exp(-LOG2*s))/2))
            transformed = (tilted(1j*v)-2*tilted(ELL+1j*v)+tilted(2*ELL+1j*v))
            close(direct, transformed/square_weight.sum(), atol=1e-10)
            assert abs(direct) <= 1.01*exp(-3*t*v*v)+1e-10
            frequency_checks += 1
        law, score, log_r, log_a = wall(t, X)
        keep = log_r < log_a
        actual = law*keep
        actual /= actual.sum()
        centered = score-np.sum(actual*score)
        close(np.sum(law*np.exp(log_r)), exp(log_active(t, X+ELL)-log_active(t, X)))
        close(np.sum(law*np.exp(2*log_r)), exp(log_active(t, X+2*ELL)-log_active(t, X)))
        assert np.sum(law[~keep] * score[~keep]**2) < 1e-30
        close(variance(actual, score)/t, variance_ratio[-1], atol=1e-5, rtol=1e-6)
        width_signal.append(np.sum(actual[np.abs(centered) >= sqrt(t)]))
        assert width_signal[-1] > .65
        for steps in (-12, -6, -2, 2, 6, 8):
            h = steps/K
            y = X+h
            assert (K*y) % 2 == 0
            law_y, _, log_ry, log_ay = wall(t, y)
            keep_y = log_ry < log_ay
            law_cond_y = law_y*keep_y
            law_cond_y /= law_cond_y.sum()
            full_aff = np.sum(np.sqrt(law)*np.sqrt(law_y))
            exact = exp(log_active(t, (X+y)/2) - .5*(log_active(t, X)+log_active(t, y)))
            close(full_aff, exact, atol=5e-11)
            # K y 为偶数，两条半弧及额外一格均在同一微观格上。
            observed = np.sum(np.sqrt(actual)*np.sqrt(law_cond_y))
            assert observed <= exp(-.7*t*h*h)+1e-10
            shape_checks += 1
    print("PK3–4  AL28 二差特征函数", frequency_checks,
          "中心原子乘 sqrt(t)", np.round(atom, 6))
    print("PK14–18  双墙条件得分方差除 t", np.round(variance_ratio, 6),
          "偏离 sqrt(t) 的最小质量", round(min(width_signal), 6))
    print("PK19  变短及变长亲和度", shape_checks)


def check_likelihood():
    # 完整列举二色正链的两端，按候选时间移位和长度同时做似然判决。
    n, q = 7, 7
    bits = np.array(list(product((0, 1), repeat=n)), dtype=np.int8)
    left = np.repeat(bits, len(bits), axis=0)
    right = np.tile(bits, (len(bits), 1))
    lengths = (1., 1.8, 3.1, 5.8)
    rows, labels = [], []
    for j, x in enumerate(lengths):
        r = 2**(-x/2)
        for l in range(q):
            matches = (left == np.roll(right, l, axis=1)).sum(axis=1)
            root = ((1+r)/2)**matches * ((1-r)/2)**(n-matches)
            rows.append(root/(1+r*r)**(n/2))
            labels.append((j, l))
    rows = np.array(rows)
    law = rows**2
    close(law.sum(axis=1), 1.)
    affinity = rows @ rows.T
    cells = 0
    for i, (j, l) in enumerate(labels):
        for k, (h, m) in enumerate(labels):
            y, z = lengths[j], lengths[h]
            p = n//gcd(n, m-l)
            exact = (1 + 2**(-p*(y+z)/2))**(n//p)
            exact /= ((1+2**(-y))*(1+2**(-z)))**(n/2)
            close(affinity[i, k], exact)
            cells += 1
    chosen = law.argmax(axis=0)
    labels_array = np.array(labels)
    for i, (j, l) in enumerate(labels):
        wrong = labels_array[:, 1] != l
        assert law[i, wrong[chosen]].sum() <= affinity[i, wrong].sum()+1e-12
        for k in range(1, len(lengths)):
            wrong = np.abs(labels_array[:, 0]-j) >= k
            assert law[i, wrong[chosen]].sum() <= affinity[i, wrong].sum()+1e-12
    # 另核 AL11 的偶数分母及 PK19 用到的面积估计。
    shear = 0
    for t in (64, 128, 256, 512, 1024):
        q = 2**int(log(t/(2*X), 2))
        for l in range(1, q):
            p = q//gcd(q, l)
            assert p % 2 == 0
            for u in (7*X/8, X, 33*X/32):
                a, b = sorted((t/p, p*u))
                assert a >= 7*X/4
                close(a*b, t*u)
                rho = 17/64
                assert (u/X)*(rho + (1-rho)*(X/a)**2) < .6
                shear += 1
    print("PK19–20  两墙联合判决构形", len(left), "剪切亲和度", cells,
          "偶分母上端", shear)


def theta(s):
    return 1 + 2*sum(exp(-pi*s*k*k) for k in range(1, 128))


def flux(x, y, z, rho, g):
    out = 1.
    for edge in (x, y, z):
        v = rho*edge**2/(y*z)
        out *= (theta(v*g*g)*theta(v/(g*g)))**3
    return out


def check_control():
    g, z, rho = 1.25, 1., .5
    ratios = []
    for x in (48., 96., 192.):
        square = [flux(x, x, z, k*rho, g) for k in (1, 2, 3)]
        close(square[0], (x/(rho*z))**3, rtol=1e-10)
        ratios.append(square[0]*square[2]/square[1]**2)
        tube = flux(x, 2., z, rho, g)
        fixed_limit = np.prod([(theta(rho*g*g*a)*theta(rho*a/(g*g)))**3
                               for a in (2., .5)])
        close(tube, fixed_limit)
        close(2*pi/x*x, 2*pi)
        assert 2*2*pi/x < .3
    close(ratios, 64/27, rtol=1e-10)
    print("尺度对照  三色 Maxwell 方盒通量三迹比", np.round(ratios, 8),
          "固定横宽通量极限", round(fixed_limit, 6))


def main():
    check_polynomials()
    check_hermitian()
    check_collision()
    check_cycles()
    check_peak()
    check_likelihood()
    check_control()
    print("全部有限复算通过。")


if __name__ == "__main__":
    main()
