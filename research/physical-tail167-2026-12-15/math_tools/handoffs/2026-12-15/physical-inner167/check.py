"""IR 的确定性有限核对。Python 3、NumPy，无样本输入，不联网不写盘。"""

from collections import Counter
from fractions import Fraction
from math import factorial
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np


counts = Counter()


def check(name, test):
    flag = np.asarray(test, dtype=bool)
    if not flag.all():
        raise AssertionError((name, np.argwhere(~flag)[:8]))
    counts[name] += flag.size


def close(name, computed, expected, atol=2.0e-11):
    a, b = np.broadcast_arrays(computed, expected)
    err = abs(a - b) / (1.0 + abs(b))
    if not np.isfinite(err).all() or np.max(err) > atol:
        index = np.unravel_index(np.argmax(err), err.shape)
        raise AssertionError((name, index, a[index], b[index], err[index]))
    counts[name] += err.size


def positive(name, matrix):
    close(name, matrix, matrix.conj().T)
    check(name, np.linalg.eigvalsh(matrix) >= -3.0e-12)


def weighted_derivative():
    """x 是内边，y 是外边。逐列比较 IR10 和条件均值的实际谱导数。"""
    size = 160
    theta = np.arange(size) * (2 * np.pi / size)
    x, y = theta[:, None], theta[None, :]
    u = x - y
    potential = 1.0 - np.cos(u) + .27 * (1 - np.cos(x)) + .36 * (1 - np.cos(y))
    vx = np.sin(u) + .27 * np.sin(x)
    vy = -np.sin(u) + .36 * np.sin(y)
    omissions = []
    for beta in (.6, 1.4, 3.7, 7.1):
        mu = np.exp(-beta * potential)
        mu /= mu.sum()
        for order in range(1, 5):
            h = .18 + .82 * (.5 - .5 * np.cos(x)) ** order
            hx = .41 * order * np.sin(x) * (.5 - .5 * np.cos(x)) ** (order - 1)
            weight = mu * h
            mass = weight.sum(axis=0)

            def mean(a):
                return (weight * a).sum(axis=0) / mass

            def dot(a, b):
                return np.sum(weight * a * np.conjugate(b))

            for k in range(1, 6):
                e = np.exp(1j * (k * x + y))
                e2 = np.exp(1j * (2 * x - y))
                v = e + .4 * e2
                v_x = 1j * (k * e + .8 * e2)
                v_y = 1j * (e - .4 * e2)
                h0v = ((k**2 + 1) * e + 2 * e2) / beta + vx * v_x + vy * v_y
                a = np.cos(x + 2 * y)
                b = np.sin(2 * x + y)
                w = a + .6j * b + np.exp(1j * (x - y))
                w_x = -np.sin(x + 2 * y) + 1.2j * np.cos(2 * x + y)
                w_x += 1j * np.exp(1j * (x - y))
                w_y = -2 * np.sin(x + 2 * y) + .6j * np.cos(2 * x + y)
                w_y -= 1j * np.exp(1j * (x - y))
                g = w - mean(w)
                freq = np.fft.fftfreq(size, d=1 / size)
                outside = np.fft.ifft(1j * freq * np.fft.fft(mean(w)))
                cov = mean(vy * g)
                close("IR10 条件归一求导", outside, mean(w_y) - beta * cov)
                lhs = dot(h0v, g)
                inside = dot(v_x, w_x) / beta
                exterior = dot(v_y - mean(v_y), w_y - mean(w_y)) / beta
                transition = dot(v_x, hx / h * g) / beta
                remainder = np.sum(mass * mean(v_y) * np.conjugate(cov))
                close("IR10 极化分部", lhs, inside + exterior + transition + remainder)
                omissions.append(abs(lhs - inside - exterior - transition))
                close("IR10 复射线相位",
                      np.real(np.exp(.4j) * lhs),
                      np.real(np.exp(.4j) * (inside + exterior + transition + remainder)))
                angle = .5
                derivative = np.cos(angle) * v_x + np.sin(angle) * v_y
                force = np.cos(angle) * vx + np.sin(angle) * vy
                hessian = ((np.cos(angle) - np.sin(angle))**2 * np.cos(u)
                           + .27 * np.cos(x) * np.cos(angle)**2
                           + .36 * np.cos(y) * np.sin(angle)**2)
                close("IR35 固定方向分部",
                      np.sum(mu * abs(derivative - beta * force * v)**2),
                      np.sum(mu * (abs(derivative)**2 + beta * hessian * abs(v)**2)))
    check("IR10 漏协方差失败", .029 < max(omissions) < .031)


def su2_scalar():
    """六条旁路均为单位元，单边真条件律的 Haar 一维积分。"""
    count = 160
    t = np.arange(1, count + 1) * np.pi / (count + 1)
    x = np.cos(t)
    haar = 2.0 / (count + 1) * np.sin(t)**2
    close("IR35 三球 Haar", haar.sum(), 1)
    close("IR35 三球二矩", haar @ (x**2), .25)
    negative = 0
    for beta in (.125, .4, 1., 2., 5.):
        mu = haar * np.exp(6 * beta * (x - 1))
        mu /= mu.sum()
        # 右架速度 i 对 x 的导数为 -x_1。给定 x，E[x_1^2]=(1-x^2)/3。
        second = (1 - x**2) / 3
        for n in (1, 2, 5, 11, 17, 31, 60):
            v = ((1 - x) / 2)**n
            dx = n / 2 * ((1 - x) / 2)**(n - 1)
            kinetic = mu @ (second * dx**2) / beta
            potential = mu @ (6 * x * v**2)
            left = mu @ (second * (dx - beta * 6 * v)**2) / beta
            scale = kinetic + abs(potential)
            close("IR35 SU(2) 条件分部", left / scale, (kinetic + potential) / scale)
            if potential < 0:
                negative += 1
                check("IR35 单负方向下端", kinetic >= -potential - 1.e-13)
    check("IR35 严格负方向样例", negative >= 12)


def nested_variance():
    """d 改第一坐标，D 改前两个坐标。同一外壁逐项取有理权。"""
    for denominator in (13, 31, 127, 509):
        delta = Fraction(1, denominator)
        for outside in range(4):
            unconditional = {}
            inner_means = {}
            rare = {}
            v = {}
            for y in range(5):
                p = delta**2 * Fraction(1 + y + outside, 9)
                rare[y] = p
                cond = [1 - p, p / 3, 2 * p / 3]
                h = [delta, Fraction(1), Fraction(1)]
                z = sum(c * a for c, a in zip(cond, h))
                m2 = sum(c * a**2 for c, a in zip(cond, h))
                check("IR21 条件矩", delta <= z <= 2 * delta)
                check("IR24 均值范数", m2 / z**2 <= 2)
                for x in range(3):
                    unconditional[x, y] = Fraction(y + 1, 15) * cond[x]
                    v[x, y] = Fraction((x + 1) * (y - outside)**2, 7) + x - y
                inner_means[y] = sum(cond[x] * h[x] * v[x, y] for x in range(3)) / z
            check("IR25 关联模型归一", sum(unconditional.values()) == 1)
            big = sum(m * v[k] for k, m in unconditional.items())
            left = right = norm = mismatch = Fraction(0)
            for (x, y), mass in unconditional.items():
                var = mass * (v[x, y] - big)**2
                norm += var
                if x:
                    left += var
                    mismatch += mass * (inner_means[y] - big)**2
                right += mass * (1 if x else delta) * (v[x, y] - inner_means[y])**2
            check("IR25 均值差稀有增益", mismatch <= 2 * max(rare.values()) * norm)
            check("IR25 转移", left <= 2 * right + 4 * max(rare.values()) * norm)
            # 若均值差还能读 x，让它在稀有事件上取一、在其余场取零。
            unrestricted = {k: int(k[0] != 0) for k in unconditional}
            norm = sum(w * unrestricted[k]**2 for k, w in unconditional.items())
            on_bad = sum(w * unrestricted[k]**2 for k, w in unconditional.items() if k[0])
            check("IR25 读取小盒的失败对照", on_bad > 2 * max(rare.values()) * norm > 0)


def monotone_forms():
    """内边乘子与外边条件方差同时作矩阵检查。"""
    size = 32
    index = np.arange(size)
    mu = (1.1 + np.sin(1.11 * index)) / size
    mu = mu / mu.sum()
    delta = .03125
    outside_id = index // 8
    for m in (2, 3, 7, 12, 19):
        # 入场前为零，有一档过渡，其后恒一。保留从未入场者。
        crossing = ((index**2 + 5 * index + 7) % (m + 3)) - 1
        slope = (.1 + .8 * ((index * 11) % 27) / 27)**2
        forms, fields, diagonal, ds = [], [], [], []
        prev = np.zeros((size * 2, size * 2))
        hprev = np.full(size, delta)
        for i in range(m):
            a = np.where(i < crossing, 0., np.where(i > crossing, 1., slope))
            h = delta + (1 - delta) * a
            ds.append(h - hprev)
            hprev = h
            inner = np.diag(mu * h)
            outer = inner.copy()
            for label in range(4):
                mask = outside_id == label
                v = mu * h * mask
                outer -= np.outer(v, v) / v.sum()
                close("IR8 外部常量零型", outer @ mask, 0.)
            zero = np.zeros_like(inner)
            form = np.block([[inner, zero], [zero, outer]])
            positive("IR9 增量正序", form - prev)
            positive("IR9 只留外部的增量", outer - prev[size:, size:])
            forms.append(form)
            prev = form
            z = np.arange(2 * size) * .71 + .07
            field = np.sin((i + 2) * z) + .45 * np.cos((i + 1) * z)
            fields.append(field)
            diagonal.append(field @ form @ field)
        forms = np.array(forms)
        fields = np.array(fields)
        check("IR9 非对易情形", max(np.linalg.norm(form @ forms[-1] -
              forms[-1] @ form) for form in forms) > 1.e-7)
        tails = np.cumsum(fields[::-1], axis=0)[::-1]
        increments = forms.copy()
        increments[1:] -= forms[:-1]
        total = np.einsum("ai,aij,aj->", tails, increments, tails)
        expansion = sum(diagonal) + 2 * sum(
            fields[i] @ forms[i] @ tails[i + 1] for i in range(m - 1))
        close("IR29 增量恒等式", total, expansion)
        check("IR29 首档下端", total >= tails[0] @ forms[0] @ tails[0] - 1.e-11)
        cost = 0
        for i in range(m - 1):
            mask = crossing == i
            check("IR22 过渡区前后", np.all(ds[i][mask] + ds[i + 1][mask] == 1 - delta))
            left = mask * tails[i + 1, :size]**2
            right = (4 * ds[i] * (tails[i, :size]**2 + fields[i, :size]**2)
                     + 2 * ds[i + 1] * tails[i + 1, :size]**2)
            check("IR32 逐点支付", left <= right + 1.e-13)
            cost += mu @ left
        check("IR33 交叉项合并", cost <= 6 * total + 4 * sum(diagonal) + 1.e-11)
        kernel = np.fromfunction(lambda i, j: 64.**(-np.abs(i - j)), (m, m))
        positive("IR30 交叉系数算子", (1. + 2. / 63.) * np.eye(m) - kernel)
        b = np.eye(m) / np.sqrt(77)
        close("IR4 平均表与单时刻的区别", 77 * np.sum(b.mean(axis=0)**2), 1 / m)
        close("IR4 单时刻可有常数", 77 * (b**2).sum(axis=1), np.ones(m))


def scales_and_cauchy():
    for m in (2, 7, 11, 24):
        for power in (6, 10, 14):
            step = 2**power
            q = [16 * step**i for i in range(m)]
            beta = 2**(4 * (4 + power * m) + 30)
            times = [beta * x**2 for x in q]
            check("IR12 末端时间", times[-1] * beta.bit_length() <= beta * (1 << ((beta.bit_length() - 1) // 2)))
            check("IR12 指数余量", beta // q[-1]**2 >= 2**((beta.bit_length() - 1) // 2))
            radius = beta**2
            center = 2 * radius
            c1 = 64 * step
            for size in q:
                width = 16 * c1 * size
                for exponent in range(4, size.bit_length()):
                    ell = 2**exponent
                    angle = Fraction(2 * c1 * ell, width)
                    check("IR20 分段斜率", 0 < angle <= Fraction(1, 8))
                    if step * ell <= size:
                        check("IR22 满分比较只能取末段",
                              1 - angle / 2 > 1 - angle)
                        check("IR22 末段导数", 2 * angle / ell == Fraction(4 * c1, width))
                    else:
                        check("IR22 首段上端", Fraction(2, ell) <= Fraction(2 * step, size))
                center += width + c1 * size
                check("IR20 全部尺度可放入大盒", center <= 3 * radius)

    n = 256
    zeta = np.exp(2j * np.pi * np.arange(n) / n)
    modes = np.linspace(0, 8, 31)
    projection = np.sin(np.outer(np.arange(1., 5.), modes)) / 9
    for base in (.5, .75, 1., 1.5):
        z = base * (1 + zeta / 8)
        check("IR17 圆盘落入扇形", (abs(z) >= 1/3) & (abs(z) <= 2) &
              (abs(np.angle(z)) <= np.pi/6))
        for k in range(5):
            values = projection @ np.exp(-np.outer(modes, z))
            derivative = ((-8.)**k * factorial(k) *
                          np.mean(values * (zeta**(-k))[None, :], axis=1))
            target = projection @ ((base * modes)**k * np.exp(-base * modes))
            close("IR26 圆周抽取热导数", derivative, target, 3.e-10)


def saddle_iteration():
    # 归一化时间 x=lambda*s*t。将余项写为固定 eps。
    for eps in (1.e-3, 1.e-12, 1.e-30):
        x = np.linspace(0, 200, 801)
        barrier0 = np.exp(-x/2) + 1 + 2 * eps
        check("IR41 递推第零层", barrier0 >= 1)
        for j in range(1, 96):
            barrier = np.exp(-x/2) + 2.**(-j) + 2 * eps
            lhs = -.5 * np.exp(-x/2) + barrier
            check("IR41 微分上解", lhs >= .25 * barrier0 + eps)
            check("IR41 递推初值", barrier[0] >= 1)
            barrier0 = barrier
    for b in (30, 40, 60, 100):
        beta = Fraction(2**b)
        s = Fraction(1, 2**(b//5))
        check("IR35 分割尺度", beta*s**5 == 1)
        check("IR36 迭代长度", beta*s**3 == 2**(2*b//5))
        width = Fraction(16, 2**(2*b//5))
        check("IR39 递推系数", 1 / (beta * width**2) == s / 256)
        count = int(s/(2 * width))
        check("IR42 步长覆盖", s / 2 + count*width <= s < s / 2 + (count+1)*width)


def hessian_checks():
    # M=B+diag(m) 的谱落在 [-s,48]，m 的各坐标在 [0,24]。
    n = 29
    k = np.arange(1, n+1)
    rotation = np.sqrt(2/(n+1)) * np.sin(np.pi * np.outer(k, k) / (n + 1))
    close("IR45 实正交基", rotation.T @ rotation, np.eye(n))
    for s in (1.e-7, .003, .1, 1.):
        for power in (1, 3, 7):
            eigen = -s + (48 + s) * ((k - 1) / (n - 1))**power
            matrix = (rotation * eigen) @ rotation.T
            m = np.diag(12 * (1 + np.cos(.51 * k)))
            b = matrix - m
            positive("IR45 完整行和下端", b + m + s * np.eye(n))
            positive("IR45 完整行和上端", 96 * b + 144 * m + 98 * s * np.eye(n) - b @ b)
    # 两个分量对同一行相消，完整行和为零。
    b1 = np.array([[1., 0.], [0., 2.]])
    b2 = np.array([[-1., 0.], [0., 2.]])
    vector = np.array([1., 0.])
    close("IR7 配对可完全相消", (b1 + b2) @ vector, np.zeros(2))
    check("IR7 逐项绝对值未消失", np.linalg.norm(b1 @ vector) + np.linalg.norm(b2 @ vector) > 1)


def mismatch_checks():
    size = 61
    m = 17
    labels = np.arange(1, size+1, dtype=float)
    base = np.sqrt(2 / (size + 1)) * np.sin(np.pi * np.outer(labels, labels) / (size + 1))
    source = base[:, :m]
    raw = source.copy()
    angles = .09 * np.sin(labels[:m])
    raw *= np.cos(angles)
    raw += base[:, m:2*m] * np.sin(angles)
    close("IR51 源等距", source.T @ source, np.eye(m))
    close("IR51 原读数等距", raw.T @ raw, np.eye(m))
    for tmax in (.5, 2, 9, 17):
        energy = .005 * np.exp(3 * np.sin(1.3 * labels))
        thermal = np.exp(-energy * tmax)
        times = tmax * 4.**np.arange(-7, 1, dtype=float)
        averaged = np.mean(np.exp(-np.outer(energy, times)), axis=1)
        dg = (np.sqrt(energy) * averaged)[:, None] * source
        end = (np.sqrt(energy) * thermal)[:, None] * source
        positive("IR51 终时不超过平均的能量", dg.T @ dg - end.T @ end)
        vals, basis = np.linalg.eigh(dg.T @ dg)
        initial = source.T @ (energy[:, None] * source)
        mismatch = np.linalg.norm(source - raw)**2
        for fraction in (1, 4, 7, 11, 15):
            threshold = .5 * (vals[fraction-1] + vals[fraction])
            sub = basis[:, :fraction]
            for time in (.1, 1., 4., 23.):
                diss = 1 - np.exp(-time * energy)
                bound = np.eye(fraction) * (2 * tmax * np.linalg.eigvalsh(initial).max() +
                                            time * threshold)
                low = source @ sub
                positive("IR51 低根子空间", bound - low.T @ (diss[:, None] * low))
                prob = np.sum(diss[:, None] * raw**2) / m
                limit = (m - fraction + 2 * fraction * bound[0, 0] + 2 * mismatch)/m
                check("IR51 归一失配计数", prob <= limit + 1.e-12)


def refresh_checks():
    """逐外壁枚举两块的可逆更新、内根平台、乘积谱和重抽差。"""
    x = np.arange(5)
    for wall in (-1., 0., 1.):
        pi = np.exp(-.6 * x + .12 * wall * np.cos(x))
        pi /= pi.sum()
        mass = np.outer(pi, pi).ravel()
        weight = np.sqrt(mass)
        h = np.array([.02, .02, .08, 1., 1.])
        mean = pi * h / (pi @ h)
        single = np.diag(1 - h) + np.outer(h, mean)
        left = np.kron(single, np.eye(5))
        right = np.kron(np.eye(5), single)
        total = left @ right
        close("IR58 逐块交换", total, right @ left)
        close("IR58 保持原律", mass @ total, mass)
        close("IR61 平台内根消失", total[15:20], total[20:])
        for kernel in (left, right, total):
            symmetric = weight[:, None] * kernel / weight[None, :]
            positive("IR58 可逆正核", symmetric)
            positive("IR58 核收缩", np.eye(25) - symmetric)
        delta = np.eye(25) - total
        form = 2 * np.eye(25) - left - right - delta @ delta
        positive("IR60 重抽平方差", weight[:, None] * form / weight[None, :])
        g = np.cos(x + wall)
        u = np.arange(5)[:, None]
        v = np.arange(5)[None, :]
        p = pi @ g
        lhs = (single @ g)[u] - (single @ g)[v]
        rhs = ((1-h[u]) * (g[u]-g[v]) + (h[v]-h[u]) * (g[v]-p)
               + (h[u]-h[v]) * (mean @ g - p))
        close("IR62 条件两副本", lhs, rhs)


def exponential_checks():
    """局部乘法差，热核能量恒等式和两个时标的指数代价。"""
    x = np.arange(17)
    lap = np.diff(np.eye(17), axis=0)
    op = lap.T @ lap
    for p in (.4, 1., 2., 5., 9.):
        m = np.exp(-p * x / 16)
        v = np.cos(x + p)
        left = (m * v) @ op @ (m * v) - (m*m*v) @ op @ v
        right = np.sum(np.diff(m)**2 * v[:-1] * v[1:])
        close("IR68 指数乘法恒等式", left, right)
        check("IR68 相邻平方差", np.diff(m)**2 <= 2*(p/16)**2*m[1:]*m[:-1])
    for j in range(4, 42):
        beta = 2.**(4*j)
        for ell in 2.**np.arange(j+1):
            q = beta**.25
            t = (ell/q)**2
            close("IR64 小盒幂数", t * ell**4 * q**2, ell**6)
            check("IR63 球帽体积", (ell/q)**2 * (1 + np.log(q/ell)) <= 1.00001)
        for T in (beta, beta**1.25, beta**1.5 / np.log(beta), beta**1.5):
            a = .01
            p = a * beta**1.5 / T
            close("IR69 后段指数", p*p*T / (beta*q*q), a*p)
            check("IR69 首段指数", p*p*p/beta <= a*a*p*1.00001)
        T = beta**1.25
        A = j/2
        theta = 5*A / beta**.25
        check("IR79 谱阈值", 0 < theta <= 1)
        close("IR79 失配时窗", 3*A - theta*T/beta, -2*A)



def main():
    refresh_checks()
    exponential_checks()
    weighted_derivative()
    su2_scalar()
    nested_variance()
    monotone_forms()
    scales_and_cauchy()
    saddle_iteration()
    hessian_checks()
    mismatch_checks()
    for name, count in counts.items():
        print(f"{name}   {count}")
    print(f"IR 通过 {len(counts)} 组、{sum(counts.values())} 项有限核对。")


if __name__ == "__main__":
    main()
