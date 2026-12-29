"""第 277 轮。标准库、离线、无文件输出。精确路径代数与高精度正半群反查。"""

from decimal import Decimal as D, localcontext, ROUND_CEILING
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re


def matrix(n, entry):
    return tuple(tuple(entry(i, j) for j in range(n)) for i in range(n))


def multiply(a, b):
    n = len(a)
    return matrix(n, lambda i, j: sum(a[i][l] * b[l][j] for l in range(n)))


def power(a, r):
    assert r >= 1
    if r == 1:
        return a
    half = power(a, r // 2)
    square = multiply(half, half)
    return square if r % 2 == 0 else multiply(a, square)


def subtract(a, b):
    return matrix(len(a), lambda i, j: a[i][j] - b[i][j])


def inner(a, b):
    return sum(x * y for ax, bx in zip(a, b) for x, y in zip(ax, bx))


def norm2(a):
    return inner(a, a)


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def restrict(a, mask, value):
    return matrix(len(a), lambda i, j: a[i][j] if mask[i][j] == value else 0)


def paths(a, k):
    out = []
    for path in product(range(len(a)), repeat=2 * k):
        weight = 1
        for l, i in enumerate(path):
            weight *= a[i][path[(l + 1) % (2 * k)]]
        out.append((path, weight))
    assert sum(w for _, w in out) == trace(power(a, 2 * k))
    return out


def report(labels):
    return labels[0] if all(v == labels[0] for v in labels) else -1


def check_paths():
    # 正整数矩阵对角占优。正式校准为 W_1=A tr(A)/tr(A²)。
    # 同一比较的每项共用校准因子的 2k 次幂，整除后可作整数计数。
    a = ((11, 2, 1), (2, 13, 3), (1, 3, 17))
    a2 = multiply(a, a)
    n = len(a)
    edges = [(i, j) for i in range(n) for j in range(i, n)]
    c = F(trace(a), trace(a2))
    assert trace(a) * c == trace(a2) * c ** 2
    proj = matrix(n, lambda i, j: F(1, n))
    assert multiply(proj, proj) == proj
    rows = 0
    checks = 0
    positive = [0, 0]
    for k in (2, 3, 4):
        loops = paths(a, k)
        for bits in product((0, 1), repeat=len(edges)):
            lookup = dict(zip(edges, bits))
            mask = matrix(n, lambda i, j: lookup[tuple(sorted((i, j)))])
            counts = [[0] * 6 for _ in range(2)]
            for path, weight in loops:
                fine = [mask[i][path[(l + 1) % (2 * k)]]
                        for l, i in enumerate(path)]
                even = [mask[path[l]][path[(l + 2) % (2 * k)]]
                        for l in range(0, 2 * k, 2)]
                jf, je = report(fine), report(even)
                jm = report([even[0]] + fine[2:])
                for i in range(2):
                    flags = (jf == i, je == i,
                             jf == i and even[0] != i,
                             je == i and fine[:2] != [i, i],
                             jm == i and fine[:2] != [i, i],
                             jm == i)
                    for idx, hit in enumerate(flags):
                        counts[i][idx] += weight * hit
            rows += len(loops)
            first, second = F(0), F(0)
            costs = [F(0), F(0)]
            for i in range(2):
                q = restrict(a, mask, i)
                r = restrict(a2, mask, i)
                q2 = multiply(q, q)
                loss = restrict(q2, mask, 1 - i)
                gain = restrict(subtract(r, q2), mask, i)
                assert min(min(row) for row in gain) >= 0
                assert subtract(r, q2) == subtract(gain, loss)
                tail = power(q, 2 * k - 2)
                expected = [
                    trace(power(q, 2 * k)), trace(power(r, k)),
                    inner(loss, tail), inner(gain, power(r, k - 1)),
                    inner(gain, tail), inner(r, tail)
                ]
                assert counts[i] == expected
                positive[0] += int(expected[2] > 0)
                positive[1] += int(expected[3] > 0)
                # B277.7 与 B277.8 的带符号分解。此处不用投影彼此正交。
                qc = matrix(n, lambda u, v: c * q[u][v])
                rc = matrix(n, lambda u, v: c ** 2 * r[u][v])
                eq, er = subtract(qc, proj), subtract(rc, proj)
                x, y = inner(eq, proj), inner(er, proj)
                first += x
                second += y
                costs[0] += norm2(eq)
                costs[1] += norm2(er)
                assert c ** 2 * inner(gain, proj) == (
                    c ** 2 * inner(loss, proj) + y - 2 * x
                    - norm2(multiply(eq, proj)))
                checks += 1
            assert 2 * first == c ** 2 * trace(a2) - 2 - costs[0]
            assert 2 * second == c ** 4 * trace(multiply(a2, a2)) - 2 - costs[1]
    assert min(positive) > 0
    print(f"exact paths {rows}, label identities {checks}, "
          f"positive losses / gains {positive[0]} / {positive[1]}")


def outer(v):
    return matrix(len(v), lambda i, j: v[i] * v[j])


def check_signed_powers():
    # 旋转近秩一投影。核逐点正，但第二根取正、负两种符号。
    f = (F(3, 13), F(4, 13), F(12, 13))
    g = (F(4, 5), F(-3, 5), F(0))
    p = outer(f)
    n = len(f)
    total = 0
    for k in (2, 3, 5, 8):
        t = F(1, 100 * k)
        co, si = (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)
        u = tuple(co * x + si * y for x, y in zip(f, g))
        v = tuple(co * y - si * x for x, y in zip(f, g))
        pu, pv = outer(u), outer(v)
        for sign, other in product((-1, 1), repeat=2):
            rho = 1 + sign * t
            j = matrix(n, lambda a, b: rho * pu[a][b] + other * t * pv[a][b])
            assert min(min(row) for row in j) > 0
            delta2 = norm2(subtract(j, p))
            assert delta2 <= F(1, (8 * k) ** 2)
            linear = inner(p, subtract(j, p))
            for l in range(1, 2 * k + 1):
                jl = power(j, l)
                assert trace(jl) == rho ** l + (other * t) ** l
                approx = matrix(n, lambda a, b: rho ** l * p[a][b])
                assert norm2(subtract(jl, approx)) <= 36 * delta2
                if l >= 2:
                    assert F(1, 2) <= trace(jl) <= 2
                    assert abs(trace(jl) - 1 - l * linear) <= l * l * delta2
                total += 1
    print(f"exact signed powers {total}")


def check_hellinger():
    # 元素为平方数。枚举每个配置，精确核对 B277.11 亲和度的迹公式。
    root = ((7, 4, 2), (4, 6, 3), (2, 3, 5))
    g = (12, 15, 20)
    f = tuple(F(v * v, 481) for v in g)
    assert sum(v * v for v in f) == 1
    j = matrix(3, lambda i, l: root[i][l] ** 2)
    phi = matrix(3, lambda i, l: F(root[i][l] * g[i] * g[l], 481))
    total = 0
    for r in (2, 3, 4, 5):
        aff = F(0)
        for path in product(range(3), repeat=r):
            weight = F(1)
            for l, i in enumerate(path):
                weight *= root[i][path[(l + 1) % r]] * f[i]
            aff += weight
            total += 1
        assert aff == trace(power(phi, r))
        assert aff ** 2 <= trace(power(j, r))
    print(f"exact Hellinger path products {total}")


class Blocks:
    """两种微小势，各 m² 个等大块。只用重数公式及 cosh，不生成大矩阵。"""

    def __init__(self, m, n, beta):
        self.r = D(2 * m * m)
        self.n, self.beta = D(n), beta
        self.N = self.n * self.r
        self.eta = 1 / self.N.sqrt()
        self.c0 = beta + (self.denom(D(1)) / self.denom(D(2))).ln()
        self.c = self.c0 + self.eta
        self.X = self.N * self.denom(D(1)) ** 2 / self.denom(D(2))

    def cosh(self, t):
        v = (t * self.eta).exp()
        return (v + 1 / v) / 2

    def denom(self, t):
        return self.cosh(t) * (1 + ((t * self.beta).exp() - 1) / self.n)

    def f(self, t):
        return self.N * ((self.c0 - self.beta) * t).exp() * self.denom(t)

    def time_data(self, T):
        k = 1 << (int(T).bit_length() - 1)
        s = T / (2 * k)
        assert D("0.5") <= s < 1

        def ab(t):
            h = ((self.c0 - self.beta) * t).exp()
            b = h * ((self.beta * t).exp() - 1) / self.n
            return h + b, b

        a, b = ab(s)
        a2, _ = ab(2 * s)
        weight = self.N * self.cosh(T) / self.f(T)
        even = weight * a2 ** k
        fine = weight * a ** (2 * k)
        both_distinct = weight * (self.n - 1) * b ** (2 * k)
        err = 2 * (even - fine) - both_distinct
        flip = 2 * (even - fine - both_distinct)
        one = weight * a ** (2 * k - 2) * (a2 - a ** 2)
        assert 0 < flip <= err
        for sign in (-1, 1):
            d = abs((sign * s * self.eta).exp() * a - 1)
            d += abs((sign * 2 * s * self.eta).exp() * a2 - 1)
            assert 8 * k * d <= 1
        return k, s, even, err, one, flip, a2

    def rebalance(self, T):
        k, s, even, err, _, _, a2 = self.time_data(T)
        assert even > D("0.5")
        p = (self.eta * T).exp() * a2 ** k / self.f(T)
        count = int(((even - D("0.5")) / p).to_integral_value(rounding=ROUND_CEILING))
        assert 0 < count < self.N / 2
        assert 0 <= D("0.5") - (even - count * p) < 2 / self.X
        return count


def check_peak(m):
    # 离线正半群对照不具备 Wilson 跨轴条件。
    n = 1 << (4 * m)
    with localcontext() as ctx:
        ctx.prec = len(str(2 * n * m * m)) + 82
        ctx.Emin = -999999999
        ref = Blocks(m, n, 1 / D(m))
        den = 1 << int(ref.X).bit_length()
        T = D(int(den * m * ref.X.ln())) / den

        # 使用 beta(v)=2(2-v)/m，v=1+i/den。
        def selected(i):
            return Blocks(m, n, D(2) * (1 - D(i) / den) / m)

        lo, hi = 0, den
        assert selected(lo).f(T) > 2 * selected(lo).X
        assert selected(hi).f(T) < 2 * selected(hi).X
        while hi - lo > 1:
            ix = (lo + hi) // 2
            t = selected(ix)
            if t.f(T) >= 2 * t.X:
                lo = ix
            else:
                hi = ix
        model = min([selected(lo), selected(hi)],
                    key=lambda item: abs(item.f(T) / item.X - 2))
        x = model.X
        L = x.ln()
        assert abs(model.f(D(1)) - x) < D("1e-57")
        assert abs(model.f(D(2)) - x) < D("1e-57")
        assert 0 < model.f(D(3)) - x < 8
        assert abs(model.f(T) / x - 2) * x < 4 * T
        k, s, p, error, one, flip, _ = model.time_data(T)
        disagreement = x * error / (T * s)
        bias = x * (p - D("0.5")) / T ** 2
        merged = x * one / s ** 2
        assert 0 < disagreement < 2
        assert abs(merged - disagreement) < D("1e-10")
        assert abs((flip / error) - 1) < D("1e-10")
        tilt = D(int(den * (T - T ** 3 / ref.X))) / den
        tilt_ratio = (x / model.f(tilt) - D("0.5")) * x / (L * T ** 2)
        assert 0 < tilt_ratio < D(1)
        deleted = model.rebalance(tilt)
        assert D(deleted) < 8 * L * T ** 2
        if m >= 32:
            assert abs(disagreement - 1) < D("0.25")
            assert abs(bias - D("0.25")) < D("0.03")
            assert abs(tilt_ratio - D("0.25")) < D("0.04")
        print(f"m={m:3d} k={k:6d} beta*m={model.beta*m:.6f} "
              f"Xd/(sT)={disagreement:.6f} Xbias/T²={bias:.6f} "
              f"Xmerge/s²={merged:.6f} Xtilt/(LT²)={tilt_ratio:.6f}")


def check_links():
    base = Path(__file__).resolve().parent
    paths = set()
    for source in base.glob("*.md"):
        data = source.read_text(encoding="utf-8")
        for target in re.findall(r"\]\(([^)\s]+)\)", data):
            if target.startswith(("https://","http://")):
                continue
            assert (base / target.split("#")[0]).exists(), target
            paths.add(target)
    print(f"local references {len(paths)}")


def main():
    check_paths()
    check_signed_powers()
    check_hellinger()
    for m in (8, 16, 32, 64, 128):
        check_peak(m)
    check_links()


if __name__ == "__main__":
    main()
