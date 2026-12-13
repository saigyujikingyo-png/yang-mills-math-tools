"""第 92 轮两素数论证的局部代数复核。只用标准库和整数、有理数。"""

from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, comb, factorial
from pathlib import Path
import json
import re


def differences():
    tests = 0
    for k in range(1, 17):
        coeff = {l: (-1 if l % 2 else 1) * comb(2 * k, k + l)
                 for l in range(-k, k + 1)}
        # 比较 Laurent 多项式 (2-X-X^{-1})^k
        ans = {0: 1}
        for _ in range(k):
            ans = {j: 2 * ans.get(j, 0) - ans.get(j - 1, 0) - ans.get(j + 1, 0)
                   for j in range(min(ans) - 1, max(ans) + 2)}
        assert coeff == ans
        for a in range(2 * k + 1):
            moment = sum(c * l**a for l, c in coeff.items())
            assert moment == (0 if a < 2 * k else (-1)**k * factorial(2 * k))
            tests += 1
        for j in range(k):
            for a in range(2 * k - 2 * j):
                assert sum(l**(a + 2 * j) * c for l, c in coeff.items()) == 0
                tests += 1
        assert 2**k * factorial(2 * k) * 2**(11 * k) <= (128 * k)**(2 * k)
    # k=2 时 n=q²−1 的两个非零频率。第二项不能与第一项同时整除。
    for q in range(4, 1001):
        n = q**2 - 1
        assert n % (q**2 - 1) == 0
        assert 2 * n % (q**2 - 4) == 6
    for a in range(8, 1025):
        lam = F(a, 32)
        j = ceil(2 * lam)
        delta = F(1, 8)
        h = 1 - (lam - delta) / j
        assert F(1, 2) <= h < 1
        assert lam - 1 - j + h * j == delta - 1
        assert lam - 1 - j + (h - delta / (2 * j)) * j == delta / 2 - 1
        tests += 1
    return tests


def determinants(rows):
    total = 0
    for order in permutations(range(len(rows))):
        sign = sum(i > j for a, i in enumerate(order) for j in order[a + 1:])
        term = (-1)**sign
        for i, j in enumerate(order):
            term *= rows[i][j]
        total += term
    return total


def periods():
    tests = 0
    for p, q in [(3, 7), (5, 13), (7, 19), (11, 11), (13, 23)]:
        for d in range(1, p):
            r = pow(d, -1, p)
            k = (d * r - 1) // p
            for b, c in product(range(p), repeat=2):
                # 行为真实周期，列序为 t,x,y,z
                old = [[F(1, q), F(b, p), F(c, p), F(d, p)],
                       [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
                transform = [[r, 0, 0, -k], [0, 1, 0, 0],
                             [0, 0, 1, 0], [p, -b, -c, -d]]
                new = [[sum(transform[i][z] * old[z][j] for z in range(4))
                        for j in range(4)] for i in range(4)]
                assert abs(determinants(transform)) == 1
                assert new[0] == [F(r, q), F(r * b, p), F(r * c, p), F(1, p)]
                assert new[3] == [F(p, q), 0, 0, 0]
                assert abs(determinants(new)) == determinants(old) == F(1, q)
                tests += 1
    return tests


# 以循环系数表计算 Z[ζ_p]。判断相等时只扣除一份常数向量。
def plus(x, y):
    return [a + b for a, b in zip(x, y)]


def scale(a, x):
    return [a * y for y in x]


def rot(x, r):
    p = len(x)
    return [x[(j - r) % p] for j in range(p)]


def multiply(x, y):
    p = len(x)
    return [sum(a * y[(j - i) % p] for i, a in enumerate(x)) for j in range(p)]


def equal(x, y):
    return len({a - b for a, b in zip(x, y)}) == 1


def total(items, p):
    out = [0] * p
    for item in items:
        out = plus(out, item)
    return out


def energy(row, p):
    # p 倍扣掉行平均的平方和，实值性在构造时检查
    mass = total(row, p)
    return plus(scale(p, total((multiply(x, x) for x in row), p)),
                scale(-1, multiply(mass, mass)))


def row_models():
    tests = 0
    for p in (3, 5, 7, 11, 13):
        e0 = [1] + [0] * (p - 1)
        for shift in range(3):
            def h(a, z):
                if z not in (0, 1, p - 1):
                    return 0
                return 1 + ((min(a, p - a)**2 + shift + 2 * (z != 0)) % 7)

            # 一条非零横向直线。先给窄表，再反解另一表的非零行频。
            wrows = {}
            hrows = {}
            drows = {}
            for a in range(1, p):
                wrows[a] = []
                hrows[a] = []
                drows[a] = []
                for z in range(p):
                    w = scale(40 * p + a * a, e0)
                    for d in range(1, p):
                        r = pow(d, -1, p)
                        for u in (0, 1, p - 1):
                            w[(r * u - z * d) % p] += h(d * a % p, u)
                    small = scale(p * h(a, z), e0)
                    diff = plus(w, scale(-1, small))
                    assert diff == [diff[-i % p] for i in range(p)]
                    assert diff[0] >= sum(abs(s) for s in diff[1:])
                    wrows[a].append(w)
                    hrows[a].append(small)
                    drows[a].append(diff)
            for a in range(1, p):
                for d in range(1, p):
                    r = pow(d, -1, p)
                    left = total((rot(v, d * z) for z, v in enumerate(wrows[a])), p)
                    right = total((rot(v, r * z) for z, v in enumerate(hrows[a * d % p])), p)
                    assert equal(left, right)
                    tests += 1
            def square(rows):
                return total((energy(row, p) for row in rows.values()), p)

            assert equal(square(wrows), square(hrows))
            cross = [0] * p
            for a in range(1, p):
                dr, hr = drows[a], hrows[a]
                crude = multiply(total(dr, p), total(hr, p))
                inner = total((multiply(x, y) for x, y in zip(dr, hr)), p)
                cross = plus(cross, plus(scale(2, crude), scale(-2 * p, inner)))
            assert equal(square(drows), cross)
    return tests


def projections():
    tests = 0
    for p in (3, 5, 7, 11):
        pts = list(product(range(p), repeat=3))
        for b in range(12):
            w = {v: (1 + sum((j + 3) * x**2 for j, x in enumerate(v)) + b) % 17
                 if (v[0] + 3 * v[1] + 5 * v[2] + b) % 6 == 0 else 0 for v in pts}
            f = [{} for _ in range(3)]
            for v, weight in w.items():
                for j in range(3):
                    key = v[:j] + v[j + 1:]
                    f[j][key] = f[j].get(key, 0) + weight
            s = [v for v in pts if w[v] != 0]
            norm = sum(x * x for x in w.values())
            masses = [sum(x * x for x in fj.values()) for fj in f]
            assert all(x <= p * norm for x in masses)
            lhs = sum(min(f[0][y, z], f[1][x, z], f[2][x, y])**2
                      for x, y, z in s)
            middle = sum(f[0][y, z] * f[1][x, z] * f[2][x, y] for x, y, z in pts)
            assert lhs**3 <= len(s) * middle**2
            assert middle**2 <= masses[0] * masses[1] * masses[2]
            assert lhs**3 <= len(s) * (p * norm)**3
            tests += 1
    return tests


def shears():
    tests = 0
    for p in (3, 5, 7, 11):
        pts = list(product(range(p), repeat=3))
        e0 = [1] + [0] * (p - 1)
        # 三类整权的和。每类满足所有三个同盒模逆式。
        w = {v: int(all(v)) + 2 * sum(a == 0 and b == 0 for a, b in
             [(v[0], v[1]), (v[0], v[2]), (v[1], v[2])])
             + (p - 1)**2 * int(not any(v)) for v in pts}
        for j, k in permutations(range(3), 2):
            def change(v, x):
                return v[:j] + (x % p,) + v[j + 1:]

            for a in range(1, 7):
                left, right = 0, [0] * p
                for v in pts:
                    z = a * v[k]
                    left += (w[change(v, v[j] + z)] - w[v])**2
                    diff = p * w[v] - sum(w[change(v, b)] for b in range(p))
                    kernel = plus(scale(2, e0), scale(-1, plus(rot(e0, z), rot(e0, -z))))
                    right = plus(right, scale(diff**2, kernel))
                # 不补上零频时，末步仍是等式。
                assert equal(scale(p**2 * left, e0), right)
                tests += 1
    for r, q in [(1, 41), (2, 79), (4, 157), (7, 269)]:
        for k in range(3):
            d = [v for v in product(range(-r, r + 1), repeat=3)
                 if any(v) and max(range(3), key=lambda j: abs(v[j])) == k]
            for j in range(3):
                if j == k:
                    continue
                images = {tuple((x + h * v[k] * (t == j)) % q for t, x in enumerate(v))
                          for v in d for h in range(3, 19, 3)}
                assert len(images) == 6 * len(d)
                tests += 1
    return tests


def constants():
    small = 48
    entropy = 200
    wide = 2
    beta = small - 1 - wide
    volume = F(entropy - 3 * small, 3)
    loss = min(volume, F(beta, 2), 30)
    assert loss > 18
    assert 18 - 3 * wide - 3 * (1 + 1) == 6
    assert 3 * 512 < 3000
    assert 10**5 - 3 * 10**4 > 3000
    assert 11 * 10**4 > 2 * 3000
    assert 6 * F(1, 2)**2 > 1
    return beta, volume, loss


def rectangular():
    tests = 0
    for m in (101, 257, 1601, 10007):
        for p in (3, 5, 7):
            for ratio in (F(3, 4), F(1), F(11, 7), F(9, 4)):
                for u in (3, 4, 8):
                    tau = F(1, m)
                    Y = p * u * tau
                    assert tau < Y < ratio
                    lam = (Y - tau) / (ratio - tau)
                    lhs = m * ratio * lam / p
                    rhs = u - (ratio - Y) / (p * (ratio - tau))
                    assert lhs == rhs
                    assert 0 < u - lhs < F(2, p)
                    tests += 1
    assert F(198, 450) < F(1, 2)
    assert 196 + 30 < 450
    assert 63 == 3 * 14 + 21
    assert F(13, 2) > 6
    return tests


def short_kernels():
    # 检验 (26) 的有限循环群版本。只取独立的短支撑自相关卷积。
    tests = 0
    for q, modulus in ((3, 240), (5, 600), (7, 1260)):
        for r in (1, 2, 3, 5):
            b = 3
            autocor = {u: b + 1 - abs(u) for u in range(-b, b + 1)}
            result = {0: 1}
            for _ in range(r):
                new = {}
                for x, a in result.items():
                    for y, c in autocor.items():
                        z = (x + y) % modulus
                        new[z] = new.get(z, 0) + a * c
                result = new
            assert sum(result.values()) == (b + 1)**(2 * r)
            assert all(min(j, modulus - j) <= r * b for j in result)
            for p in range(2, q + 1):
                assert modulus % p == 0
                for h in range(1, p):
                    assert not result.get(h * modulus // p)
                    tests += 1
    return tests


def links():
    base = Path(__file__).resolve().parent
    count = 0
    for page in base.glob("*.md"):
        text = page.read_text()
        assert "；" not in text and "：" not in text
        for url in re.findall(r"\]\(([^)\s]+)\)", text):
            if "://" not in url:
                assert (page.parent / url.split("#", 1)[0]).is_file(), (page.name, url)
                count += 1
    card = json.loads((base / "card.json").read_text())
    declared = {Path(p).name for p in card["notes"] + card["code"]}
    expected = {p.name for p in base.glob("*.md")} | {"check.py"}
    assert declared == expected
    return count


if __name__ == "__main__":
    print("中心差分和振荡参数", differences())
    print("真实周期格", periods())
    print("非零行频、平方和与交叉项", row_models())
    print("三方向投影", projections())
    print("剪切范数与互不相交的像", shears())
    print("窄支撑指数、体积指数与较小余量", *constants())
    print("长方形压缩与比例", rectangular())
    print("短核在非零有理角处的消失", short_kernels())
    print("相对链接", links())
