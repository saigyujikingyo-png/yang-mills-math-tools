"""第 102 轮两片算法。标准库，有限代数与 SU(2) 小场对照。"""
from fractions import Fraction as F
from itertools import product
from math import comb, prod, sqrt, log
from random import Random


def add(*rows):
    return tuple(map(sum, zip(*rows)))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scale(a, x):
    return tuple(a*v for v in x)


def transpose(a):
    return tuple(zip(*a))


def mm(a, b):
    return tuple(tuple(dot(r, s) for s in transpose(b)) for r in a)


def mat_sub(a, b):
    return tuple(sub(r, s) for r, s in zip(a, b))


def eye(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


def minor(a, i, j):
    return tuple(r[:j]+r[j+1:] for r in a[:i]+a[i+1:])


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * x * det(minor(a, 0, j))
               for j, x in enumerate(a[0]) if x)


def temporal():
    # A_r 递推以第二类 Chebyshev 多项式的整数形式计算。
    rng = Random(102)
    count = 0
    for m in range(2, 28):
        def weights(lam):
            u = [F(0), F(1)]
            for _ in range(1, m):
                u.append((2+lam)*u[-1]-u[-2])
            return [u[m-r]/u[m] for r in range(m+1)]

        mu = weights(F(4))[-2]
        for lam in [F(0), F(3, 2), F(4), F(8), F(12)]:
            a = weights(lam)
            b = a[-2]
            c = [rng.randrange(-20, 21) for _ in range(m+2)]
            # c[0:m+1] 对应 c_0,...,c_m，最后一项 c[-1] 对应 c_{-1}。
            lhs = (2+lam-a[1])*c[0]
            rhs = c[-1]+b*c[m]+sum(
                a[r]*((2+lam)*c[r]-c[r-1]-c[r+1]) for r in range(m))
            assert lhs == rhs
            f, g = int(lam == 8), int(lam == F(3, 2))
            fm, gm = f+mu*g/b, g+b*f/mu
            assert fm*b == mu*gm
            assert 0 <= fm <= 1 and 0 <= gm <= 1
            count += 1
    print(f"时间递推和双带消元 {count} 组有理恒等式")
    # log β = 50，m = floor(log log β)。
    m = int(log(50))
    b = weights(F(8))[-2]
    assert b > F(10**6, 10**10)
    print(f"反向样例 log β = 50，m = {m}，B(8) = {b}，大于一百万倍 ε")


def bands():
    phases = [(F(144-u*u, 144+u*u), F(24*u, 144+u*u))
              for u in (-3, -2, -1, 1, 2, 3)]
    # 在两条 λ 等值面各取六个频点。去掉非零频带值后，按 Vandermonde 计算行列式模方。
    vand2 = prod(dot(sub(p, q), sub(p, q)) for i, p in enumerate(phases)
                 for q in phases[:i])
    assert vand2 > 0
    for lam in (F(3, 2), F(8)):
        d2 = vand2
        for c, s in phases:
            assert c*c+s*s == 1
            c1 = c2 = (3-lam/2-c)/2
            assert -1 < c1 < 1 and 2*(3-c1-c2-c) == lam
            d2 *= 2-2*c2
        assert d2 > 0
        print(f"λ = {lam} 的 6 行子式归一模方 {float(d2):.5g}")

    rng = Random(114)
    for singular in (False, True):
        m = tuple(tuple(rng.randrange(-4, 5) for _ in range(6)) for _ in range(6))
        if singular:
            m = m[:3]+m[:3]
        h = det(m)
        assert (h == 0) == singular
        norm = (1+sum(dot(r, r) for r in m))**6
        xi = F(h*h, norm)
        psi = tuple(tuple(F(h*(-1)**(i+j)*det(minor(m, j, i)), norm)
                          for j in range(3)) for i in range(6))
        assert mm(m, psi) == tuple(scale(xi, row[:3]) for row in eye(6))
    print("6×6 伴随矩阵消元，有效表与奇异表均通过")


def mul(p, q):
    a, b = p[1:], q[1:]
    c = tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))
    return (p[0]*q[0]-dot(a, b),)+add(scale(p[0], b), scale(q[0], a), c)


def inv(p):
    return (p[0],)+scale(-1, p[1:])


def rotate(p, v):
    return mul(mul(p, (0,)+v), inv(p))[1:]


def matrix(p):
    return transpose(tuple(rotate(p, v) for v in eye(3)))


def cayley(w):
    s = dot(w, w)
    return ((1-s)/(1+s),)+scale(2/(1+s), w)


def calibration():
    rng = Random(115)
    for _ in range(32):
        x, y, q, r = [cayley(tuple(F(rng.randint(-7, 7), 5) for _ in range(3)))
                      for __ in range(4)]
        a, b = [tuple(tuple(rng.randrange(-5, 6) for _ in range(3)) for _ in range(3))
                for _ in range(2)]
        X, Y, Q, R = map(matrix, (x, y, q, r))
        tb = mm(mm(X, b), transpose(Y))
        tr = mm(mm(X, R), transpose(Y))
        lhs = mat_sub(mm(a, transpose(Q)), mm(mm(X, mm(b, transpose(R))), transpose(X)))
        rhs1 = mm(mat_sub(a, tb), transpose(Q))
        rhs2 = mm(tb, transpose(mat_sub(Q, tr)))
        assert mat_sub(lhs, rhs1) == rhs2
        p = mul(mul(mul(q, y), inv(r)), inv(x))
        assert mm(mat_sub(Q, tr), transpose(Q)) == mat_sub(eye(3), transpose(matrix(p)))
    print("校正乘积式及电面方向 32 组有理 SO(3) 样例")


def shift(x, i, direction=1):
    return tuple((a+direction*int(j == i)) % 4 for j, a in enumerate(x))


def force_residual():
    # 4³ 空间周期，向前、向后各一张空间片。直接从六个钉算空间边真力。
    rng = Random(116)
    base = {(r, x, i): tuple(rng.uniform(-.25, .25) for _ in range(3))
            for r in (-1, 0, 1) for x in product(range(4), repeat=3) for i in range(3)}
    origin = (0, 0, 0)

    def residual(eps):
        field = {key: cayley(scale(eps, v)) for key, v in base.items()}

        def path(r, x, steps):
            q = (1, 0, 0, 0)
            for axis in steps:
                i = abs(axis)-1
                if axis < 0:
                    x = shift(x, i, -1)
                u = field[r, x, i]
                q = mul(q, u if axis > 0 else inv(u))
                if axis > 0:
                    x = shift(x, i)
            return q

        def curv(r, x):
            return scale(1/eps, path(r, x, (1, 2, -1, -2))[1:])

        def force(x, i):
            magnetic = [path(0, x, (i+1, j, -i-1, -j))[1:]
                        for j in (1, 2, 3, -1, -2, -3) if abs(j) != i+1]
            electric = [mul(field[0, x, i], inv(field[r, x, i]))[1:] for r in (-1, 1)]
            return scale(1/eps, add(*magnetic, *electric))

        x = origin
        lap = (0, 0, 0)
        for i in range(3):
            for d in (1, -1):
                lap = add(lap, sub(curv(0, x),
                                   rotate(path(0, x, (d*(i+1),)), curv(0, shift(x, i, d)))))
        lhs = sub(add(lap, scale(2, curv(0, x))), add(curv(1, x), curv(-1, x)))
        curl = add(force(x, 0), rotate(path(0, x, (1,)), force(shift(x, 0), 1)),
                   scale(-1, rotate(path(0, x, (1, 2, -1)), force(shift(x, 1), 0))),
                   scale(-1, rotate(path(0, x, (1, 2, -1, -2)), force(x, 1))))
        return sub(lhs, curl)

    def norm(v):
        return sqrt(dot(v, v))

    values = []
    for eps in (.01, .005, .0025, .00125):
        plus, minus = residual(eps), residual(-eps)
        values.append((norm(plus)/eps, norm(add(plus, minus))/eps**2))
    for col in transpose(values):
        assert min(col) > 0 and max(col) < 1.1*min(col)
    print("六钉力方程余差除 ε，正负余差之和除 ε²")
    for row in values:
        print(" ".join(f"{v:.7g}" for v in row))


def killed_walk():
    # 一维惰性坐标，非零步各权 1/12，停留权 10/12。
    layer = [1]
    for k in range(96):
        expected = sum(comb(k, l)*10**(k-l)*comb(l, l//2) for l in range(k+1))
        assert sum(layer) == expected
        nxt = [0]*(len(layer)+1)
        for i, count in enumerate(layer):
            nxt[i] += 10*count
            nxt[i+1] += count
            if i:
                nxt[i-1] += count
        layer = nxt
    # 4×5×6 长方盒。用全一初值递推生存概率，同时递推所有出口的列和。
    lengths = (4, 5, 6)
    points = list(product(*(range(n) for n in lengths)))
    mass = dict.fromkeys(points, 1)
    neighbors = {x: [tuple(v+d*(i == j) for i, v in enumerate(x))
                     for j in range(3) for d in (-1, 1)] for x in points}
    exits = [(x, y) for x in points for y in neighbors[x] if y not in mass]
    columns = dict.fromkeys(exits, 0)
    absorption = dict.fromkeys(points, 0)
    half = 0
    for k in range(48):
        half = 12*half+sum(comb(k, l)*10**(k-l)*comb(l, l//2) for l in range(k+1))
        columns = {e: 12*c+mass[e[0]] for e, c in columns.items()}
        den = 12**k
        absorption = {x: 6*absorption[x]+sum(absorption.get(y, den) for y in neighbors[x])
                      for x in points}
        mass = {x: 6*mass[x]+sum(mass.get(y, 0) for y in neighbors[x]) for x in points}
        assert all(absorption[x]+mass[x] == 12*den for x in points)
        assert sum(absorption.values()) == sum(columns.values())
        assert max(columns.values()) <= half
        assert half**2 <= (k+1)*(12*den)**2
    print(f"半线反射 96 步，4×5×6 盒 {len(exits)} 个有向出口的行列和 48 步整数核对")


if __name__ == "__main__":
    temporal()
    bands()
    calibration()
    force_residual()
    killed_walk()
