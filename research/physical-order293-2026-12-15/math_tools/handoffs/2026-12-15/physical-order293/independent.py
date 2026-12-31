"""第 293 轮独立核算。只用有限和、整数和分数，不抽原场。"""
from fractions import Fraction as F
from itertools import product
from math import comb, prod

import numpy as np


def same(x, y):
    assert np.array_equal(x, y)


def order():
    # 从叉乘生成元直接构造，与 T1,T2,T3 的计算分开。
    unit = np.eye(3, dtype=int)
    gen = [2 * np.cross(v, unit).T for v in unit]
    two = sum(np.kron(j, j) for j in gen)
    left, right = np.kron(two, unit), np.kron(unit, two)
    w = left @ right - right @ left
    identity = np.eye(27, dtype=int)
    cycle = identity.reshape(3, 3, 3, 27).transpose(2, 0, 1, 3).reshape(27, 27)
    p3 = 2 * identity - cycle - cycle.T
    same(w.T, -w)
    same(w.T @ w, 256 * p3)
    same(p3 @ p3, 3 * p3)
    same(w @ cycle, cycle @ w)
    assert np.trace(p3) == 3 * 16
    assert np.sum(w * w) == 16 * 4 * 192
    for j in gen:
        total = (np.kron(np.kron(j, unit), unit)
                 + np.kron(np.kron(unit, j), unit)
                 + np.kron(np.kron(unit, unit), j))
        same(total @ w, w @ total)
    t = np.array([[int(a == b and c == d), int(a == c and b == d),
                   int(a == d and b == c)] for a, b, c, d in product(range(3), repeat=4)])
    same(t.T @ t, 6 * unit + 3)
    fl, fr = t[:, 0] - t[:, 1], t[:, 0] + t[:, 1] - 2 * t[:, 2]
    assert fl @ fl == 12 and fr @ fr == 36 and fl @ fr == 0
    lift = np.kron(w, unit)
    same(lift @ fl, 16 * fr)
    same(lift @ fr, -48 * fl)
    same(np.kron(p3, unit) @ fl, 3 * fl)
    same(np.kron(p3, unit) @ fr, 3 * fr)
    # 先压缩会破坏交换性。
    diag1, diag2 = np.diag([1, 0, 0]), np.diag([0, 1, 0])
    q3 = 3 * unit - 1
    c1, c2 = q3 @ diag1 @ q3, q3 @ diag2 @ q3
    same(diag1 @ diag2, diag2 @ diag1)
    assert np.any(c1 @ c2 != c2 @ c1)
    print("O2 / I1  rank=16  W2=-768P  HS2=12288  loss=192  Gram(f,g)=(12,36,0)")

    # I5 的循环平均取有意不对称的反自伴输入，全程作整数交叉乘。
    z = np.arange(27**2).reshape(27, 27) % 11
    d = z - z.T
    assert np.any(p3 @ d != d @ p3)
    d = (d + cycle @ d @ cycle.T + cycle.T @ d @ cycle).astype(object)
    same(p3 @ d, d @ p3)
    q = 1024
    g = d.T @ d
    mid = 2 * q**2 * identity.astype(object) - g
    plus, minus = (q * identity + d) @ mid, (q * identity - d) @ mid
    same(plus.T, minus)
    same(plus.T @ plus, 4 * q**6 * identity.astype(object) - 3 * q**2 * g @ g + g @ g @ g)
    same(plus.T @ plus, minus.T @ minus)
    coeff = [F(comb(2 * j, j), 4**j) for j in range(5)]
    square = [sum((coeff[i] * coeff[k-i] for i in range(5) if 0 <= k-i <= 4),
                  F(0)) for k in range(9)]
    residual = [F(int(k == 0)) - (square[k] if k < 9 else 0)
                + (square[k-1] if k else 0) for k in range(10)]
    assert residual[:5] == [0] * 5 and min(residual[5:]) > 0 and sum(residual) == 1
    print("I3 / I5  contraction polynomials exact  residual(t^5..t^9)=",
          ",".join(map(str, residual[5:])))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[(i+1) % 3] * b[(i+2) % 3] - a[(i+2) % 3] * b[(i+1) % 3]
                 for i in range(3))


def conjugate(x):
    return x[:1] + tuple(-y for y in x[1:])


def multiply(a, b):
    return (a[0] * b[0] - dot(a[1:], b[1:]),) + tuple(
        a[0]*y + b[0]*x + z for x, y, z in zip(a[1:], b[1:], cross(a[1:], b[1:])))


def word(*xs):
    out = (1, 0, 0, 0)
    for x in xs:
        out = multiply(out, x)
    return out


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def same_field():
    # 各四元数均为分母三的整数分子。
    nodes = [(1, 2, 2, 0), (2, -2, 0, 1), (2, 0, 1, -2), (0, -1, 2, 2),
             (0, 2, -2, 1), (2, 2, 0, 1), (1, 0, 2, -2), (3, 0, 0, 0)]
    tests = 0
    examples = []
    for x, y, z in product(nodes, repeat=3):
        yp, ym = word(x, conjugate(y), z), word(z, conjugate(y), x)
        a, b = word(x, conjugate(y)), word(z, conjugate(y))
        u = cross(a[1:], b[1:])
        loss = F(dot(u, u), 3**8)
        closed = word(a, b, conjugate(a), conjugate(b))
        assert loss == (1 - F(closed[0], 3**8)) / 2
        assert 1 - loss == F(dot(plus(yp, ym), plus(yp, ym)), 4 * 3**6)
        if 0 < loss < 1 and len(examples) < 8 and all(loss != w[2] for w in examples):
            examples.append((yp, ym, loss))
        tests += 1
    k = len(examples)
    assert k == 8
    total = (0, 0, 0, 0)
    for choices in product((0, 1), repeat=k):
        total = plus(total, word(*(row[j] for j, row in zip(choices, examples))))
    assert F(dot(total, total), (2 * 3**3)**(2*k)) == prod(1 - v[2] for v in examples)
    print(f"S1 / S2  triples={tests}  full words={2**k}  exact")
    # 每个坐标是 {-sqrt(3),0,sqrt(3)} 的一次抽取，约去根号后用整数矩。
    weights = {-1: 1, 0: 4, 1: 1}
    moment = 0
    for v in product((-1, 0, 1), repeat=6):
        u = cross(tuple(2*x for x in v[:3]), tuple(x+3*y for x, y in zip(v[:3], v[3:])))
        moment += prod(weights[x] for x in v) * 9 * dot(u, u)
    assert F(moment, 6**6) == 6 * (4 * 10 - 2**2)
    print("S9  fourth moment=", F(moment, 6**6), "  covariance determinant=36")


def finite_torus():
    # 四周期格点的离散 Fourier 和，零模置零。只核方向和有限归一。
    q = (0, 2, 4, 2)
    gam = [F(0) for _ in range(4)]
    for x, y, z, w in product(range(4), repeat=4):
        denom = q[x]+q[y]+q[z]+q[w]
        if denom:
            for r in range(4):
                gam[r] += F((q[x]+q[y]) * (1, 0, -1, 0)[r*y % 4], 4**4 * denom)
    assert gam[0] == F(4**4-1, 2 * 4**4)
    assert sum(gam) == F(4**3-1, 3 * 4**3)
    for h, h1 in ((1, 1), (1, 2), (2, 1)):
        a, b = range(-h, 0), range(h1)
        def pair(s, t):
            return sum(gam[(i-j) % 4] for i in s for j in t)
        v, w, mixed = pair(a,a), pair(b,b), -pair(a,b)
        assert (v - F(h,8)) * (w - F(h1,8)) >= mixed**2
        assert (h-v) * (h1-w) >= mixed**2
    print("S6 / S7  torus=4^4  gamma0=", gam[0], "sum=", sum(gam), "zero mode excluded")


def transfer():
    # T 有一个负特征值。自伴插入核来自不对易的二维实矩阵。
    n = 10
    t = np.array([[2, 3], [3, 1]], dtype=object)
    m = np.array([[[[1,2],[2,-1]], [[2,1],[-1,1]]],
                  [[[2,-1],[1,1]], [[0,1],[1,2]]]], dtype=object)
    den = 4
    assert np.any(m[0,0] @ m[0,1] != m[0,1] @ m[0,0])
    kernel = np.zeros((8,8), dtype=object)
    for i, j in product(range(2), repeat=2):
        same(m[i,j], m[j,i].T)
        assert (m[i,j]**2).sum() < den**2
        kernel[4*i:4*i+4, 4*j:4*j+4] = t[i,j] * np.kron(m[i,j],m[i,j])
    same(kernel, kernel.T)
    omega = np.kron(np.eye(2,dtype=object), np.array([[1],[0],[0],[1]],dtype=object))
    exact = [0] * (n+1)
    for seq in product(range(2), repeat=n):
        pairs = list(zip(seq, seq[1:] + seq[:1]))
        weight = prod(t[i,j] for i,j in pairs)
        x = np.eye(2, dtype=object)
        exact[0] += 2 * weight
        for k,ij in enumerate(pairs,1):
            x = x @ m[ij]
            exact[k] += weight * (x*x).sum()
    for k in range(n+1):
        assert exact[k] == np.trace(omega.T @ np.linalg.matrix_power(kernel,k)
                                    @ omega @ np.linalg.matrix_power(t,n-k))
    v = [F(z, exact[0] * den**(2*k)) for k,z in enumerate(exact)]
    assert all(v[i] >= v[i+1] for i in range(n))
    assert all(v[i] - 2*v[i+1] + v[i+2] >= 0 for i in range(n-1))
    assert all(v[i] * v[i+4] >= v[i+2]**2 for i in range(0,n-3,2))
    print(f"L11 / single-step convexity  period={n}  exact paths={2**n}  moments={n+1}")


def kernel_check():
    # S9, L7, L13 及其单步增量幂次。
    assert -F(1,8)+4*F(1,64) == -F(1,16)
    assert 1 - F(19,16) + 8*F(1,64) == -F(1,16)
    assert 3*F(1,4)+2+3*(F(1,16)+F(1-12,2)) == -12-F(25,16)
    assert 2*F(1,4)+4+F(1,16)+F(1-12,2) == -F(15,16)
    assert 4+1+2*F(3,4)-12 == -F(11,2)
    # 对偶阶勒让德多项式逐项精确积分。常数项已由 1-P_l 消去。
    for l in range(2, 42, 2):
        value = sum(F((-1)**(k+1) * comb(l,k)*comb(l+k,k)*2, 2*k-1)
                    for k in range(1,l+1)) - 2
        assert value == 4*l-2
    print("R5  exact even eigenvalues l=2,4,...,40  power budgets passed")


if __name__ == "__main__":
    order()
    same_field()
    finite_torus()
    transfer()
    kernel_check()
