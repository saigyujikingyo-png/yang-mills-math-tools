"""同圈三段代数、对径轮换及小尾正则化。全部按有理数演算。"""
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt, prod


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def inv(a):
    n = len(a)
    b = [list(row) + [F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        p = next(i for i in range(j, n) if b[i][j])
        b[j], b[p] = b[p], b[j]
        b[j] = [v/b[j][j] for v in b[j]]
        for i in range(n):
            if i != j:
                b[i] = [x-b[i][j]*y for x, y in zip(b[i], b[j])]
    return [row[n:] for row in b]


def three_blocks():
    # G 的相邻边权为 3,4。第三点的三个谱投影对角为 8/25,9/25,8/25。
    powers = [F(2)**32, F(1), F(2)**-32]
    z = sum(powers)
    def h(n):
        return (9 + 8*(F(2)**n + F(2)**(-n)))/25
    def read(t):
        return prod(h(y-x) for x, y in zip(t, t[1:]+(32+t[0],)))/z
    def table(b, c):
        return [[read(x+y) for y in c] for x in b]
    u, v, w = [list(product(range(i, i+3), range(i+3, i+6))) for i in (1, 7, 13)]
    dual = inv(table(u, w))
    change = inv(mul(table(v, w), dual))
    # 第 i 张表的第 j 行是左乘 U_i 在 U_j 上的坐标。
    left = [mul(change, mul(table([x+y for y in v], w), dual)) for x in u]
    pairing = [[tr(mul(x, y))/3 for y in left] for x in left]
    coeff = mul([[read(x) for x in u]], inv(pairing))[0]
    state = [[sum(c*a[i][j] for c, a in zip(coeff, left))
              for j in range(9)] for i in range(9)]
    t = state
    for k in range(1, 4):
        assert tr(t)/3 == sum((a/z)**k for a in powers)
        t = mul(t, state)
    print("三段 9 维乘法表，729 个三段值，恢复 3 个迹幂，最小权", min(powers)/z)


def rotations():
    a = [[3, 1, 2], [1, 5, 1], [2, 1, 6]]
    b = mul(a, a)
    z = tr(b)
    count = 0
    for j in range(2, 5):
        b = mul(b, mul(a, a))
        total = F(0)
        for xy in product(range(3), repeat=2*j):
            x, y = xy[:j], xy[j:]
            p = prod(a[i][t] for i, t in zip(x, y))
            q = prod(a[i][t] for i, t in zip(x, y[1:]+y[:1]))
            total += F(2*p**3*q, p*p+q*q)
            count += 1
        assert total/z**j == F(tr(b), z**j)
    print("对径轮换有序样本", count)


def tails():
    hidden = [(F(2, 3), F(1, 3)), (F(2, 3), F(1, 6), F(1, 6))]
    assert [sum(p*p for p in row) for row in hidden] == [F(5, 9), F(1, 2)]
    count = 0
    for row, n, sign, eps in product(hidden+[(F(1),), (F(1)-F(1, 2**40), F(1, 2**40))],
                                      (10**8, 10**48, 10**100), (-1, 1), (0, F(1, 10**10))):
        # 整批体部同权，按重数 n 计算。eps**k 为未放大读数的误差。
        eta = F(3, isqrt(n))
        a = 1 + sign*eta/3
        b = (2-a)/n
        assert abs(1-a) <= eta and n*b*b <= eta**2
        for k in range(2, 7):
            shift = 4*k*(eta+2*eps)
            power = [0, 1+shift]
            for j in range(2, k+1):
                power.append(sum((a*p)**j for p in row)+n*b**j
                             +(-2)**j*sign*eps**k)
            e = [F(1)]
            for j in range(1, k+1):
                e.append(sum((-1)**(i-1)*power[i]*e[j-i] for i in range(1, j+1))/j)
                assert e[j] >= F(2, 3)*shift**j/factorial(j)
            tau = sum(row[k-1:])
            ratio = k*e[k]/e[k-1]
            assert a*tau <= ratio <= k*(a*tau+2*shift)
            if k == 2 and n == 10**100 and eps == 0 and row[-1] == F(1, 2**40):
                assert ratio/k > 2*shift
            count += 1
    print("同首权的两组二次幂和 5/9 和 1/2，小尾双边界", count)


if __name__ == "__main__":
    three_blocks()
    rotations()
    tails()
