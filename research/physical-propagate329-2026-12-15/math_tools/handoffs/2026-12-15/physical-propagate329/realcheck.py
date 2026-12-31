"""固定层实迹证明的有限代数复算。仅依赖标准库，不写文件。"""
from collections import Counter
from fractions import Fraction as F
from math import comb, gcd


counts = Counter()


def check(group, condition):
    if not condition:
        raise AssertionError((group, counts[group] + 1))
    counts[group] += 1


def add(a, b, factor=1):
    p = list(a) + [0] * max(0, len(b) - len(a))
    for i, z in enumerate(b):
        p[i] += factor * z
    return p


def value(p, x):
    s = 0
    for z in reversed(p):
        s = s*x + z
    return s


def extrapolation():
    # T_j(2x-1) 的幂基。P 在 [0,1] 上压住 x^D，在额外表 x>1 上非负。
    polys = [[1], [-1, 2]]
    for _ in range(2, 25):
        p = polys[-1]
        polys.append(add(add([-2*z for z in p], [0]+p, 4), polys[-2], -1))
    for d in range(1, 25):
        numer = [comb(2*d, d+j)*(1 if j == 0 else 2) for j in range(d+1)]
        scale = 4**d
        p = [0]
        tail = scale
        for k, w in enumerate(numer):
            p = add(p, polys[k], w)
            tail -= w
            upper = add(p, [tail])
            check("系数预算", sum(map(abs, upper)) <= scale*7**k)
            for x in (F(0), F(1, 13), F(2, 3), F(99, 100), F(1), F(7, 6)):
                z = value(upper, x)
                check("非负截断", z >= 0 and
                      (x > 1 or 0 <= z-scale*x**d <= 2*tail))
        check("整系数恒等式", p == [0]*d + [scale] and tail == 0)


def real_trace():
    for n in range(1, 31):
        # F(t,s)=2+3 exp(-ts)，在 exp(-s^2)=2^-n 处。
        z = [F(1)]*2 + [F(1, 2**n)]*3
        p1, p2, p3 = (sum(x**j for x in z) for j in (1, 2, 3))
        check("对角分簇", p1-2*p2+p3 == sum(x*(1-x)**2 for x in z)
              and sum(x >= F(1, 2) for x in z) == (2 if n > 1 else 5))
    for a in range(-12, 13):
        for b in range(13):
            def q(t):
                return a*t+b*t*t
            check("正组合", q(2) == q(1)+F(q(3), 3)
                  and q(1) == F(q(2), 6)+F(4, 3)*q(F(1, 2)))
            if q(F(1, 2)) >= 0:
                for j in range(8, 17):
                    check("防抵消", F(abs(a)+b, 3) <= q(F(j, 8)) <= 4*(abs(a)+b))
    for q in range(2, 90):
        for p in range(1, q):
            d = q // gcd(p, q)
            for theta in (F(1, 12), F(1, 6), F(1, 4)):
                n = theta/q
                check("余类换轴", 2*n <= d*n <= 1 and 2*n <= F(1, d) <= 1)


if __name__ == "__main__":
    extrapolation()
    real_trace()
    print(dict(counts), "总计", sum(counts.values()))
