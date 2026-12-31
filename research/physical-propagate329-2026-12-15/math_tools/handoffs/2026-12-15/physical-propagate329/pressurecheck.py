"""Pressure、Rigidity、Mass 三篇的标准库有限复算，运行时不写文件。"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, factorial, gcd, prod
from pathlib import Path
import re

counts = Counter()


def check(group, condition):
    if not condition:
        raise AssertionError(f"{group} 第 {counts[group] + 1} 组失败")
    counts[group] += 1


def add(a, b):
    c = [Q(0)] * max(len(a), len(b))
    for v in (a, b):
        for i, z in enumerate(v):
            c[i] += z
    return c


def mul(a, b):
    c = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def poly(xs, monic=True):
    p = [Q(1)]
    for x in xs:
        p = mul(p, [-x, Q(1)] if monic else [Q(1), -x])
    return p


def value(p, x):
    y = Q(0)
    for coef in reversed(p):
        y = y*x + coef
    return y


def interpolate(points, f):
    p, basis = [Q(0)], [Q(1)]
    for x in dict.fromkeys(points):
        div = (f(x) - value(p, x)) / value(basis, x)
        p = add(p, [div*z for z in basis])
        basis = mul(basis, [-x, Q(1)])
    return p


def norm1(p):
    return sum(map(abs, p))


def arithmetic_geometry():
    for k in range(1, 12):
        for s, a in product(range(100, 201), (100, 137)):
            X, S = Q(a), Q(a*s, 100)
            h = X / (16*k)
            ell = -(-(S - 3*X/4) // h)
            r0 = S - ell*h
            check("外推网格", X/2 <= r0 and r0+(2*k-1)*h <= X
                  and ell >= 2*k-1 and r0+ell*h == S and ell <= 20*k+1)
    for d in range(1, 35):
        for p in range(1, d+1):
            if gcd(p, d) != 1:
                continue
            l = pow(p, -1, d)
            a = (1-l*p)//d
            for y, t, psi, j in product((Q(5), Q(13, 3)), (Q(2, 3), Q(7, 4)),
                                        (Q(0), Q(7, 5)), (0, 1)):
                # 坐标依次为原时间、长向、一个横向，另一个横向完全相同。
                E = (t, y*p/d, (psi+j)*p/d)
                F = (Q(0), y, psi)
                A = tuple(l*x+a*z for x, z in zip(E, F))
                V = tuple(d*x-p*z for x, z in zip(E, F))
                check("整换基", a*d+l*p == 1 and V == (d*t, 0, p*j)
                      and A == (l*t, y/d, (psi+l*p*j)/d)
                      and y*t == y/d * (d*t))


def interpolation():
    grid = [Q(0), Q(1, 3), Q(1, 3)+Q(1, 10**16), Q(5, 7), Q(1)]
    for m in range(1, 6):
        for xs in combinations_with_replacement(grid, m):
            signs = [Q((-2)**j, j+1) for j in range(m)]
            for ell in (m, 2*m+3, 5*m):
                p = interpolate(xs, lambda x: x**ell)
                a = sum(c*x**ell for c, x in zip(signs, xs))
                b = sum(z*sum(c*x**j for c, x in zip(signs, xs))
                        for j, z in enumerate(p))
                check("无间距外推", a == b and
                      norm1(p) <= sum(2**j*comb(ell, j) for j in range(m)))
    grid = [Q(1, 2), Q(1, 2)+Q(1, 10**14), Q(3, 4), Q(1), Q(7, 6)]
    for k in range(1, 4):
        for xs in combinations_with_replacement(grid, 2*k+1):
            for n, a in ((18, 0), (18, 2), (19, 1)):
                j = (n-a)//2
                p = interpolate(xs, lambda z: z**(-j))
                pp = mul(p, p)
                lhs = sum(z*sum(x**(n+r) for x in xs) for r, z in enumerate(pp))
                # 差商上端由 j 阶逆幂在节点最小值处的各阶导数得到。
                bound = sum(comb(j+r-1, r)*min(xs)**(-j-r)*(1+max(xs))**r
                            for r in range(2*k+1))
                check("逆幂平方插值", lhs == sum(x**a for x in xs)
                      and norm1(p) <= bound and len(pp) <= 4*k+1)
    for k in range(1, 5):
        for xs in combinations_with_replacement(grid, k):
            p = poly(xs)
            pp = mul(p, p)
            for x in (Q(1), Q(5, 4)):
                direct = prod((x-a)**2 for a in xs)
                check("平方消去", value(pp, x) == direct and
                      all(value(pp, a) == 0 for a in xs))


def coefficient_identities():
    for k in range(1, 5):
        for raw in combinations_with_replacement([Q(0), Q(1, 3), Q(2, 3), Q(1)], k+2):
            xs = [Q(11, 10), *reversed(raw)]
            coeffs = poly(xs, False)
            tail = poly(xs[1:], False)
            e = [(-1)**i*c for i, c in enumerate(coeffs)]
            powers = [sum(x**j for x in xs) for j in range(k+2)]
            via_newton = [Q(1)]
            for j in range(1, k+2):
                via_newton.append(sum((-1)**(h+1)*powers[h]*via_newton[j-h]
                                      for h in range(1, j+1))/j)
            left = sum(coeffs[j]*xs[0]**(k-j) for j in range(k+1))
            check("短端截断", left == tail[k] and xs[0]*abs(tail[k]) <= e[k+1]
                  and e[:k+2] == via_newton
                  and sum(xs[k:])**(k+1) <= factorial(k+1)*e[k+1])
    for n in (10, 20, 50, 100, 101, 500):
        # X=n²，R2 的首尾修正和 (13) 的无量纲余项。
        for a, b, endpoint in product(range(8, 17), range(8, 17),
                                       (Q(-1, n*n), Q(0), Q(1, 2), Q(1))):
            if a > b:
                continue
            y, s, tau, c = Q(a*n*n, 8), Q(b*n*n, 8), Q(n), Q(1, n)
            middle = endpoint / 2 + Q(1, n*n)
            bound = (y-tau)/(s/2-tau)*(middle+c)-c
            check("R2 接续", bound <= endpoint+Q(10, n))
    # 在连续下降的 K+1 个门槛点，任何 K 种编号必重复。
    for k in range(1, 5):
        for labels in product(range(k), repeat=k+1):
            check("角色穿越", any(labels[i] == labels[j] and 2*(j-i) > 1
                                  for j in range(k+1) for i in range(j)))


def determinant(a):
    a = [list(row) for row in a]
    d = Q(1)
    for k in range(len(a)):
        pivot = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot is None:
            return Q(0)
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            d = -d
        val = a[k][k]
        d *= val
        for i in range(k+1, len(a)):
            f = a[i][k]/val
            for j in range(k, len(a)):
                a[i][j] -= f*a[k][j]
    return d


def complex_controls():
    # 有理数域上乘法算子的行列式等于在所有 q 次单位根处的乘积。
    for m in range(5):
        for xs in combinations_with_replacement([Q(0), Q(1, 2), Q(4, 5), Q(5, 4)], m):
            for p, q in product((1, 2, 4), range(1, 9)):
                coeffs = poly([x**p for x in xs], False)
                a = [[Q(0)] * q for _ in range(q)]
                for j, col in product(range(len(coeffs)), range(q)):
                    a[(col+j) % q][col] += coeffs[j]
                check("删精确支后乘积", determinant(a) == prod(1-x**(p*q) for x in xs))
    for k, r in product(range(101), range(101)):
        # |v|=8，x=Re v>=0。log|(v+t)/(v-t)| <= 2 t x / |v-t|²。
        x, t = Q(8*k, 100), Q(100+r, 100)
        check("谐屏障", 2*t*x/(64-2*t*x+t*t) <= x/9 <= x/4)
    for n in range(1, 100):
        # 对 0<=v<=1/2 积分用 log((1+r)/(1-r))>=2r 和 1/t 在 3/2 的切线。
        t = 1+Q(n, 100)
        check("裂口下端", Q(1, t) >= Q(2, 3)-Q(4, 9)*(t-Q(3, 2))
              and Q(4, 3)-Q(1, 4) >= 1)
    for a, t in product((1, 2, 5, 13), range(1, 300)):
        def n(y):
            z = 1
            while z < a or 2+y > 2**z:
                z *= 2
            return z
        y = t//100+1
        check("二幂整除", n(y) % n(Q(t, 100)) == 0)


def two_cluster():
    # 把 W 缩放为一。若短端一半处的二阶式只允许小负余项，
    # 则在 [1,2] 上有固定正下端。
    for a, b in product(range(-15, 16), range(16)):
        if a == b == 0:
            continue
        w = abs(a) + b
        if Q(a, 2) + Q(b, 4) < -Q(w, 100):
            continue
        for x in (Q(n, 24) for n in range(24, 49)):
            check("余迹正性", Q(w, 4) <= a*x+b*x*x <= 4*w)
    for n in range(4, 25):
        v = Q(1, n)
        for m in (Q(1, 10), Q(2), Q(15), Q(n)):
            # (39) 的两个对数端点，比较宽度。
            s, err = Q(n), Q(3)
            d = m*s
            width = (d+err)/(s-v) - (d-err)/s
            check("振幅估计", width == (m*v + 2*err - err*v/s)/(s-v)
                  and width <= (2*m*v + 4*err)/s)
    for q in range(2, 126):
        S, theta = Q(1), Q(1, 5)
        t = theta*S/q
        for p in range(1, q):
            d = q//gcd(p, q)
            x, y = S/d, d*t
            check("纵余类几何", 2*t <= x <= S and 2*t <= y <= S
                  and x*y == S*t)
        # 仅零频额外贡献 Q，反演到每个余类都是 Q/q。
        # 用有限角色正交性的整数形式检查公共值 J 的消去。
        j, excess = Q(11), Q(5, 7)
        for r in range(q):
            total = j + excess + (q-1 if not r else -1)*j
            check("余类反演", total/q - (j if not r else 0) == excess/q)


def local_docs():
    base = Path(__file__).resolve().parent
    tags = []
    for name in ("Pressure.md", "Rigidity.md", "Mass.md", "README.md"):
        body = (base/name).read_text()
        tags.extend(map(int, re.findall(r"\\tag\{(\d+)\}", body)))
        for target in re.findall(r"\]\(([^)]+\.md)\)", body):
            check("本地链接", (base/target).is_file())
        for a, b in ((r"\(", r"\)"), (r"\[", r"\]"), ("{", "}")):
            check("公式成对", body.count(a) == body.count(b))
    check("编号连续", tags == list(range(1, 42)))
    pressure = (base/"Pressure.md").read_text()
    check("整窗编号", all((r"\tag{2"+letter+"}") in pressure for letter in "ab"))


if __name__ == "__main__":
    arithmetic_geometry()
    interpolation()
    coefficient_identities()
    complex_controls()
    two_cluster()
    local_docs()
    print("、".join(f"{label} {n}" for label, n in counts.items()))
    print("总计", sum(counts.values()))
