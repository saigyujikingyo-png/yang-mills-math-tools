#!/usr/bin/env python3
"""第 90 轮有限代数复算。标准库，无网络，无写入。"""
import cmath
import math
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import re


def exact_constants():
    # Machin 公式与交错上下和。全表用分数。
    def atan_sum(n, k):
        return sum(F((-1) ** j, (2 * j + 1) * n ** (2 * j + 1))
                   for j in range(k))

    pi_upper = 16 * atan_sum(5, 9) - 4 * atan_sum(239, 4)
    assert pi_upper < F(355, 113)
    a, edge = F(1, 10000), F(10001, 10000)
    data = [
        (2, F(".99"), F(".999"), F(25), F("4.5"),
         F(".19729075707"), F(".19729075708")),
        (3, F(".333"), F("1.999"), F("2.56"), F("1.099"),
         F(".36405400396"), F(".36405400398")),
    ]
    previous_beta = F(1)
    for d, beta, b, h, r, x_lo, x_hi in data:
        h_line = h - a
        n, j = beta.denominator, beta.numerator
        # x* = (b beta / h')^(n/(n+j))，用有理整数幂夹逼
        assert x_lo**(n+j) < (b * beta / h_line)**n < x_hi**(n+j)
        minimum = h_line * (1 + 1 / beta) * x_lo - b
        budget = r * pi_upper / 2 + a * h_line
        assert minimum - budget > F(5, 1000)
        assert h_line - edge - budget + 1 > F(4, 1000)
        residuals = []
        for z in (F(1, 2), edge):
            angle = (z + F(5, 1000)) / r
            assert 0 < angle < 1
            cos_lower = sum((-1)**i * angle**(2*i) / math.factorial(2*i)
                            for i in range(6))
            # cos 在这里递减。这就是 (41) 末式的严格方向。
            residuals.append(cos_lower - (1 - z / h))
        assert min(residuals) > 0
        assert beta * b > F(3, 5)
        assert 1 + d * beta > (d-1) * previous_beta
        assert (d-1) * (previous_beta-beta) < 2
        previous_beta = beta
        assert d*F(".9999") - (1 + F(d, 10**10)) > b
        assert F(d, 10**5)*beta < F(1, 10000)
        print(f"d={d} exact lower margins, first test "
              f"{float(minimum-budget):.10f}, cosine {float(min(residuals)):.10g}")
    assert F(1, 10**5) * (1 - 3 * previous_beta) == F(1, 10**8)
    assert F(1, 10**8) > F(3, 10**10)
    assert a * 10**5 >= 1
    for j in (1, 2, 3):
        assert 2**29 >= 64 * 2**(11 + 6*(3-j))
        assert 2-j >= j-4
    assert 2**64 // 2**20 // 2**15 == 2**29
    assert 2**56 // 2**3 // (32 * 32**2) > 2**29
    assert 2**11 // 2 > 112 * 4
    # 两个反向对照。只保留二维谱熵，三轴差商不再给 (37)。
    assert F(".333") * (2-1) < F(1, 2)
    # 不用半平面滤子，直接以谱首根作上端不能排除 (37)。
    assert F(".333") * F("1.999") < 1


def check_wider_constants():
    # 对每个 d 检查 (41) 的变化版，也核算 LARGER 与 AUDIT 的开销
    pi_hi, pi_lo = F(355, 113), F(314159, 100000)
    def atan_sum(n, k):
        return sum(F((-1) ** j, (2*j+1) * n**(2*j+1)) for j in range(k))
    assert 16*atan_sum(5, 8) - 4*atan_sum(239, 3) > pi_lo
    a = F(1, 10**5)
    rows = [
        ("SQRT d=2", ".99", ".9399", "25", "4.5", "1.06001", ".19133635314"),
        ("CURVE d=2", ".99", ".959", "25", "4.5", "1.04001", ".19328044775"),
        ("LARGER d=2", ".99", ".986", "25", "4.5", "1.01301", ".19599607493"),
        ("LARGER d=3", ".3333", "1.986", "2.534", "1.09315", "1.01301", ".36538129820"),
        ("AUDIT d=3", ".328", "1.999", "2.48", "1.0743", "1.0001", ".36722926232"),
    ]
    for label, *fields in rows:
        beta, b, h, r, edge, x_lo = map(F, fields)
        n, k, line = beta.denominator, beta.numerator, h-a
        p = b * beta / line
        x_hi = x_lo + F(1, 10**11)
        assert x_lo**(n+k) < p**n < x_hi**(n+k)
        value = (1+1/beta)*line*x_lo-b
        cost = r*pi_hi/2+a*line
        assert value-cost > F(".000626")
        assert line-edge-cost+1 > F(".0002")
        residuals = []
        for z in (F(1, 2), edge):
            angle = (z + F(".0003")) / r
            assert 0 < angle < 1
            lower = sum((-1)**j * angle**(2*j) / math.factorial(2*j)
                        for j in range(6))
            residuals.append(lower-(1-z/h))
        assert min(residuals) > 0
        assert beta*b > F(".6")
        print(f"{label} exact lower margins, first test "
              f"{float(value-cost):.10f}, cosine {float(min(residuals)):.10g}")
    # 固定 h=2.48，在 beta=.327 时无法同时通过首末式
    beta, b, h, edge = map(F, (".327","1.999","2.48","1.0001"))
    x_hi = F(".36610875189")
    assert x_hi**1327 > (b*beta/(h-a))**1000
    upper = 2*((1+1/beta)*(h-a)*x_hi-b-a*(h-a))/pi_lo
    assert upper < F("1.0731")
    argument = edge/F("1.0731")
    upper_cosine = sum((-1)**j * argument**(2*j) / math.factorial(2*j)
                       for j in range(7))
    assert upper_cosine < 1-edge/h
    assert a * 10**5 == 1
    assert 1+3*F(".328")-2*F(".99") > 0
    assert 1+3*F(".3333")-2*F(".99") == F(".0199")
    for d, b, beta in ((2, ".986", ".99"), (3, "1.986", ".3333")):
        assert d*F(".9999") - F("1.013") - F(2, 10**11) > F(b)
        assert d*F(beta)*a + F(2, 10**10) < F(".0001")
    extra = a * (1 - 3*F(".3333")) - F(2,10**10)
    assert extra == F(8,10**10)
    decrement = F(5,10**10)
    assert (1 + F(7, 10**10)) * (1-decrement) > 1 + F(2, 10**11)
    assert 26_000_000 * decrement == F(".013")
    delta, lo, hi = F(".013"), F(1,10**12), F(1,10**6)
    assert 1+2*(1+delta)+288*hi < F("3.027")
    assert 3+delta+256*hi < F("3.0133")
    assert F("3.0133") < 2*F("1.507")
    assert delta+32*hi < F(".0131")
    assert 3*F(".0131") < F(".04")
    assert 1-32*10**6*lo > F(".9999")
    assert (1+delta)-(2*10**6-1)*hi < 0
    assert F("3.0133")-2*F("1.007") == F(".9993")
    assert F(".9999")-2*F(".0131") > F(".9735")
    assert F("1.007")-F(".9735") < F(".04")
    assert F(".5")-F(".26") == F(".24")
    assert F(32, 2**55) < lo
    assert (F("3.0133")+1+delta)/2-1 < F("1.014")
    assert 2-2*F(".25")-F("1.014") == F(".486")
    assert F(".24")-delta > F(".22")
    assert F(".25")-F(".04") > F(".19")
    assert 2-2*(F(".30")+F(".04"))-F("1.014") == F(".306")
    assert 2*F("1.09")+1-F("3.0133") > F(".16")
    assert F(".30")-F(".09")-F(".04") > F(".16")
    assert F(".30")-F(".13")-F(".04") > F(".12")
    # log 2 > 2/3, log 2 < .7 由 log((1+x)/(1-x)) 的正项级数
    assert F(2, 3)+F(2, 3**4)/(1-F(1,9)) < F(".7")
    assert 11*F(".03")*F(2,3)-delta > F(".20")
    assert F(".4")-3*F(".7")*F(".03")-delta > F(".20")
    assert F(".16")-F(".005")*(1+2*F(".7")) > F(".14")
    assert 8*4*3/F(".004") < 2**15
    assert 185*F(".004")*F(2,3)-delta > F(".14")
    assert F(".14")-2*F(".06") > F(".019")
    assert F(".06")-F(".04") > F(".019")
    assert F(".019")-F(".0131") > F(".005") > F(64,10**6)
    print("LARGER exponents, finite iteration and AUDIT reverse test verified")


def check_curve_exponents():
    delta, lo, hi = F(".04"), F(1, 10**12), F(1, 10**6)
    assert 1+2*(1+delta)+288*hi < F("3.081")
    assert 3+delta+256*hi < F("3.0403")
    assert F("3.0403") < 2*F("1.521")
    assert delta+32*hi < F(".0401")
    assert 3*F(".0401") < F(".121")
    assert 2*F(".0401") == F(".0802")
    assert 1-32*10**6*lo > F(".9999")
    assert (1+delta)-(2*10**6-1)*hi < 0
    assert F("3.0403")-2*F("1.021") == F(".9983")
    assert F(".9999")-2*F(".0401") > F(".9195")
    assert F("1.021")-F(".9195") < F(".102")
    assert F(".6")-F(".31") == F(".29")
    assert 1-F(".31") > F(".6")
    assert (F("3.0403")+1+delta)/2-1 < F("1.041")
    assert 2-2*F(".30")-F("1.041") > F(".175")
    assert F(".29")-delta > F(".175")
    assert F(".30")-F(".121") > F(".175")
    for fields in ((".393", ".105", "0", ".166"), (".325", ".050", ".102", ".050")):
        gamma, eta, rho, reserve = map(F, fields)
        assert 2-2*(gamma+rho)-F("1.041") > reserve
        assert 2*eta-F(".0403") > reserve
        assert gamma-F(".121")-eta-rho > reserve
        assert gamma-delta > reserve
        assert 1-gamma-rho-delta > reserve
    assert 1-F(".521") > F(".4")
    assert 11*F(".04")*F(2,3)-delta > F(".20")
    assert F(".4")-3*F(".7")*F(".04")-delta > F(".20")
    assert F(".166")-F(".001")*(1+2*F(".7")) > F(".163")
    assert 8*4*3/F(".0009") < 2**17
    assert 583*F(".0009")*F(2,3)-delta > F(".163")
    assert F(".163")-2*F(".081") > F(".0007")
    assert F(".081")-F(".0802") > F(".0007")
    assert F(".0007") > F(".0006") > F(64, 10**6)
    for d,b,beta in ((2, ".959", ".99"), (3, "1.959", ".3333")):
        assert d*F(".9999") - 1-delta-F(2, 10**11) > F(b)
        assert F(b)*F(beta) > F(".6")
    assert 80_000_000*F(5,10**10) == delta
    print("CURVE comparison and dissipation exponents verified")


class Interval:
    """10^-15 有向舍入。lo、hi 是乘 scale 后的整数，绝不以浮点作分界。"""
    __slots__ = ("lo", "hi")
    scale = 10**15

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    @staticmethod
    def lift(x):
        if isinstance(x, Interval):
            return x
        assert isinstance(x, (int, F, str))
        y = F(x)*Interval.scale
        return Interval(math.floor(y), math.ceil(y))

    def __add__(self, other):
        v = self.lift(other)
        return Interval(self.lo+v.lo, self.hi+v.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        v = self.lift(other)
        values = (self.lo*v.lo, self.lo*v.hi, self.hi*v.lo, self.hi*v.hi)
        return Interval(min(values)//self.scale, -((-max(values))//self.scale))

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = self.lift(other)
        assert v.lo > 0
        q = self.scale**2
        return self*Interval(q//v.hi, -((-q)//v.lo))

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        if n == 0:
            return self.lift(1)
        if n == 1:
            return self
        if n % 2 == 0:
            a = self**(n//2)
            mn = 0 if a.lo <= 0 <= a.hi else min(a.lo**2, a.hi**2)
            mx = max(a.lo**2, a.hi**2)
            return Interval(mn//self.scale, -((-mx)//self.scale))
        return self * (self**(n-1))

    def sqrt(self):
        assert self.lo >= 0
        return Interval(math.isqrt(self.lo*self.scale),
                        1+math.isqrt(self.hi*self.scale))


def check_curve():
    I, scale = Interval.lift, Interval.scale
    a, h, b, p, r = map(I, (".00001","3.2","1.959","1.04001","1.55566"))
    coeffs = list(map(I, ("-.59218",".12638",".01975",".01923",".00997")))
    # lambda in [1/2,p] 的增益。正弦余角的有理下端
    u2 = p/(2*h-p)
    assert u2.hi < I(".2").lo
    assert sum((2*j+1)*I('.2')**j*t for j, t in enumerate(coeffs)).hi < 0
    assert (r**2).hi < (I(".5")*(2*h-I(".5"))).lo
    angle = F(".82983586")
    lower = sum((-1)**j * angle**(2*j) / math.factorial(2*j)
                for j in range(8))
    assert lower > 1-F("1.04001")/F("3.2")
    edge = r*I(angle)+u2.sqrt()*sum(t*u2**j for j, t in enumerate(coeffs))-p
    assert edge.lo > I(".0012").hi
    pi_by_2 = Interval(I(F(314159,200000)).lo, I(F(355,226)).hi)
    # asin 的 15 项及双向尾。先把 c 区间分成 64 份。
    assert F(".36")**31/(1-F(".36")**2) < F(1,10**12)
    weights = [I(F(math.comb(2*j,j),4**j*(2*j+1))) for j in range(15)]
    def asin(x):
        assert max(abs(x.lo),abs(x.hi)) < I(".36").lo
        x2 = x*x
        ans = weights[-1]
        for t in weights[-2::-1]:
            ans = ans*x2+t
        return x*ans + Interval(-1000,1000)
    # J_beta(S) >= J_{1/3}(S)-.0004
    assert (b*I(".3333")).lo > (h*I("1.7")*I(".1")).hi
    assert F("2.2")**3 > 10
    assert sum(F("2.4")**i / math.factorial(i) for i in range(9)) > 10
    assert F(2)*F("2.2")*F("2.4")/30000 < F(".0004")
    # Re u^(2j+1) = A * sum_l (-1)^l C(2j+1,2l) (A²)^(j-l) (B²)^l
    def lower_margin(c):
        aux = I("1.65")-2*c
        v = Interval(min(I(".7").lo,aux.lo),min(I(".7").hi,aux.hi))
        S, cv = h*(1+v), c*v
        den = 1-c*cv
        A = c*(1-cv**2).sqrt()/den
        A2, B2 = A**2, (1-c**2)/den**2
        x, y = [I(1)], [I(1)]
        for j in range(4):
            x.append(A2*x[-1])
            y.append(B2*y[-1])
        powers = [sum(((-1)**k*math.comb(2*j+1,2*k))*x[j-k]*y[k]
                      for k in range(j+1)) for j in range(5)]
        real = r*(pi_by_2+asin(cv)) + A*sum(t*w for t,w in zip(coeffs,powers))
        cost = a*S + Interval(0,max(abs(real.lo),abs(real.hi)))
        J = 4*((b/3)**3*S).sqrt().sqrt()-b-I(".0004")
        return min(J.lo,(S-p+1).lo) - cost.hi
    cuts = [Interval(j*scale//64,(j+1)*scale//64) for j in range(64)]
    count, worst = 0, scale
    while cuts:
        c = cuts.pop()
        margin = lower_margin(c)
        if margin > I(".0005").hi:
            count += 1
            worst = min(worst,margin)
            continue
        assert c.hi-c.lo > 10000, (c.lo, c.hi, margin)
        mid = (c.lo+c.hi)//2
        cuts.extend([Interval(c.lo,mid),Interval(mid,c.hi)])
    print(f"CURVE exact contour, {count} covering intervals, minimum certified "
          f"margin {worst/scale:.10f}, target endpoint {edge.lo/scale:.10f}")


def check_root_exponents():
    lo, hi, delta = F(1,10**12), F(1,10**6), F(".06")
    assert 1+2*F("1.9")+288*hi < 5
    assert 1+2*(1+delta)+288*hi < F("3.121")
    assert 3+delta+256*hi < F("3.0603")
    assert F("3.0603") < 2*F("1.531")
    assert delta+32*hi < F(".0601")
    assert 2*F(".0601") < F(".121") < 1
    assert 1-32*10**6*lo > F(".9999")
    assert (1+delta)-(2*10**6-1)*hi < 0
    assert F("3.0603")-2*F("1.031") == F(".9983")
    assert F(".9999")-F(".0601") > F(".9395")
    assert F("1.031")-F(".9395") < F(".092")
    assert (F("3.0603")+1+delta)/2-1 < F("1.061")
    assert 2-2*F(".30")-F("1.061") > F(".175")
    assert F(".29")-delta > F(".175")
    assert F(".30")-F(".121") > F(".175")
    for fields in ((".390", ".105", "0", ".145"), (".320", ".050", ".092", ".035")):
        gamma, eta, rho, reserve = map(F, fields)
        assert 2-2*(gamma+rho)-F("1.061") > reserve
        assert 2*eta-F(".0603") > reserve
        assert gamma-F(".121")-eta-rho > reserve
        assert gamma-delta > reserve
        assert 1-gamma-rho-delta > reserve
    assert 1-F(".531") > F(".4")
    assert 11*F(".04")*F(2,3)-delta > F(".20")
    assert F(".4")-3*F(".7")*F(".04")-delta > F(".20")
    assert F(".145")-F(".001")*(1+2*F(".7")) > F(".14")
    assert 583*F(".0009")*F(2,3)-delta > F(".14")
    assert F(".14")-2*F(".065") > F(".004")
    assert F(".065")-F(".0601") > F(".004")
    assert F(".004") > F(".003") > F(64, 10**6)
    for d,b,beta in ((2, ".9399", ".99"), (3, "1.9399", ".33333")):
        assert d*F(".999978") - 1-delta-F(2,10**12) > F(b)
        assert F(b)*F(beta) > F(".6")
        assert d*F(beta)/10**5+F(2,10**11) < F(".000022")
    assert 1+3*F(".33333")-2*F(".99")==F(".01999")
    decrement = F(5,10**11)
    assert (1-3*F(".33333"))/10**5 - F(2,10**11) == F(8,10**11)
    assert (1 + F(7,10**11))*(1-decrement) > 1+F(2,10**12)
    assert 1_200_000_000*decrement == delta
    print("SQRT line accounting, angular error and finite iteration verified")


def check_root_filter():
    I, scale = Interval.lift, Interval.scale
    b, p, a = map(I, ("1.9399","1.06001",".00001"))
    radii = list(map(I, ("2.4","2.9","4.1","7.1","14.1","32.1","82.1","202.1","1252.1")))
    coeffs = list(map(I, (".00154284",".01259077",".05257715",".14746334",".32917523",
                          ".63458244","1.15259934","1.23661657","18.0147896")))
    # 复核正文表格按有理数抄录的九项，防止证明页和程序分叉。
    page = (Path(__file__).resolve().parent/"SQRT.md").read_text()
    pairs = re.findall(r"^\| (\d+\.\d+) \| (\d*\.\d+) \|$",page,re.MULTILINE)
    assert len(pairs) == len(radii) == len(coeffs) == 9
    assert all(F(d)*scale == r.lo == r.hi and F(k)*scale == c.lo == c.hi
               for (d,k),r,c in zip(pairs,radii,coeffs))
    assert sum(coeffs).hi < 22*scale
    assert min(r.lo for r in radii) > 2*p.hi
    target = sum(c*(p/(r-p)).sqrt() for r,c in zip(radii,coeffs))-p
    assert target.lo > I(".00086").hi
    assert (I(".5")*I(".00086")/p).lo > I(".0004").hi
    assert sum(c*r for r,c in zip(radii,coeffs)).hi < 30_000*scale
    cap = I("2.1")+I("1.5")*132**2/(1+I("1.25")*132)
    assert cap.hi < 160*scale and cap.lo > 150*scale
    assert (b*I(".33333")/cap).lo > I(".004").hi
    assert 7**3>250 and sum(F(6**i,math.factorial(i)) for i in range(12)) > 250
    assert F(2*7*6,300000) < F(".0003")
    assert (4*((b/3)**3*cap).sqrt().sqrt()-b-I(".0003")-a*cap).lo > scale
    # 两个差函数二阶导数的统一上界为 540/w^2，w=max(.1,t)
    assert F("2.1")/F(".1")+F("1.2")+1 < 25
    assert F("2.22")/F(".28") < 25
    assert (5+1)//2 == 3
    assert 3+22*(6*F("1.6")**2+9)<540
    assert F(540,8*500**2) == F(".00027")
    def margin(node):
        t = Interval(node,node)
        s = Interval(min(node,132*scale),min(node,132*scale))
        S = I("2.1")+I("1.5")*s**2/(1+I("1.25")*s)
        T2, Z = t**2, (S**2+t**2).sqrt()
        cost = a*S
        for R, c in zip(radii,coeffs):
            den = (R-S)**2+T2
            m = (Z/den.sqrt() + (S*(R-S)-T2)/den)/2
            assert m.hi >= 0
            cost = cost + c*Interval(0,m.hi).sqrt()
        J = 4*((b/3)**3*S).sqrt().sqrt()-b-I(".0003")
        return min(J.lo,(S-p+1).lo)-cost.hi
    count, worst, node = 0, scale, 0
    for end in (132*scale,1_000_000*scale):
        while node < end:
            bound = margin(node)
            assert bound> I(".00057").hi,(node/scale,bound/scale)
            worst = min(worst,bound)
            count += 1
            step = max(node,scale//10)//500
            node = min(end,node+step)
    worst = min(worst,margin(node))
    assert worst > I(".00057").hi
    print(f"SQRT exact contour, {count} subintervals and analytic tail, "
          f"after interpolation {(worst-I('.00027').hi)/scale:.10f}, "
          f"target endpoint {target.lo/scale:.10f}")


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * v * determinant(
        [r[:j] + r[j+1:] for r in rows[1:]])
        for j, v in enumerate(rows[0]) if v)


def check_bases():
    # 每条轴以其原周长的 1/q 作单位。行是周期向量。
    checks = 0
    for d in (2, 3):
        for q in (2, 3, 5, 7, 11):
            unit = [[int(i == j) for j in range(d+1)] for i in range(d+1)]
            for angle in product(range(q), repeat=d):
                old = [[1, *angle]] + [[q*x for x in u] for u in unit[1:]]
                for axis, val in enumerate(angle, start=1):
                    if val == 0:
                        continue
                    inv = pow(val, -1, q)
                    first = [inv] + [(inv*x) % q for x in angle]
                    assert first[axis] == 1
                    new = [first] + [[q*x for x in u]
                                     for i, u in enumerate(unit) if i != axis]
                    coeffs = []
                    for row in new:
                        diffs = [x - row[0]*y for x, y in zip(row[1:], angle)]
                        assert all(diff % q == 0 for diff in diffs)
                        coeffs.append([row[0]] + [diff//q for diff in diffs])
                    assert abs(determinant(coeffs)) == 1
                    assert all(row[j] == sum(c[k]*old[k][j] for k in range(d+1))
                               for c, row in zip(coeffs, new) for j in range(d+1))
                    checks += 1
    print(f"{checks} exact unimodular changes of period basis")


def coeffs_from_weights(weights, direction, q):
    polynomial = [0]*q
    for point, mass in weights.items():
        phase = sum(x*y for x, y in zip(point, direction)) % q
        polynomial[phase] += mass
    return polynomial


def standardize(polynomial):
    # 在 Z[omega] 中消去 1 + omega + ... + omega^(q-1)
    return tuple(v - polynomial[-1] for v in polynomial[:-1])


def check_overlap():
    checks = 0
    for d in (2, 3):
        for q in (2, 3, 5, 7):
            points = list(product(range(q), repeat=d))
            zero = (0,)*d
            baseline = 17
            expected = (baseline,) + (0,)*(q-2)
            new = {r: 3 + baseline * (r == zero) for r in points}
            transforms = {}
            for angle in points:
                poly = coeffs_from_weights(new, angle, q)
                transforms[angle] = poly
                if angle == zero:
                    assert poly[0] == baseline + 3*q**d
                    continue
                assert standardize(poly) == expected
                for j, val in enumerate(angle):
                    if val:
                        # 旧盒短边有非零标记，热权与 j 有关，但所有非零角相同。
                        old = {(i,): (j+1) + baseline * (i == 0) for i in range(q)}
                        coeff = coeffs_from_weights(old, (pow(val, -1, q),), q)
                        assert standardize(coeff) == expected
                        checks += 1
            for r in points:
                inv = [0]*q
                for angle, poly in transforms.items():
                    shift = sum(x*y for x, y in zip(r, angle))
                    for i, count in enumerate(poly):
                        inv[(i-shift) % q] += count
                assert standardize(inv) == (q**d * new[r],) + (0,)*(q-2)
            # 单一方向的非零角不足以推出全体余类等重。
            fake = {(i,) + (0,)*(d-1): 3*q**(d-1) for i in range(q)}
            fake[zero] += baseline
            assert all(standardize(coeffs_from_weights(fake, angle, q)) == expected
                       for angle in points if angle[0])
            assert (0, 1) + (0,)*(d-2) not in fake
    print(f"{checks} exact overlap tests and full Fourier inversions, including sparse control")


def check_laplace_filter():
    # 独立浮点诊断，逆变换后应当恢复谱滤子的值。
    # 用较靠左的竖线减少双极点附近的误差。此处不是 (41) 的证明。
    worst = 0.0
    for h, r in ((25.0, 4.5), (2.56, 1.099)):
        length, a = 1.0, .0001
        def kernel(z):
            w = 1 - z/h
            return (cmath.exp(a*length*z) *
                    (1 + cmath.cosh(r*length*cmath.acos(w))) / (w*w))

        targets = (-1.1, .3, .81, 1.0001)
        for z in targets:
            assert kernel(z).real >= 0
        line = .54*h
        # y = h tan(v), 只求上半支实部。
        size = 32768
        dv = math.pi / (2*size)
        totals = [0.0]*len(targets)
        for j in range(size):
            v = dv*(j+.5)
            w = line + 1j*h*math.tan(v)
            factor = kernel(w) * h / math.cos(v)**2
            for k, z in enumerate(targets):
                totals[k] += (factor/(w-z)).real
        for z, value in zip(targets, totals):
            actual = kernel(z).real
            err = abs(actual-value*dv/math.pi)/max(1, abs(actual))
            worst = max(worst, err)
    assert worst < 1e-5
    print(f"numerical Cauchy inversion, largest scaled discrepancy {worst:.3g}")


def check_polynomial():
    cases = 0
    for n in (1, 2, 4, 8, 16):
        coeffs = [0]*(4*n+1)
        for j in range(n, 4*n+1):
            for k in range(4*n-j+1):
                coeffs[j+k] += math.comb(4*n,j)*math.comb(4*n-j,k)*(-1)**k
        assert not any(coeffs[:n])
        assert sum(map(abs, coeffs)) <= 3**(4*n)
        for z in (F(0), F(1,256), F(1,4), F(1,3), F(1,2), F(1)):
            p = sum(c*z**i for i, c in enumerate(coeffs))
            v = sum(math.comb(4*n,j)*z**j*(1-z)**(4*n-j)
                    for j in range(n, 4*n+1))
            assert p == v and 0 <= p <= 1 and p <= 2**(4*n)*z**n
            cases += 1
    print(f"{cases} exact binomial counting filters")


def check_links():
    root = Path(__file__).resolve().parent
    links = 0
    for file in root.glob("*.md"):
        for target in re.findall(r"\[[^\]]*\]\(([^)]+)\)", file.read_text()):
            if not target.startswith(("https://", "http://")):
                assert (root / target.split("#")[0]).exists(), (file, target)
                links += 1
    print(f"{links} local links checked")


if __name__ == "__main__":
    exact_constants()
    check_wider_constants()
    check_curve_exponents()
    check_curve()
    check_root_exponents()
    check_root_filter()
    check_bases()
    check_overlap()
    check_polynomial()
    check_laplace_filter()
    check_links()
