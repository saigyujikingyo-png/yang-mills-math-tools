"""用有理多项式的 Bernstein 系数独立核查 CURVE 的弯曲积分路径。"""

from fractions import Fraction as F
from math import comb, isqrt, lcm

from check import filter_margin, multiply, pi_upper, require, two


class Poly:
    def __init__(self, coefs):
        if isinstance(coefs, Poly):
            self.c = coefs.c
        elif isinstance(coefs, (tuple, list)):
            self.c = list(map(F, coefs))
        else:
            self.c = [F(coefs)]

    def __add__(self, other):
        a, b = self.c, Poly(other).c
        n = max(len(a), len(b))
        return Poly([u+v for u, v in zip(a+[0]*(n-len(a)), b+[0]*(n-len(b)))])

    __radd__ = __add__

    def __neg__(self):
        return Poly([-v for v in self.c])

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) - self

    def __mul__(self, other):
        return Poly(multiply(self.c, Poly(other).c))

    __rmul__ = __mul__

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, "多项式次数")
        result = Poly(1)
        for _ in range(n):
            result *= self
        return result


def bernstein(poly, n):
    """幂基 x^j 的第 k 个 Bernstein 系数是 C(k,j)/C(n,j)。"""
    require(len(poly.c) <= n+1, "Bernstein 次数")
    weights = [v/comb(n, j) for j, v in enumerate(poly.c)]
    return [sum(comb(k, j)*v for j, v in enumerate(weights[:k+1]))
            for k in range(n+1)]


def split(row):
    """对 [0,1/2] 和 [1/2,1] 各取系数，同时乘 2^n 保留整数。"""
    left, right = [], []
    while row:
        left.append(row[0] << (len(row)-1))
        right.append(row[-1] << (len(row)-1))
        row = [x+y for x, y in zip(row, row[1:])]
    return left, right[::-1]


beta, b = F(".3333"), F("1.959")
a, p = F(".00001"), F("1.04001")
h, r = F("3.2"), F("1.55566")
c = tuple(map(F, ("-.59218", ".12638", ".01975", ".01923", ".00997")))
err = F(".000005")
fee = F(".0009")
unit = 10**10
cut = F(".475")


def secant_value(s):
    """四次根切除小数点后十位，给凹函数的割线端点下界。"""
    goal = 256*(b/3)**3*s*unit**4
    n = isqrt(isqrt(goal.numerator//goal.denominator))
    require(n**4 <= goal < (n+1)**4, "四次根包围")
    return n


def band(y0, y1, v0, v1):
    """在两段仿射参数上分别建模。"""
    y = Poly([y0, y1-y0])
    v = Poly([v0, v1-v0])
    s = h*(1+v)
    u = y*v
    # Bernstein 细分一次独立检查 |yv|≤.36。
    ub = bernstein(u, 2)
    require(max(map(abs, ub)) <= F(".36"), "反正弦自变量")
    w = 1-u**2
    den = 1-y**2*v
    den9 = den**9
    # atan 正确性与 arcsin、sqrt 余项见 bounds()。
    arc = Poly(0)
    root = Poly(1)
    for j in range(11):
        coeff = F(comb(2*j, j), 4**j)
        arc += (coeff/(2*j+1))*u**(2*j+1)
        if j > 0:
            root -= (coeff/(2*j-1))*u**(2*j)
    mult = Poly(0)
    for j, cj in enumerate(c):
        for k in range(j+1):
            mult += (cj*(-1)**k*comb(2*j+1, 2*k)
                     * y**(2*(j-k)+1)*w**(j-k)*(1-y**2)**k*den**(8-2*j))
    # Fapprox*den9，π/2 用 355/226。
    f = r*(F(355, 226)+arc)*den9+mult*root
    positive = f - err*den9
    right = ((1-a)*s+1-p-fee-err)*den9-f
    left_part = (a*s+b+F(".0004")+fee+err)*den9+f
    polys = (positive, right, left_part, den9, Poly([0, 1])*den9)
    n = max(len(g.c)-1 for g in polys)
    rows = [bernstein(g, n) for g in polys]
    den_all = lcm(*(v.denominator for row in rows for v in row))
    data = [[int(v*den_all) for v in row] for row in rows]

    def visit(lo, hi, s0, s1, data, depth):
        require(depth <= 18, "细分未收敛")
        pos, out, base, d, ud = data
        k0, k1 = secant_value(s0), secant_value(s1)
        # 割线写为 (offset + slope*u)/unit，u 是本整段的原始局部坐标。
        slope = (k1-k0)/(hi-lo)
        offset = k0-slope*lo
        require(slope.denominator == offset.denominator == 1, "二进制割线整性")
        slope, offset = int(slope), int(offset)
        ok = min(pos) > 0 and min(out) > 0 and all(
            offset*v+slope*w > unit*f for v, w, f in zip(d, ud, base))
        if ok:
            return 1, depth
        left, right = zip(*(split(row) for row in data))
        mid, sm = (lo+hi)/2, (s0+s1)/2
        ln, ld = visit(lo, mid, s0, sm, left, depth+1)
        rn, rd = visit(mid, hi, sm, s1, right, depth+1)
        return ln+rn, max(ld, rd)

    return visit(F(0), F(1), h*(1+v0), h*(1+v1), data, 0)


def bounds():
    # 余项在 |u|≤.36，1-y²v≥.64，1-y²v≤1.36。
    radius = F(".36")
    term = sum(abs(cj)*2**(2*j)*F("1.36")**(8-2*j)
               for j, cj in enumerate(c))/F(".64")**9
    err_root = term*radius**22/(1-radius**2)
    err_asin = r*radius**23/(1-radius**2)
    # atan 各取 16 项给下界。
    pi_lo = 4*sum(F((-1)**j, (2*j+1)*d**(2*j+1))
                  for d in (2, 3) for j in range(16))
    require(pi_lo < pi_upper() < F(355, 113), "π 两边")
    total = r*(F(355, 113)-pi_lo)/2+err_root+err_asin
    require(total < err, "曲线近似总费用")
    # J 的切点在 [.1,1]，2.2^3>10 且 exp(2.4)>10。
    require(b*beta < F("2.08") and b*beta/F("5.44") > F(".1"), "极小点")
    require(F("2.2")**3 > 10 and two(7) > 100, "三次根")
    from check import exp_bounds
    require(exp_bounds(F("2.4"))[0] > 10, "log(10)")
    require(2*F("2.2")*F("2.4")*(F(1, 3)-beta) < F(".0004"), "J 的损失")
    # 实段 F 单调斜率及右端 F(p)-p。
    z = p/(2*h-p)
    require(z < F(".2"), "实轴 U²")
    require(sum((2*j+1)*cj*F(".2")**j for j, cj in enumerate(c)) < 0,
            "角导数余项")
    require(r*r < F(".5")*(2*h-F(".5")), "实轴导数小于一")
    # 2 asin(sqrt(p/(2h))) 严格下界和 U(p) 的有理包围。
    x = p/(2*h)
    arc = sum(F(comb(2*j, j), 4**j*(2*j+1))*x**j for j in range(18))
    phi_lo = F(".82983586")
    require(4*x*arc**2 > phi_lo**2, "实轴角")
    u = isqrt((z*unit**2).numerator//(z*unit**2).denominator)
    lo, hi = F(u, unit), F(u+1, unit)
    require(0 < lo**2 <= z < hi**2, "实轴平方根")
    value = r*phi_lo+sum(cj*(lo if cj >= 0 else hi)**(2*j+1)
                         for j, cj in enumerate(c))
    require(value-p > F(".0012"), "正谱增益")
    return total*10**9//1+1


def main():
    require(h*(1+F("-.35")) == F("2.08"), "左端")
    require(F("1.65")-2*cut == F(".7"), "转折点")
    require(F("1.65")-2 == F("-.35"), "右端")
    print(f"曲线统一近似误差小于 {bounds()}×10^-9")
    left = band(F(0), cut, F(".7"), F(".7"))
    # 后段分两半，使 yv 的 Bernstein 二次包围也不超过 .36。
    mid = F(".7375")
    v_mid = F("1.65")-2*mid
    middle = band(cut, mid, F(".7"), v_mid)
    right = band(mid, F(1), v_mid, F("-.35"))
    print("分段的通过区间个数和最大深度", left, middle, right)
    print(f"全曲线扣除 0.0004 后的增益严格大于 {fee}")
    print("第二层滤子余量下端，单位 10^-6",
          filter_margin(".99", ".959", "25", "4.5", a, p, F(".0002"), F(".0002")))


if __name__ == "__main__":
    main()
