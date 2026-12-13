"""SQRT 与 MODULAR 常数的独立证书。曲线取不同于原稿的有限网格。"""

from fractions import Fraction as F
from math import isqrt

from check import exp_bounds, filter_margin, require, two

radii = tuple(map(F, ("2.4", "2.9", "4.1", "7.1", "14.1", "32.1",
                      "82.1", "202.1", "1252.1")))
coefs = tuple(map(F, (".00154284", ".01259077", ".05257715", ".14746334",
                      ".32917523", ".63458244", "1.15259934", "1.23661657",
                      "18.0147896")))
p, a, b = F("1.06001"), F(".00001"), F("1.9399")
unit = 10**12
c_unit = 10**8
R10 = [int(v*10) for v in radii]
C8 = [int(v*c_unit) for v in coefs]


def coord(t):
    u = min(F(132), t)
    return F("2.1")+F("1.5")*u**2/(1+F("1.25")*u)


def initial():
    require([F(v, 10) for v in R10] == list(radii), "极点精度")
    require([F(v, c_unit) for v in C8] == list(coefs), "权重精度")
    require(min(radii) > 2*p and min(coefs) > 0, "正谱单调性")
    lo = 0
    for R, c in zip(radii, coefs):
        x = unit**2*p/(R-p)
        lo += c*F(isqrt(x.numerator//x.denominator), unit)
    require(lo-p > F(".00086"), "正谱最小放大")
    require(150 < coord(132) < 160, "截断处实部")
    require(sum(x*y for x, y in zip(radii, coefs)) < 30000, "无穷尾")
    require(256*(b/3)**3*150 > (b+F(".0003")+a*160+1)**4, "无穷尾主量")
    beta = F(".33333")
    require(F(".004") < b*beta/160 < b*beta/F("2.1") < 1, "切点下端")
    require(7**3 > 250 and exp_bounds(6)[0] > 250, "切点对数")
    require(2*7*6*(F(1, 3)-beta) < F(".0003"), "切点误差")
    return (lo-p)*10**9//1


def derivatives():
    # R=2.4,t=.3 时，|W'|>1/w 的精确反例。
    R, t = radii[0], F(".3")
    S = coord(t)
    require(R**4*t**4 > 16*(S*S+t*t)*((R-S)**2+t*t)**3, "逐项导数界反例")
    # |z|<23w，所有项 |R-z|>=w。
    require(F("22.2")**2+1 < 23**2 and coord(F(".1")) < F("2.115"),
            "全段模长")
    require(min(radii)-F("2.115") > F(".1"), "原点附近")
    require(radii[-1]-160 > F(".87")*radii[-1], "最后极点")
    require(F(1, 2)/F(".87") < F(".58"), "最后导数")
    weight = 3*sum(coefs[:-1])+F(".58")*coefs[-1]
    require(weight < 22, "加权导数")
    require(F("1.2")**2+1 < F("1.6")**2 and
            3+22*(2*F("1.6")**2+3) < 200, "二阶上界")
    return weight


def lower_endpoint(n):
    """t=n/unit，实虚部写在共用分母 D 上，全程付有向舍入。"""
    u = min(n, 132*unit)
    d = 4*unit+5*u
    D = unit*d
    X = 21*(D//10)+6*u*u
    Y = n*d
    N = X*X+Y*Y
    f_hi = 0
    for R, c in zip(R10, C8):
        Z = R*(D//10)-X
        M = Z*Z+Y*Y
        U = isqrt(N*M)+1+X*Z-Y*Y
        # Re sqrt(z/(R-z)) = sqrt((sqrt(N M)+XZ-Y²)/(2 M))。
        f_hi += c*(isqrt(U*unit**2//(2*M))+1)
    f_hi = f_hi//c_unit+1
    j = isqrt(isqrt(256*19399**3*X*unit**4//(30000**3*D)))
    jl = j-19399*(unit//10000)-3*(unit//10000)
    sl = X*unit//D - 6001*(unit//100000)
    return min(jl, sl) - (X*unit//(100000*D)+1) - f_hi


def path():
    # 从每个 t 出发，间距至多 max(.1,t)/512。
    n, visits, low = 0, 0, lower_endpoint(0)
    for upper in (132*unit, 10**6*unit):
        while n < upper:
            n = min(upper, n + max(unit//10, n)//512)
            visits += 1
            low = min(low, lower_endpoint(n))
    bound = F(low, unit) - F(200, 8*512**2)
    require(bound > F(".00048"), "整段滤子上端")
    return visits, low, bound*unit//1


def momentum():
    # MODULAR 的未合并重数版本。
    h = F(".06")
    require(2*h+288*F("1e-6") < F(".121") and
            h+256*F("1e-6") < F(".0603"), "粗频率与二阶")
    require(h+32*F("1e-6") < F(".0601") and
            3*F(".0601") < F(".181"), "方向及投影值")
    require(F(".0603")-2*F(".031") == F("-.0017"), "超窗动量")
    require(F(".9999")-2*F(".0601") > F(".8796") > F("1.031")-F(".152"),
            "原始方向")
    require(F(".62")+F(".371") < 1 and
            F(".62")-F(".371")-h > F(".185"), "形状角度")
    require((h+F(".0603"))/2 < F(".061"), "一阶矩")
    require(2-F(".74")-F("1.061") >= F(".199") and
            F(".37")-F(".181") > F(".185"), "连续平均")
    require(F(".531")-1 < F("-.4"), "格隙")
    # log2 = 2 atanh(1/3)，用正项及公比 1/9 包围。
    x = F(1, 3)
    lo = 2*(x+x**3/3)
    hi = lo+2*x**5/5/(1-x*x)
    require(11*F(".04")*lo-h > F(".238") and
            F(".4")-3*F(".04")*hi-h > F(".238"), "差分尾")
    require(2-F(".544")-F("1.061") > F(".055") and
            F(".12")-h > F(".055"), "Fejér 角和余项")
    require(F(".18")-3*F(".004") > F(".16"), "实插值")
    require(8*4*3*two(-200)/F(".003") < two(-185) and
            F(".003")*185*lo-h > F(".16"), "实插值余项")
    require(F(".16")-2*F(".07") > F(".019") and
            F(".07")-F(".0601") == F(".0099"), "同线吸收")
    require(32*F("1e-6") < F(".019"), "同素数下端")
    # MODULAR 的 17/16 版。沿用上面的对数包围。
    u = F(1, 16)
    require(2*u+288*F("1e-6") < F(".126") and
            u+256*F("1e-6") < F(".0628"), "17/16 粗频率及二阶和")
    require(u+32*F("1e-6") < F(".0626") and
            3*F(".0626") < F(".188"), "17/16 投影值")
    require(F(".0628")-2*F(".032") == F("-.0012") and
            F(".9999")-2*F(".0626") > F(".8746") > F("1.032")-F(".159"),
            "17/16 原始向量")
    require((u+F(".0628"))/2 < F(".063"), "17/16 一阶矩")
    require(min(F(".62")-F(".371")-u, 2-F(".74")-F("1.063"),
                F(".37")-F(".188")) > F(".181"), "17/16 连续及离散平均")
    require(F(".532")-1 < F("-.4") and
            min(11*F(".04")*lo-u, F(".4")-3*F(".04")*hi-u) > F(".238"),
            "17/16 差分尾")
    require(min(2-F(".558")-F("1.063"), F(".12")-u) > F(".055"), "17/16 Fejér")
    require(F(".003")*185*lo-u > F(".16") and
            F(".07")-F(".0626") == F(".0074"), "17/16 实插值及同线收缩")
    # SQRT 的合并重数版本。
    require(2*F(".0601") < F(".121") and
            F(".9999")-F(".0601") > F(".9395") > F("1.031")-F(".092"),
            "合并重数")
    for raw in ((".39", ".105", "0", ".145"), (".32", ".05", ".092", ".035")):
        gamma, eta, rho, fee = map(F, raw)
        require(min(2-2*(gamma+rho)-F("1.061"), 2*eta-F(".0603"),
                    gamma-F(".121")-eta-rho, 1-gamma-rho-h, gamma-h) > fee,
                "SQRT 离散平均")
    require(F(".145")-3*F(".001") > F(".14"), "SQRT 实插值")
    require(8*4*3*two(-600)/F(".0009") < two(-580) and
            F(".0009")*580*lo-h > F(".14"), "SQRT 实插值余项")
    require(min(F(".14")-2*F(".065"), F(".065")-F(".0601")) >
            F(".004") > F(".003") > 64*F("1e-6"), "SQRT 分频矛盾")


def induction():
    eps = F("1e-11")
    for d, beta, bd in ((2, F(".99"), F(".9399")), (3, F(".33333"), b)):
        require(d*beta*F("1e-5")+2*eps < F(".000022"), "热时倍率")
        require(d*F(".999978")-F("1.06")-eps/5 > bd and beta*bd > F(".6"),
                "余类斜率")
    require((1-3*F(".33333"))*F("1e-5")-2*eps == 8*eps, "换盒幂")
    require((1+7*eps)*(1-5*eps) > 1+eps/5, "末次放大")
    require(1_200_000_000*5*eps == F(".06"), "换盒次数")
    return filter_margin(".99", ".9399", "25", "4.5", a, p, F(".0002"), F(".0002"))


def main():
    momentum()
    print("MODULAR 与 SQRT 的形状和动量预算通过")
    print(f"正谱增益下端 {initial()}×10^-9")
    print(f"逐项导数反例已核，加权导数常数为 {derivatives()} < 22")
    steps, lo, after = path()
    print(f"{steps} 段，端点下端 {lo}×10^-12，整段下端 {after}×10^-12")
    print(f"第二层滤子余量下端为 {induction()}×10^-6，有限次换盒预算通过")


if __name__ == "__main__":
    main()
