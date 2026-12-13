"""第 90 轮热迹审计的有限代数复算。只用标准库，不改写文件。"""

from collections import Counter, deque
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def two(n):
    return F(2) ** n


def budget():
    """对数幂的上界以有理数保留；e<3，2/3<log(2)<1。"""
    h = two(-28)
    a, upper = two(-24), two(-18)
    require(F(64, 2**31) < a and 32*a + h < upper, "缩形窗")
    require(2*h + F(9, 4)*65*upper < F(1, 1000), "粗频率")
    require(128*upper + h/2 < F(1, 2), "近整数误差")
    require(256*upper + h < F(1, 512), "二阶和")
    require(32*upper + h < F(1, 4096), "方向数")
    require(F(3, 4096) < F(1, 1024), "线性形式重数")
    require(F(1, 512) + F(3, 4096) < F(1, 256), "原始分母")
    require(F(9, 4)*65/2048 < F(8, 100), "原稿最后一层")
    margins = {
        "连续角": F(3, 8) - F(5, 1024) - h - F(1, 3),
        "连续平均": F(1, 16) - F(1, 1024) - F(1, 20),
        "离散角": F(1, 2) - 2*(F(1, 16)+F(1, 256)) - F(1, 1024) - h - F(1, 4),
        "离散平均": F(1, 16) - F(1, 64) - F(1, 256) - F(1, 1024) - F(1, 100),
        "动量截断": F(1, 32) - F(1, 512) - F(1, 100),
        "实网格": F(1, 2) - F(1, 1024) - F(2, 5),
        "差分尾": min(F(24, 32)*F(2, 3), F(2, 5)-F(1, 32)) - h - F(3, 10),
        "实余项": F(154, 4096)*F(2, 3) - h - F(1, 50),
        "二阶恢复": F(1, 100) - F(4, 4096) - F(1, 200),
        "大动量": F(1, 200) - F(1, 256) - F(1, 2048),
        "小动量": F(1, 512) - F(1, 1024) - F(1, 2048),
        "逐方向": F(1, 2048) - F(1, 4096) - F(1, 8192),
        "素数矛盾": F(1, 8192) - 32*two(225)*two(-244),
    }
    for name, margin in margins.items():
        require(margin > 0, name)
    require(two(-192)*two(225)/2 == two(32), "倍频区间起点")
    require(two(11)/32/two(18) == two(-12), "差分步长")
    require(3*two(-168)*4096 < two(-154), "Taylor 因子")
    require(F(11, 10)**2 < F(3, 2), "双 Chebyshev 级数")
    require(F(11, 10)**2 - F(2, 16)*F(11, 10) - 1 > 0, "多项式增长率")
    require((64*two(540))**2 == two(1092), "C")
    require(two(269)**2 <= 2*two(540)/4, "换轴实际时间")
    require((two(269)-1)*two(-244)/2 > 14, "缩形方向尾")
    require(1092 + 12 + 4 == 1108 and 1108 - 1400 == -292, "回传量纲")
    require(two(12-292) < two(-245), "零动量窗")
    require(2*two(41-292) < F(1, 20), "计数例外")
    require(4096 > 112*4 + 4, "八倍盒尾")
    return len(margins), min(margins.values())


def dual_tori():
    """对不同长宽的两张离散斜环面，逐个列出对偶群中的四频率。"""
    checked = 0
    for q in (2, 3, 4, 5, 7, 8, 9, 11):
        for a in range(1, q):
            if gcd(a, q) != 1:
                continue
            inv = pow(a, -1, q)
            for b, c, r in ((0, 1, 2), (-1, 2, 3), (3, -2, 2)):
                # 原时间长 1，空间 (rq,q,q)，比例 (a,b,c)/q。
                old = Counter()
                new = Counter()
                for y, z in product(range(q), repeat=2):
                    for x in range(r*q):
                        t = (-a*x-b*y-c*z) % q
                        old[r*t, x, y, z] += 1
                    # 新时间长 r，空间 (q,q,q)。用 rq 作两根的共同频率分母。
                    for n, j in product(range(q), range(r)):
                        time = (q*j - inv*(n+b*y+c*z)) % (r*q)
                        new[r*n, time, y, z] += 1
                require(old == new, ("周期格", q, a, b, c, r))
                checked += 1
    return checked


def mobius(n):
    value = 1
    p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            value = -value
            if n % p == 0:
                return 0
        p += 1
    return -value if n > 1 else value


def arithmetic():
    """直接 Möbius 展开，不要求 e 与 P 互素。"""
    checked = 0
    for e, p, d, x, h in product(range(1, 10), range(2, 18),
                                  (-5, 1, 6), (2, 3, 5), (-12, 1, 7, 24)):
        n = e*p
        k = h-d*p*x
        raw = sum(j*mobius(n//j) for j in range(1, n+1)
                  if n % j == 0 and k % j == 0)
        require(abs(raw) <= gcd(n, k) <= e*gcd(p, h), "Ramanujan 和")
        checked += 1
    for a in range(2, 25):
        for j in range(1, a):
            if gcd(a, j) != 1:
                continue
            q = 77*a - pow(j, -1, a)
            inv = pow(a, -1, q)
            require(F(inv, q) == F(j, a) + F(1, a*q), "余类提升")
    for y, r, d in product((F(1, 3), F(4, 3), F(5)), (7, 13), (-7, 1, 4)):
        require(d*(2*r)/(y/2) == 4*d*r/y, "缩边频率")
        require((r*y)/(y*y) == r/y, "原盒时间")
    return checked


def multiply(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] += x*y
    return out


def radial():
    checked = 0
    for q in (8, 9, 17, 31, 64, 125, 512):
        for ell in range(-(q//8), q//8+1):
            u = F(ell, q)
            v = u/(1-u*u)
            t = F(1, q)/(1-u*u)
            h = -v/q
            require(t+h == F(1, q+ell), "斜时间")
            space = 1-(q+ell)*(h-t)
            require(space == 2/(1-u) and (h-t)/space == F(-1, 2*q), "斜余缝")
            require((2*t*q - 1)**2 == 1+4*v*v, "偶曲线")
            checked += 1
    poly = [1]
    for j in range(1, 33):
        poly = multiply(poly, [-1, 2, -1])
        want = [(-1 if k % 2 else 1)*comb(2*j, j+k) for k in range(-j, j+1)]
        require(poly == want, ("中央差分", j))
        require(sum(map(abs, poly)) == 4**j, "差分范数")
        for power in (0, 1, 2*j-1, 2*j):
            actual = sum(x*(k-j)**power for k, x in enumerate(poly))
            target = (-1)**j*factorial(2*j) if power == 2*j else 0
            require(actual == target, ("差分矩", j, power))
    return checked


def interpolation():
    for n in range(2, 19):
        nodes = [1+F(j, n) for j in range(n+1)]
        weights = []
        total = 0
        for j, point in enumerate(nodes):
            poly = [1]
            for k, other in enumerate(nodes):
                if k != j:
                    poly = multiply(poly, [-other/(point-other), 1/(point-other)])
            weights.append(poly[2])
            total += sum(map(abs, poly))
        require(total <= 6**n * F(n**n, factorial(n)), "基多项式系数和")
        for k in range(n+1):
            value = sum(w*x**k for w, x in zip(weights, nodes))
            require(value == int(k == 2), ("二阶提取", n, k))


def row_graph():
    """只准在横向对非零时改变剩余坐标。"""
    vertices = 0
    for q in (2, 3, 5, 7, 11, 13):
        start = (1, 1, 1)
        dist = {start: 0}
        queue = deque([start])
        while queue:
            x = queue.popleft()
            for axis in range(3):
                if not any(x[i] for i in range(3) if i != axis):
                    continue
                for k in range(q):
                    y = x[:axis]+(k,)+x[axis+1:]
                    if y not in dist:
                        dist[y] = 1 + dist[x]
                        queue.append(y)
        require(max(dist.values()) <= 3, "行连通的半径")
        require(len(dist) == q**3-1 and (0, 0, 0) not in dist, "行连通的顶点")
        vertices += len(dist)
    return vertices


def negative_controls():
    # 初稿指数多除 Y 的反例。L/D=1，E 为 2m。
    y, m, r, q = 8, 512, 16, 11
    require(F(y*m, 32*r) < q <= F(y*m, 2*r), "下端素数区间")
    actual = F(y*(2*m), q)
    require(F(64*r, y) < actual <= 64*r, "多除 Y 的假上端应被击穿")
    # 单一模数的三条坐标线满足同盒模逆，但非零余类没有均分。
    q = 5
    def fourier(a, b, c):
        return q*((a == 0) + (b == 0) + (c == 0))
    for a, b, c in product(range(1, q), range(q), range(q)):
        inv = pow(a, -1, q)
        require(fourier(a, b, c) == fourier(inv, inv*b % q, inv*c % q),
                "同盒对照")
    weights = Counter()
    for axis, k in product(range(3), range(q)):
        point = tuple(k if i == axis else 0 for i in range(3))
        weights[point] += 1
    require(weights[1, 0, 0] > weights[1, 1, 0], "单模不可推出三轴均分")
    return actual


def exp_bounds(x, n=28):
    """对 x≥0 截断指数级数，用余项公比上界封住右端。"""
    x = F(x)
    require(0 <= x < n+2, "指数级数参数")
    partial = sum(x**j/factorial(j) for j in range(n+1))
    rest = x**(n+1)/factorial(n+1)/(1-x/(n+2))
    return partial, partial+rest


def curvature():
    eps, gamma = F(1, 10**17), F(1, 10**30)
    require(exp_bounds(5)[1] < 150, "体积差总上端")
    require(301*exp_bounds(602*gamma)[1] < 310, "更换母盒分母")
    require(2*310*4960 + (2*1240)**2 < 10**7, "热方差")
    require(2*4960/(1-620*gamma) < 10000, "平移集合")
    require(exp_bounds(F("0.064"))[1] < F("1.07"), "保留能窗")
    require((2*107 + 107**2)*exp_bounds(7)[1] < 2*10**7, "变差乘数")
    tail = 2*620*3*(2*100**2/exp_bounds(50, 130)[0] + F(2, 10**20))
    require(tail < F(1, 10**13), "高低两尾")
    fee = 8*10**7*F(".016")*2*eps + 5*10**4*eps + tail + 12*10**7*gamma
    require(fee < F(5, 10**11), "平均曲率")
    width = F(3, 400)
    interp = 4*width**2*F(5, 10**11)/8 + 12*eps
    require(interp < F(2, 10**15), "等边插值")
    lower = 24*(width/5)**5/(1+width)**5
    require(lower > F(17, 10**14) > 32*F(2, 10**15), "五阶差分下端")
    # 原稿的常数独立核算。
    require(exp_bounds(32, 100)[1]+5000 < 10**14, "原稿体积总和")
    require(2*700**2*10**15/exp_bounds(350, 630)[0] < F(1, 10**130),
            "原稿上截断")
    require(72*F(1, 100)**5/F("1.05")**5 > F(5, 10**9),
            "原稿五阶差分")
    return lower


def pi_upper():
    """π/4 = atan(1/2) + atan(1/3)，两者之和小于 π/2。"""
    answer = 4*sum(F((-1)**j, (2*j+1)*d**(2*j+1))
                   for d in (2, 3) for j in range(17))
    require(answer < F(355, 113), "π 严格上端")
    return answer


def filter_margin(beta, b, h, r, a, edge, epsilon1, epsilon3):
    """用切点区间和 arcsin 级数的有理下界检验三条滤子不等式。"""
    beta, b, h, r = map(F, (beta, b, h, r))
    hp = h-a
    # x*^(1+beta) = beta*b/hp。整数次幂二分，截断到小于 2^-25。
    q = beta.denominator
    p = beta.numerator
    lo, hi = F(0), F(1)
    goal = (beta*b/hp)**q
    require(0 < goal < 1, "切点在零一之间")
    for _ in range(25):
        x = (lo+hi)/2
        if x**(p+q) <= goal:
            lo = x
        else:
            hi = x
    require(lo**(p+q) <= goal < hi**(p+q), "切点夹逼")
    base = r*pi_upper()/2+a*hp
    left = hp*(1+1/beta)*lo-b-base
    right = hp-edge+1-base
    require(hp > edge and min(left, right) > epsilon1, "滤子积分界")
    def endpoint(z):
        # arccos(1-z/h) = 2*arcsin(sqrt(z/(2h)))，截断删去正项。
        x = z/(2*h)
        require(0 < x < 1, "反正弦参数")
        partial = sum(comb(2*j, j)*x**j/(4**j*(2*j+1)) for j in range(13))
        sq = 4*r*r*x*partial**2
        require(sq > (z+epsilon3)**2, "滤子实轴放大")
        # 以 10^-6 为单位向下取整，只作输出。
        low, high = 0, 10**7
        while high-low > 1:
            mid = (low+high)//2
            if (z+F(mid, 10**6))**2 < sq:
                low = mid
            else:
                high = mid
        return low
    third = min(map(endpoint, (F(1, 2), edge)))
    return left*10**6//1, right*10**6//1, third


def power():
    """原稿 (41) 及本稿 (B11)，并复算窗长、两次换轴倍率和回传余量。"""
    rows = []
    for a, edge, fee1, fee3, pairs in (
        (".0001", "1.0001", ".004", ".005",
         ((".99", ".999", "25", "4.5"), (".333", "1.999", "2.56", "1.099"))),
        (".00001", "1.00011", ".0001", ".0001",
         ((".58", ".975", "4.8", "1.522"), (".33", "1.982", "2.48", "1.074"))),
    ):
        for pair in pairs:
            rows.append(filter_margin(*pair, *map(F, (a, edge, fee1, fee3))))
    h, a, upper = F(".0001"), two(-24), F(".00011")
    require(32*a+h < upper, "幂初值大窗")
    require(2*h+F(9, 4)*65*a < F(".001"), "幂初值粗界")
    require(256*a+h < F(1, 512) and 32*a+h < F(1, 4096), "幂初值精界")
    require(2*h+F(9, 4)*65*upper < F(".017"), "幂初值大窗粗界")
    require(128*upper+h/2 < F(".02"), "幂初值大窗近整数")
    require(256*upper+h < F(".029") and 32*upper+h < F(".004"), "大窗平方和与方向")
    require(F(".029")+F(".00001") < 2*F(".015"), "大窗二阶截尾")
    require(F(".015")+F(".00001")+2*F(".004") < F(".025"), "大窗原始方向")
    require(F(1, 2)-2*(F(1, 16)+F(".025"))-F(1, 1024)-h > F(1, 4), "幂初值角替换")
    require(F(1, 16)-F(1, 64)-F(".025")-F(1, 1024) > F(1, 100), "幂初值平均")
    require(F(154, 4096)*F(2, 3)-h > F(".02"), "幂初值 Taylor")
    gamma = F(".0102")
    require(3*gamma < F(1, 2), "热时形状上端")
    previous_beta, previous_cost = F(1), 1+h
    for d, row in enumerate((
        (".58", ".975", "0", ".9881", "1.0001005"),
        (".33", "1.982", ".41", ".99405", "1.000101"),
    ), start=2):
        beta, b, zeta, p, cost = map(F, row)
        require(previous_cost < cost < F("1.00011"), "热迹相邻次数")
        require(previous_beta > beta and 1+d*beta-(d-1)*previous_beta > 2*zeta,
                "双倍率支出")
        require(1-(d*beta-zeta)*gamma > p > 3*gamma, "可选素数")
        require(d*p-cost > b and beta*b > F(".55"), "余类能量及接触斜率")
        previous_beta, previous_cost = beta, cost
    gain = 1+(1-3*previous_beta)*gamma-previous_cost
    require(gain == F(".000001"), "回传次数")
    require(3*(1-3*previous_beta*gamma)-previous_cost < b, "固定 u 的旧预算不能沿用")
    return rows


def larger():
    """独立核 LARGER (46)–(58)，包括乘幂误差、谱滤子、有限次归纳。"""
    h, small, upper, scale = F(".013"), F("1e-12"), F("1e-6"), 10**6
    require(2*h+288*upper < F(".027"), "扩大式原始频率粗界")
    require(h+256*upper < F(".0133") and h+32*upper < F(".0131"),
            "扩大式二阶和与方向")
    require(F(".0133")/2 < F(".007") and 3*F(".0131") < F(".04"),
            "扩大式点频率与线性值")
    require(h-(2*scale-1)*upper < -32*scale*small and 32*scale*small < F(".0001"),
            "第二组素数能量尾")
    require(1+F(".0133")-2*F(".007") == F(".9993"), "第二组素数高动量")
    require(1+F(".007")-(F(".9999")-2*F(".0131")) < F(".04"), "原始方向")
    require(32/two(55) < small, "紧形状反传")
    first = 1+(h+F(".0133"))/2
    require(first == F("1.01315") < F("1.014"), "一阶矩 Cauchy")
    require(first-F("1.5") < F("-.486"), "连续换角")
    require(F(".24")-h > F(".22") and F(".25")-F(".04") > F(".19"),
            "实形状和连续平均")
    require(first-2+2*F(".34") < F("-.306"), "离散换角")
    for deg, err in (("0", ".16"), (".04", ".12")):
        require(2*F(".09")-F(".0133") > F(err), "离散截尾")
        require(F(".30")-F(".09")-F(deg)-F(".04") > F(err), "离散平均")
        require(F(".30")-h > F(err), "归一 Ramanujan 费用")
    # 对数只需 2/3 < log2 < 1，π < 4，e < 3。
    require((two(60)-1)*small > 12 and F(".507")-1 < F("-.4"), "实格导数费")
    require(11*F(".03")*F(2, 3)-h > F(".20"), "动量尾中心差")
    require(F(".4")-3*F(".03")-h > F(".20"), "动量尾噪声")
    require(F(".16")-3*F(".005") > F(".14"), "Lagrange 放大")
    require(8*4*3*two(-200)/F(".004") < two(-185), "角度余项因子")
    require(F(".004")*185*F(2, 3)-h > F(".14"), "角度余项")
    require(min(F(".14")-2*F(".06"), F(".06")-F(".04")) > F(".019"),
            "角度小球")
    require(F(".019")-F(".0131") > F(".005") > 64*F("1e-6"), "角度素数下端")
    tiny = F("1e-10")
    for d, row in enumerate((
        (".99", ".986", "25", "4.5"), (".3333", "1.986", "2.534", "1.09315"),
    ), start=2):
        beta, b, _, _ = map(F, row)
        require(d*F(".9999")-(1+h+tiny/5) > b and beta*b > F(".6"),
                "扩大式方向和导数")
        require(1-d*beta*F("1e-5")-2*tiny > F(".9999"), "扩大式换轴热时长")
    rows = [filter_margin(*row, F("1e-5"), F("1.01301"), F(".0002"), F(".0002"))
            for row in ((".99", ".986", "25", "4.5"),
                        (".3333", "1.986", "2.534", "1.09315"))]
    require(rows[1][0] >= 626 and rows[1][2] >= 300, "扩大式滤子第三步余量")
    require((1-3*F(".3333"))*F("1e-5")-2*tiny == 8*tiny, "长宽比增长")
    require((1+7*tiny)*(1-5*tiny) > 1+tiny/5, "零幂步的严格余量")
    require(26_000_000*5*tiny == h, "有限次回传")
    return rows


def fejer():
    """对称三角权的系数恒等式及小整数方向的近似核查。"""
    require(F(".12")+F(".09") < F(".215"), "近似相位")
    require(F(".12")-F(".013") > F(".06"), "Fejér 平均")
    require(2-2*F(".335")-F("1.014") > F(".29"), "Fejér 换角")
    require(F(".215")-F(".09")-F(".04") > F(".06"), "竖直近似")
    checks = 0
    for bound in range(2, 33):
        poly = multiply([1]*bound, [1]*bound)
        require(poly[bound-1] == bound, "Fejér 常数项")
        weights = [F(poly[bound-1-p]+poly[bound-1+p], bound*(bound-1))
                   for p in range(1, bound)]
        require(sum(weights) == 1 and max(weights) == F(2, bound), "Fejér 实部权")
        for p in range(1, bound):
            require(weights[p-1] == F(2*(bound-p), bound*(bound-1)), "三角权")
    for nx, ny, n in product(range(1, 25), range(-37, 38), (2, 3, 4, 7, 11)):
        # 较大的坐标作分母，不预知方向的最简长度。
        x, y = (nx, ny) if abs(nx) >= abs(ny) else (ny, nx)
        v, u = min(((v, round(F(y*v, x))) for v in range(1, n+1)),
                   key=lambda vu: abs(vu[0]*y-vu[1]*x))
        require(abs(v*y-u*x)*n <= abs(x), "有限方向鸽巢")
        if x == ny and u == 0:
            require(abs(nx)*n <= abs(ny), "竖直方向")
        checks += 1
    return checks


def main():
    margins, smallest = budget()
    print(f"指数余量 {margins} 项，最小 {smallest}")
    print(f"异形对偶周期格 {dual_tori()} 组，Ramanujan 和 {arithmetic()} 组")
    print(f"斜周期网格 {radial()} 点，中央差分 1 至 32 阶核")
    interpolation()
    print("实插值恢复二阶系数，次数 2 至 18")
    print(f"横向非零行连通 {row_graph()} 个非零顶点")
    print(f"反向核查通过，实际指数 {negative_controls()} 超过误写的 128")
    print(f"平均压力五阶差分下端 {curvature()}，误差至多 64/10^15")
    for name, row in zip(("原稿第二层", "原稿第三层", "本稿第二层", "本稿第三层"),
                         power(), strict=True):
        print(f"{name}滤子三项余量下端，单位 10^-6，{row}")
    print(f"同轮 LARGER 两层滤子余量下端，单位 10^-6，{larger()}")
    print(f"Fejér 实部核及方向近似 {fejer()} 组")


if __name__ == "__main__":
    main()
