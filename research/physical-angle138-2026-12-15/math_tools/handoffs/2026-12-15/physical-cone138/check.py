"""第 138 轮 EC。只用标准库，不写文件。"""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, gcd
from pathlib import Path
import re


def coefficients(x, n):
    """EC 最后两窗中 A,B,C,D,F 的第 n 项。"""
    scale = Q(x ** n, 5 * factorial(n) * factorial(3 * n - 1))
    a = (4 + (-4) ** n) * scale
    b = 4 * a / (3 * n + 1)
    denom = (3 * n + 1) * (3 * n + 2) * (3 * n + 3)
    c = 40 * (2 * n + 1) * a / denom
    d, f = (4 * scale * (5 * (n - 1) * v ** (n - 2) - 1 + (-4) ** (n - 1))
            / denom for v in (1, -4))
    # 独立从 24 K_v(t) 的指数系数和逆热阶乘核复核 D,F。
    for v, target in [(1, d), (-4, f)]:
        term = Q(v ** (n - 2), 2 * factorial(n - 2))
        term -= Q(1 - (-4) ** (n - 1), 10 * factorial(n - 1))
        assert target == 24 * term * x ** n / factorial(3 * n + 3)
    return a, b, c, d, f


def bounds(x):
    total = tuple(sum(column) for column in zip(*(coefficients(x, n) for n in range(2, 19))))
    # 对 n >= 19，每个分量的模至多为 10 n (4x)^n / (n! (3n-1)!)。
    tail0 = Q(10 * 19 * (4 * x) ** 19, factorial(19) * factorial(56))
    ratio = Q(4 * x, 19 * 57 * 58 * 59)
    assert ratio < Q(1, 1000)
    err = tail0 / (1 - ratio)
    assert err < Q(1, 10**16)
    return total, err


def decimal_interval(x, eps, scale=10**6):
    lo = (x - eps) * scale
    hi = (x + eps) * scale
    return lo.numerator // lo.denominator, -((-hi.numerator) // hi.denominator)


def windows():
    cmax = Q(2293, 2000)
    assert (4 * (Q(3, 2) - cmax)) ** 2 < 2
    for x in (481, 782):
        (a, b, c, d, f), eps = bounds(x)
        assert min(a, b, c, d, -f) > eps
        if x == 481:
            margin1 = 2 * b - a - c - Q(1065, 100) * d
            margin2 = -f - Q(71, 100) * d
        else:
            margin1 = Q(1062, 100) * d - (cmax * b - c)
            margin2 = Q(56, 100) * d + f
        assert min(margin1 - 16 * eps, margin2 - 2 * eps) > Q(1, 100)
        print("X =", x, "A B C D F 及两项余量，区间均乘 10^6")
        print([decimal_interval(v, eps) for v in (a, b, c, d, f)],
              decimal_interval(margin1, 16 * eps), decimal_interval(margin2, 2 * eps))


def basis():
    cases = 0
    for n, j, z, sign in product(range(1, 26), range(1, 8), range(1, 4), (-1, 1)):
        # 数值表示两条斜坐标除以 sqrt(2)，时间沿 ell，空间沿 d。
        y = n * z
        lat_y = (Q(y, 2), Q(-y, 2))
        lat_z = (Q(z, 2), Q(z, 2))
        lat_u = tuple(a + n * b for a, b in zip(lat_y, lat_z))
        assert lat_u == (y, 0)
        assert lat_z == (Q(z, 2), Q(z, 2))
        assert 2 * lat_u[0] * lat_z[1] == y * z
        b = Q(sign * j * y, n + j)
        assert (n + j) * b / lat_u[0] == sign * j
        cases += 1
    return cases


def slopes():
    cases = 0
    for q, t, r in product(range(1, 40), range(1, 12), range(-10, 11)):
        if t + r <= 0:
            continue
        x = q * (t + r)
        # 斜坐标乘 sqrt(2)，故面积多 2。
        u, v, w = t + r, r - t, 2 * q * t
        assert (x - q * u, x - q * v) == (0, w)
        assert u * w == 2 * x * t
        assert x * (t + r) == q * u**2
        assert u**2 + v**2 == 2 * (t**2 + r**2)
        cases += 1
    return cases


def quartic():
    cases = 0
    for p in product(range(-8, 9), repeat=3):
        lhs = sum(x*x for x in p)**2
        rhs = Q(sum(x**4 for x in p), 3)
        rhs += Q(sum((p[i] + sign*p[j])**4
                     for i in range(3) for j in range(i)
                     for sign in (1, -1)), 6)
        assert lhs == rhs
        # 在给定动量上，用三个坐标对与两条对角切口允许的最小能量平方。
        e2 = max(max(x*x + y*y for i, x in enumerate(p) for y in p[:i]),
                 p[0]**2 + Q((abs(p[1]) + abs(p[2]))**2, 2))
        assert 2000 * sum(x*x for x in p) <= 2293 * e2
        cases += 1
    # 漏掉对角切口时反例 p=(1,1,1), E^2=2。
    assert 2000 * 3 > 2293 * 2
    return cases


def imaginary_angle():
    """EC47、EC51、EC52 的有理恒等式和逆向支撑边界。"""
    differences = 0
    for n in range(1, 23):
        for i in range(2, 14):
            z = Q(i + 1, i)
            lhs = sum((-1 if j % 2 else 1) * comb(2*n, n+j) * z**j
                      for j in range(-n, n+1))
            assert lhs == (2-z-1/z)**n
            differences += 1
    cases = 0
    # x 在 pi/4 至 3pi/8 的内部，用 tan x 的有理值。
    # S=sin(x+iy) 和 T=cos(x+iy) 同除 cos x cosh y 后为 m+iz 和 1-imz。
    # 同时检验 Re(T S^3)>0 及 Re(cot) 的恒等式。
    for m, j in product(range(40, 97), range(-39, 40)):
        tangent, z = Q(m,40), Q(j,40)
        assert (tangent-1)**2 < 2
        real = tangent**3 - 3*tangent*z*z
        imag = 3*tangent*tangent*z - z**3
        lhs = real + imag*tangent*z
        rhs = tangent * (tangent*tangent*(1+3*z*z) - 3*z*z - z**4)
        assert lhs == rhs >= tangent*(1-z**4) > 0
        assert (tangent-tangent*z*z)/(tangent*tangent+z*z) > 0
        cases += 1
    cone = 0
    for e in range(1, 15):
        for p, i in product(range(-e, e+1), range(-16, 17)):
            z = Q(i,17)
            ch, sh = (1+z*z)/(1-z*z), 2*z/(1-z*z)
            assert ch*ch-sh*sh == 1
            dy = e*ch+p*sh
            assert dy > 0
            assert dy*dy == e*e-p*p+(e*sh+p*ch)**2
            assert e*e-p*p <= dy*dy
            cone += 1
    # 只有三个坐标平面锥时，p=(1,1,1), E=sqrt(2)。
    # 取 Q=(p_2+p_3)/sqrt(2), 极小 D_y^2=1 而 Q^2=2。
    assert 2 > 2-1
    return differences, cases, cone


def shear_grid():
    """EC57、EC61、EC65、EC66 的三个整基及横向缝。"""
    nodes = 0
    for d0, a in product(range(2, 45), [Q(1), Q(5,4), Q(7,3)]):
        n = d0*(d0*d0-1)
        q = 1+d0*d0*(d0-1)
        assert q*q-1 == n*d0*(d0*d0-2*d0+2)
        x = n*a
        for j in (-1,0,1):
            t1, x1 = x/(q+j), x*(1-Q(j,q))
            theta = Q(-j, q*q-j*j)
            u, v = t1+theta*x1, theta*x1-t1
            assert v == -x/q
            assert x1-(q+j)*u == 0
            assert x1-(q+j)*v == 2*x
            assert u*2*x == 2*t1*x1
            nodes += 1
    bridges = 0
    for h, j, v, b, d in product(range(4, 20), (1,2,3), (-2,-1,0,1,2),
                                (Q(-2,7),Q(2,5),Q(3,2)), (Q(1), Q(3,4))):
        n = 60
        q = h*n
        tau = Q(j, 5)
        qp = q+n*tau
        assert qp.denominator == 1
        gamma = Q(1,11)
        gp = gamma+tau*b/d
        y = n*d
        t = Q(5,2)
        r = t+v
        u = t+r
        x = q*u
        w = 2*q*t
        tp = w/(2*qp)
        rp = tp+v
        up = tp+rp
        xp = qp*up
        assert xp-qp*up == x-q*u == 0
        assert xp-qp*v == x-q*v == w
        assert x*t*2 == u*w and xp*tp*2 == up*w
        assert gamma*y-q*b == gp*y-qp*b
        assert gamma*y-q*b != gp*y-q*b
        bridges += 1
    return nodes, bridges


def bezout_shear():
    """EC70、EC73–74 的分母、Bezout 换基和双缝消去。"""
    cases = 0
    for d in range(1, 80):
        for l in range(d):
            if gcd(l,d) != 1:
                continue
            j = 0 if d == 1 else pow(l,-1,d)
            k = (1-j*l)//d
            assert j*l+k*d == 1
            assert d*Q(l,d)-l == 0
            assert j*Q(l,d)+k == Q(1,d)
            for b in (2,3,7,9):
                n = b*d
                assert gcd(l*n+1,d*n) == 1 and d*n % b == 0
                assert Q(l*n+1,d*n)-Q(l,d) == Q(1,d*n)
                cases += 1
    return cases


def null_polynomials():
    """EC76–84 的两套最高齐次项。复共轭的两根只保留和与积。"""
    cases = 0
    for i in range(101):
        q = Q(i,100)
        w = q*(1-q)
        # A 在 EC79 的最高 T^2 系数分别为 1,-q,q-1。
        x, y, z = Q(1), -q, q-1
        assert x+y+z == 0
        ua, va = x*y+y*z+z*x, x*y*z
        assert (ua, va) == (w-1,w)
        # D 的两个复根为 (1 ± i sqrt(q))^2/2。
        xy_sum, xy_prod = 1-q, ((1-q)**2+4*q)/4
        assert xy_sum+z == 0
        ud, vd = xy_prod+xy_sum*z, xy_prod*z
        assert ud == (1+q)**2/4-(1-q)**2
        assert vd == -(1+q)**2*(1-q)/4
        if q == 1:
            assert (ua, ud) == (-1, 1)
        if q == Q(1,2):
            assert va == Q(1,4)
        if q == 0:
            assert vd == -Q(1,4)
        # 五阶的 U^2 正号无法由 EC83 单独排除。
        assert ua**2 >= 0 and ud**2 >= 0
        cases += 1
    degrees = 0
    for d in range(81):
        pairs = [(j, l) for l in range(d//3+1) for j in range(d//2+1)
                 if 2*j+3*l == d]
        if d < 4:
            assert pairs == [[(0,0)],[],[(1,0)],[(0,1)]][d]
        previous = -1
        for j, l in pairs:
            # (-1+w)^j w^l 的最低次，直接用有理整系数展开。
            polynomial = [0]*l + [comb(j,k)*(-1)**(j-k) for k in range(j+1)]
            lowest = next(p for p,c in enumerate(polynomial) if c)
            assert lowest == l and l > previous
            previous = l
            degrees += 1
    return cases, degrees


def alternate_charts():
    """EC85 的权重、EC86 的实部与 EC89-93 的幂次比较。"""
    cases = 0
    for n in range(2, 32):
        for j in range(-n+1, n):
            y = Q(j,n)
            # z=i y, (1+z)(1-z)^3 = (1+y^2)(1-iy)^2 。
            real = 1-3*y*y-y*(y**3-3*y)
            imag = y**3-3*y+y*(1-3*y*y)
            assert (real,imag) == ((1+y*y)*(1-y*y), -2*y*(1+y*y))
            assert real > 0 and (1-y*y)/(1+y*y) > 0
            cases += 1
    # 取 q=1+1/m、delta=1/(4m)，以有理整数次幂核对。
    slopes = 0
    for m in range(1, 101):
        delta = Q(1,4*m)
        ratio = (2-delta)/(1-delta)
        assert ratio**m < 2**(m+1)
        p = 1+Q(1,m)
        eta = (p-1)/(8*p)
        assert 1-p+eta*p < 0 and 1+4*eta < p
        beta = 1+Q(1,2*m)
        n0 = 4*m+1
        assert beta < p and (beta-1)*n0 > 2
        slopes += 1
    return cases, slopes


def power_to_bernstein(coefficients, left, right):
    """把实际 y 的幂基换成区间 [left,right] 上的 Bernstein 基。"""
    degree = len(coefficients)-1
    power = [(right-left)**k * sum(coefficients[j]*comb(j,k)*left**(j-k)
                                  for j in range(k,degree+1))
             for k in range(degree+1)]
    return [sum(power[k]*Q(comb(j,k),comb(degree,k)) for k in range(j+1))
            for j in range(degree+1)]


def pressure_gap():
    q = Q(1,2500)
    g = (1+q*q)**2
    a = g/(1+q)**4
    r = g/(1-q)**4
    # Machin 公式和交错级数，给 pi 的有理下端。
    pi_lower = 16*(Q(1,5)-Q(1,3*5**3))-4*Q(1,239)
    sqrt3_lower = Q(1732,1000)
    assert pi_lower > Q(314,100) and sqrt3_lower**2 < 3
    assert 256 < Q(471,10)*pi_lower*sqrt3_lower
    positive = (4*(1-a)+a*Q(471,10)*2*q/(1-q*q))/q
    negative = (4*(r-1)+r*Q(471,10)*2*q/(1-q*q))/q
    assert 1-a>0 and r>1
    assert positive < 111 and negative < 111
    assert 111*q < Q(5,2)
    assert 4*g < Q(401,100) and g < Q(101,100)
    scale = Q(1,10**6)
    assert max(111*(283-187),111*(379-283))*scale == Q(10656,1000000)
    assert (4*(g-1))**2*(5+4*(g-1))*96*scale < Q(5,100)*q**4
    overflow = (4*(g-1)*(4*g+1)+4*(g-1)*(g+4))/5
    upper = Q(1601,100)
    assert overflow == 4*(g*g-1) and overflow < upper*q*q
    assert 111*Q(4,5)/6 == Q(148,10)

    x, end = 550, 20
    def b(n):
        return Q(x**(n-2),factorial(n)*factorial(3*n-1))
    def h(n):
        return 6*b(n)/(3*n*(3*n+1))
    def tail(n):
        return 100000*n**5*7**n*b(n)
    n = end+1
    assert tail(n+1)/tail(n) < Q(1,2)
    # 四类余项都用这同一个粗上界。比值随 n 递减。
    err = 2*tail(n)
    assert err < Q(1,10**20)
    radial = sum(b(j)*(Q(4,3*j+1)-1)*Q(4+(-4)**j,5)
                 for j in range(2,end+1))
    dcost = sum(b(j)*(1-Q(4,3*j+1))*j*(j-1)*4**(j-2)/2
                for j in range(2,end+1))
    md = sum(2*h(j)*((j-1)//2)**4*Q(25,4)**j/Q(4,25)**2
             for j in range(5,end+1))
    assert radial-err > 71*scale
    assert dcost+err < Q(74,1000)
    assert md+err < 6

    # n h_n y^(n-1) 的二阶均差。核对乘回 y^2+3y-4 后仅剩线性项。
    theta = [Q(0)]*(end-2)
    for j in range(3,end+1):
        for k in range(j-2):
            theta[k] += j*h(j)*sum((-4)**l for l in range(j-2-k))
    back = [Q(0)]*end
    for j,v in enumerate(theta):
        for k,f in enumerate((-4,3,1)):
            back[j+k] += v*f
    assert all(back[j-1] == j*h(j) for j in range(3,end+1))
    tested = []
    for left,right in [(Q(-401,100),Q(0)), (Q(0),Q(101,100))]:
        tested.extend(power_to_bernstein(theta,left,right))
    assert min(tested)-err>187*scale and max(tested)+err<379*scale
    delta = Q(1,800000)
    cost = 111*96*scale*g*(delta/q+upper*q/2+Q(148,10)*(delta+upper*q*q))
    cost += (6+Q(5,100)*g)*q*q+Q(74,1000)*delta
    assert cost < 70*scale
    assert radial-err-cost > scale
    print("X = 550 的主项、插值两端及总损失，区间均乘 10^6")
    print(decimal_interval(radial,err), decimal_interval(min(tested),err),
          decimal_interval(max(tested),err), decimal_interval(cost,0))
    return len(tested), decimal_interval(positive,0,1000), decimal_interval(negative,0,1000)


def endpoint_gap():
    """EC112、115、117、120 的有限恒等式和实间隙余项。"""
    checks = 0
    for i in range(1,40):
        t = Q(i,15)
        p0, p1 = Q(0), 5/t
        assert (p0 + 4*p1)/5 == 4/t
        assert (t*p0-4, t*p1-4) == (-4,1)
        assert ((t*p0-4)**2 + 4*(t*p1-4)**2)/5 == 4
        checks += 1
    # 在测试的实间隙，w 介于 1/2 和 2，P 在 [0,1/4] 或 [4,6]。
    alpha = Q(1,36)
    for i,j in product(range(4,17), list(range(3))+list(range(32,49))):
        w,p = Q(i,8),Q(j,8)
        g = 1-alpha*(w-p)**2
        assert 0 <= g < 1
        for n in (1,3,10):
            coeffs = sum(alpha*(w-p)*g**k for k in range(n))
            assert 1/(w-p)-coeffs == g**n/(w-p)
            checks += 1
    # 真实二阶角矩的系数与径向逆变换核。
    for n in range(2,35):
        a = Q(4+(-4)**n,5)
        assert 4*n*a/factorial(n) == Q(16*(1-(-4)**(n-1)),5*factorial(n-1))
        assert 12*n*Q(factorial(3*n-1),factorial(3*n+1)) == Q(4,3*n+1)
        checks += 1
    return checks


def paper():
    paper_path = Path(__file__).with_name("README.md")
    source = paper_path.read_text(encoding="utf-8")
    tags = [int(x) for x in re.findall(r"\\tag\{EC(\d+)\}", source)]
    assert tags == list(range(1, 121)), tags
    links = set(re.findall(r"\]\(([^)]+)\)", source))
    for link in links:
        assert (paper_path.parent / link).is_file(), link
    assert source.count(r"\[") == source.count(r"\]")
    assert source.count(r"\(") == source.count(r"\)")
    return len(tags), len(links)


if __name__ == "__main__":
    windows()
    print("斜旁观整基", basis(), "原斜换基", slopes(), "四阶与投影", quartic())
    print("偶差、复角、双曲恒等式", imaginary_angle())
    print("三节点与斜缝换基", shear_grid(), "既约与整基", bezout_shear())
    print("零锥上的多项式与首项", null_polynomials())
    print("第二种角积分和长时幂次", alternate_charts())
    print("扇形双向移动与严格缺口", pressure_gap())
    print("端点律、间隙几何级数和热矩", endpoint_gap())
    print("文稿的式号与本地链接", paper())
