"""第 92 轮相容热谱。只用整数和分数复算轮廓增量的下界。"""

from fractions import Fraction as F
from math import comb, factorial, isqrt


SCALE = 10**22
B_LO = F(42065, 10000)
B_HI = F(42066, 10000)
PI_LO = F(31415926, 10**7)
PI_HI = F(31415927, 10**7)
RHO = F(4, 3)
P = RHO + F(1, 100000)
B = 3 - RHO - F(2, 100000)
S = F(8001, 10000)
D_MAX = F(9001, 5000)


def down(x):
    return F(x * SCALE // 1, SCALE)


def up(x):
    return -down(-x)


def sqrt_lo(x):
    assert x > 0
    return F(isqrt(x * SCALE**2 // 1), SCALE)


def cbrt_lo(x):
    assert x > 0
    n = x * SCALE**3 // 1
    i = 1 << ((n.bit_length() + 2) // 3)
    while True:
        j = (2 * i + n // (i * i)) // 3
        if j >= i:
            assert i**3 <= n < (i + 1)**3
            return F(i, SCALE)
        i = j


def atan_bounds(d, n):
    assert n % 2 == 0
    lo = sum(F((-1)**k, d**(2*k+1) * (2*k+1)) for k in range(n))
    return lo, lo + F(1, d**(2*n + 1) * (2*n+1))


def check_constants():
    """贝塔积分在 1/2 分开，两项都以正项展开。"""
    a, b = atan_bounds(5, 12)
    c, d = atan_bounds(239, 4)
    assert PI_LO < 16*a - 4*d < 16*b - 4*c < PI_HI
    left, right = F(3), F(2)
    sum_l = sum_r = F(0)
    for n in range(40):
        sum_l += left
        sum_r += right
        left *= F(2*n+1, 4*n+4) * F(3*n+1, 3*n+4)
        right *= F(3*n+2, 6*n+6) * F(2*n+1, 2*n+3)
    t = F(1, SCALE)
    u, v = cbrt_lo(F(1, 2)), sqrt_lo(F(1, 2))
    bl = sum_l*u + sum_r*v
    bh = (sum_l+2*left)*(u+t)+(sum_r+2*right)*(v+t)
    assert B_LO < bl < bh < B_HI
    h_lo = (B_LO / PI_HI)**4/3
    h_hi = (B_HI / PI_LO)**4/3
    assert F(1071, 1000) < h_lo < h_hi < F(1072, 1000)
    assert F(7852, 10000) < 4*B_LO/(3*PI_HI)-1
    assert 4*B_HI/(3*PI_LO)-1 < F(7854, 10000)
    assert P / B < S and 1+S < D_MAX
    assert F(4, 3)**4 * (3*S) > F(8, 5)**4
    for j in (2, 3):
        assert j*F(999998, 1000000)-P-(B-3+j) >= F(4, 10**6)
    # 第二步的实竖线
    b2 = B-1
    assert F(99,100)*b2 > F(3,5)
    assert (F(95,100))**100 < F(1,100)
    assert 94*b2 > 15
    assert 4*F(95,100)*b2*F(999,10) > (15+b2)**2
    assert 15 > 9*PI_HI/2 + F(1,100)
    for z in (F(1,2), P):
        assert 81*(2*z/100) > (z+F(1,100))**2
    # 式 (14) 的小角对数下端
    assert F(1,2)+1/(128*(1-F(1,32))) < F(51,100)


def check_poisson(rate=300, top=300):
    """
    在每段 [v,w] 上选择固定外半径 R 和角 theta。
    选取这些参数不需要验最优性。每段都直接核验其可用性。
    """
    v = F(1, 40)
    root = cbrt_lo(1/(1+v*v))
    om = down(2*v*root**2/B_HI)
    integral = F(0)
    count = 0
    while v < top:
        w = up(v + v/rate)
        q = 1+v*v
        sqrt_q = sqrt_lo(q)
        radius = up(F(8,25) + F(17,25)/sqrt_q)
        assert 0 < radius < 1
        A = down(radius * sqrt_q)
        assert A > 1
        inv = 1/(1-radius**2)
        cr = up(F(51,100) * (1+8*inv)/9)
        theta = down(min(F(9,50), om/(1+6*cr)))
        # 上式只是选点，下面直接检查每段的下界。
        assert 0 < theta <= F(9,50)
        assert 4*theta/3 < sqrt_lo(1-radius**2) * (F(1,4)+theta/3)
        c = down(1-cr*theta**2)
        assert c > 0 and c**3 > radius
        phase = down(1-theta**2/2 + om*(theta-theta**3/6))
        assert phase > 1
        ray = sqrt_lo(sqrt_lo(c**3*phase)) - 1
        outer = down((3*cbrt_lo(1/A)+A)/4) - 1
        gain = min(ray, outer)
        assert gain > 0
        root_w = cbrt_lo(1/(1+w*w))
        f = down(gain*root_w)
        integral += down(f*(1/v-1/w))
        om += down(2*(w-v)*root_w**2/B_HI)
        count += 1
        v = w
    value = 2*integral/PI_HI
    target = 3/(2*B_LO)-2/(PI_HI*D_MAX)
    print("积分段数", count)
    print("Poisson 系数下界的 10^12 倍下整", value*10**12//1)
    print("所需系数上界的 10^12 倍上整", -(-target*10**12//1))
    assert value > F(302,100000) > F(300,100000) > target
    return value


def check_triangle():
    """热时间平均用的贝塔函数，有理包围及严格门槛。"""
    a, b = atan_bounds(5, 24)
    c, d = atan_bounds(239, 8)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    # B(1/4, 1/2)，左右各积到 1/2 的非负幂级数
    left, right = F(4), F(2)
    sl = sr = F(0)
    for n in range(65):
        sl += left
        sr += right
        left *= F(2*n+1, 4*n+4) * F(4*n+1, 4*n+5)
        right *= F(4*n+3, 8*n+8) * F(2*n+1, 2*n+3)
    u, v = sqrt_lo(sqrt_lo(F(1,2))), sqrt_lo(F(1,2))
    eps = F(2,SCALE)
    assert u**4 <= F(1,2) < (u+eps)**4
    assert v**2 <= F(1,2) < (v+eps)**2
    beta_lo = sl*u+sr*v
    beta_hi = (sl+2*left)*(u+eps)+(sr+2*right)*(v+eps)
    rho_lo = 3*pi_lo/beta_hi
    rho_hi = 3*pi_hi/beta_lo
    prec = 10**12
    lo, hi = rho_lo*prec//1, -(-rho_hi*prec//1)
    assert lo == 1797210352103 and hi == lo+1
    print("三角形普通迹充分幂门槛的 10^12 倍上下整", lo, hi)
    # 给 1.797 一套具体选择。A(r)-A(1/4) 由导数上端支付。
    # A'(r) 模 ≤ (1/r² + 2)/(π) * 2，于 .24 ≤ r ≤ 1/4。
    rho, mu = F(1797,1000), F(1,10**6)
    p = rho+mu
    gamma = F(1,3)-F(1,10**7)
    eps = F(1,10**10)
    assert eps < mu/2000 and F(3333,10000) < gamma < F(1,3)
    assert F(99,199) > F(49,100)
    assert 2*(F(25,6)**2+2)/pi_lo < 13
    margins = []
    for j, r, a_hi in [
        (2, F(99,199), F(50,49)),
        (3, gamma/(1+gamma), beta_hi/pi_lo+13*(F(1,4)-gamma/(1+gamma))),
    ]:
        assert F(24,100) < r < F(1,2)
        b = j-rho-2*mu
        assert j*(1-300*eps) > p+b
        s = p/b+mu
        d = 1+s+mu
        assert s>1 and d<2*s and b*d<4
        margin = d-(d-1)*a_hi
        assert margin > F(1,10000)
        margins.append(margin*prec//1)
    print("1.797 下两步法导数余量下界的 10^12 倍下整", *margins)
    # 反向标尺。r=1/4, ρ=1.798 的首阶系数已严格为负。
    rho_bad = F(1798,1000)
    assert rho_bad*beta_lo > 3*pi_hi
    # f=1 时，底边的法导数最小值只能在中点。
    # r=1/4 下其四次幂与中点值之比为 (1-x²)^(-1)。
    for k in range(-999,1000):
        x=F(k,1000)
        assert 1/(1-x*x) >= 1
    return lo, hi


def check_rank():
    """秩不变版的截断二项级数，以及有号两列的指数反例。"""
    for n in range(1,101):
        # 截断正项在 z=3/4 端点，另验幂基系数绝对值和
        coeff = [comb(n+j-1,j) for j in range(n+1)]
        assert sum(coeff) == comb(2*n,n)
        assert sum(u*2**j for j,u in enumerate(coeff)) <= 8**n
        poly = sum(F(u,4**j) for j,u in enumerate(coeff))
        assert 0 < 1-F(3,4)**n*poly <= F(3,4)**n
        # 反例的误差与两端比较系数，均不需要浮点指数
        w = F(1,2**(6*n))
        eta = 4**n*w*w
        assert 8*w < 1 and eta/w == F(1,16**n)
        assert sum(comb(comb(n,j),2) for j in range(1,n+1)) <= 4**n//2
        assert (4*w*F(15,16)**n+6*eta)/4 <= 3*w*F(15,16)**n
        assert F(4,256)*F(255,256)**n/(3*F(15,16)**n) == F(1,192)*F(17,16)**n
    # log 8 < 2.1, 调和测度 > 1/5，尾和引理指数余量
    assert sum(F(21,10)**j / factorial(j) for j in range(8)) > 8
    assert 2/(3*PI_HI)>F(1,5)
    assert F(1,5)-F(21,200)-F(15,2000)>F(1,20)
    assert F(1,80)-F(5,3*2000)>F(1,100)
    assert 2*10**7//100**2 == 2000
    # (K5) 允许任意固定倍秩的反向检验
    tau = F(1,32)
    assert tau**2/2-tau/16 == -F(3,2048)
    assert sum(F(7,2)**j / factorial(j) for j in range(10)) > 32
    assert -1+tau**2/2+F(7,32) < -F(3,4)
    assert 16*F(3,2048)>F(2,100)
    lo = sum(F(1,factorial(j)) for j in range(9))
    hi = lo+F(2,factorial(9))
    u_hi = (1/lo+1/lo**2)/2
    d_lo = (1/hi-1/lo**2)/2
    assert (1+u_hi)/d_lo < 13
    assert F(1,1)/hi**2 - tau**2/(2*lo)>0
    print("固定秩截断和线性误差反例核验的最大 n", 100)


if __name__ == "__main__":
    assert __debug__
    check_triangle()
    check_rank()
    check_constants()
    check_poisson()
