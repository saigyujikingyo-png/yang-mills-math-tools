#!/usr/bin/env python3
"""138 轮 AM 稿。只读标准库复算，所有比较都用整数或有理数。"""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import comb as C, factorial as fac, lcm
import re
from pathlib import Path


checks = 0


def require(condition, *data):
    global checks
    checks += 1
    if not condition:
        raise AssertionError(data)


def rising(a, k):
    b = 1
    for j in range(k):
        b *= a + j
    return b


def as_interval(x):
    return x if isinstance(x, Interval) else Interval(Q(x), Q(x))


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        if self.lo > self.hi:
            raise ValueError("空区间")

    def __add__(self, other):
        b = as_interval(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = as_interval(other)
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = as_interval(other)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError
        return self * Interval(Q(1)/b.hi, Q(1)/b.lo)

    def __rtruediv__(self, other):
        return as_interval(other) / self

    def __pow__(self, k):
        if k < 0:
            return (1 / self)**(-k)
        p = (self.lo**k, self.hi**k)
        if k and not k % 2 and self.lo <= 0 <= self.hi:
            return Interval(Q(0), max(p))
        return Interval(min(p), max(p))

    def inside(self, low, high):
        require(Q(low) < self.lo <= self.hi < Q(high), low, high, self.round(22))

    def round(self, digits=36):
        d = 10**digits
        return Interval(Q(self.lo*d//1, d), Q(-((-self.hi*d)//1), d))


def symmetric(r):
    return Interval(-Q(r), Q(r))


def bernstein_test(values, strict=True, depth=0):
    """输入 Bernstein 系数同乘任意正因子的整数行。"""
    m = min(values)
    require(depth <= 65, depth)
    if m > 0 or (not strict and m == 0):
        return 1, depth
    require(min(values[0], values[-1]) >= int(strict), depth, '端点非正')
    n = len(values) - 1
    left = [values[0] << n]
    right = [values[-1] << n]
    row = values
    for j in range(n-1, -1, -1):
        row = [x+y for x, y in zip(row, row[1:])]
        left.append(row[0] << j)
        right.append(row[-1] << j)
    l, dl = bernstein_test(left, strict, depth+1)
    r, dr = bernstein_test(right[::-1], strict, depth+1)
    return l+r, max(dl, dr)


def positive(coeffs, a, b):
    """区间 [a,b] 非负，按幂次各取下端，用整数核验严格正。"""
    a, b = Q(a), Q(b)
    require(0 <= a < b)
    coeffs = [as_interval(c).lo for c in coeffs]
    n = len(coeffs)-1
    shift = [sum(C(j,k)*a**(j-k)*coeffs[j] for j in range(k,n+1))
             * (b-a)**k / C(n,k) for k in range(n+1)]
    d = lcm(*(c.denominator for c in shift))
    row = [int(d*c) for c in shift]
    values = [sum(C(i,j)*row[j] for j in range(i+1)) for i in range(n+1)]
    return bernstein_test(values)


def derivative(coeffs):
    return [i*coeffs[i] for i in range(1, len(coeffs))]


def reflect(coeffs):
    return [(-1)**j*x for j, x in enumerate(coeffs)]


def hyper(n, d, j):
    if j < 0 or 2*j > n:
        return Q(0)
    return Q(fac(n), 4**j*fac(j)*fac(n-2*j)) / rising(n-Q(d-1,2), j)


def M(n, j):
    return Q(fac(2*j+1)*C(2*n+j-1, j), rising(3*n, 2*j))


def coefficients():
    for n in range(2, 30):
        for j in range(n+1):
            # (a+b)^(n-2l) (4ab)^l 的 a^(n-j)b^j 项
            s = sum(C(n-2*l,j-l)*4**l*hyper(n,1,l)
                    for l in range(min(j,n-j)+1))
            require(C(3*n-2,n-1)*s == C(n,j)*C(3*n-2,2*n-j-1))
        for j in range(n//2+1):
            require(hyper(n,3,j)*(n-1) == (n-1+j)*hyper(n,1,j))
            require(hyper(n,2,j)*rising(n-Q(1,2),j)
                    == hyper(n,3,j)*rising(n-1,j))
            for d in (1,2,3):
                require(4*(j+1)*(j+n-Q(d-1,2))*hyper(n,d,j+1)
                        == (2*j-n)*(2*j+1-n)*hyper(n,d,j))
        g1 = sum(hyper(n,1,j) for j in range(n//2+1))
        g2 = sum(hyper(n,2,j) for j in range(n//2+1))
        require(g1*C(3*n-2,n-1)*2**n == C(4*n-2,2*n-1))
        require(g2 == Q(fac(2*n-2)**2 * 2**(3*n-3),
                        4**(n-1)*fac(n-1)*fac(3*n-3)))
        for j in range(10):
            # 直接积分轴向密度多项式，积分 q^(2j) (1-q²)^(n+l-1)
            s = sum(hyper(n,1,l)*fac(n+l-1)/rising(j+Q(1,2), n+l)
                    for l in range(n//2+1))
            require(s*Q(2*fac(3*n-1),8**n*fac(n-1)*fac(2*n-1))
                    == M(n,j)/(2*j+1))
    for d in (1,2,3):
        beta = Q(d-1,2)
        for j in range(1, 43):
            r = 1+Q(j,43)
            w = (r*r-1)/3
            h = w*(1-w)
            g = Q(3,2)/(r+1)/(r+2)
            dg = -g*(1/(r+1)+1/(r+2))*Q(3,2)/r
            k = (beta*r-1)*g/r**2
            dk = k*(beta/(beta*r-1)-2/r-1/(r+1)-1/(r+2))*Q(3,2)/r
            B = beta + 3*w/2
            require(h*g*g+(1+w)*g == Q(1,4))
            require(2*h*g+1+w == r)
            require(r*k + h*dg - B*g + Q(1,4) == 0)
            V = h*(dk+k*k)-B*k
            target = ((5-r)*(r-1)/(4*r**4),
                      (2-r)*(11*r-10)/(16*r**4),
                      -5*(r-1)**2/(4*r**4))[d-1]
            require(V == target)
    print("反演系数、球矩与微分方程的有理恒等式通过")


def centre_certificates():
    X, N = 150**4//3, 135
    for d, a, b in ((0,8,3),(1,37,10),(2,4,1)):
        def denominator(n):
            return (2*n-1)*fac(3*n-3) if d == 2 else fac(3*n-1-d)
        common = lcm(*(denominator(n) for n in range(2,N+1)))
        terms = [0,0] + [(a+b*(-4)**n)*X**n*fac(N-n)*(common//denominator(n))
                         for n in range(2,N+1)]
        row = [sum(C(i,j)*terms[j] for j in range(2,i+1))
               for i in range(N+1)]
        require(row[0] == row[1] == 0 and row[2] > 0)
        require(4*X < (N+2)*(3*N+1)*(3*N+2)*(3*N+3))
        print(f"{d} 维有限段的 Bernstein 终段数、深度", bernstein_test(row, False))
    require(sum(Q(9**j,fac(j)) for j in range(17)) > 8000)
    require(Q(841,1000)**4 > Q(1,2))
    # 高斯余项与被删的两尾
    require(Q(29,25)**2 > Q(4,3))
    require(Q(29,25)/2*(Q(4,3)+Q(16,9)+Q(80,81)) < Q(5,2))
    require(Q(29,25)*(Q(2,3)+Q(20,9)+Q(125,72)) < 6)
    require(1-Q(5,300)-(8+Q(5,300))*Q(10,8000) > Q(97,100))
    require(Q(841,1000)+Q(6,150)+(4+Q(5,300))*Q(10,8000) < Q(89,100))
    require((Q(8,3)*Q(97,100))**2 > 8*Q(89,100)**2)
    require(Q(37,10)*Q(97,100) > 4*Q(89,100))
    require(89**2 < 8000 and Q(71,10)**2 > 50)
    require(Q(29,25)+8*Q(71,890) < 2)
    require(Q(29,25)+4*Q(71,890) < Q(3,2))
    require(21**2*8 < 60**2)
    require(Q(25*6*13,8000**11) < Q(1,10000))
    require(3*4*(Q(97,100)-Q(89,100)) > Q(60,150)+Q(1,10000))
    print("复高斯、鞍点误差、二维中心积分估计通过")


def examples():
    for law,d,x in ((((8,1),(3,-4),(16,Q(1,4))),1,570),
                    (((37,1),(10,-4),(6,Q(1,2))),2,450)):
        require(sum(p*y for p,y in law) == 0)
        def coeff(n):
            if d == 1:
                return Q(2*C(4*n-2,2*n-1), 16**n*fac(n)*fac(3*n-2))
            return Q(1, (2*n-1)*fac(n)*fac(3*n-3))
        mass = sum(p for p,y in law)
        value = sum(coeff(n)*x**n*sum(p*y**n for p,y in law)
                    for n in range(2,26))/mass
        tail = 2*Q((4*x)**26,fac(26)*fac(3*26-3))
        require(8*x < 27*75*76*77)
        require(value+tail < -1)
        print(f"{d} 维中心反例，负值严格介于", value//1, "和", value//1+1)
    for y in (Q(1),Q(-4)):
        require(y**4 + 3*y**3 == 4*y*y)


@cache
def kcoeff(n):
    return Q(12,fac(n)*fac(n-2)*fac(2*n-1))


KMAX = 28
KERR = Q(1,10**45)


def kernel(x,y,ix=0,iy=0):
    # 0<=x<=60，|y|<=4，所有总阶不超过 2 的导数。
    out = Q(0)
    for n in range(2+ix,KMAX+1):
        out += (kcoeff(n)*rising(n-1-ix,ix)*rising(n+1-iy,iy)
                * x**(n-2-ix) * y**(n-iy))
    return (out + symmetric(KERR)).round()


def T(x,a):
    # (a K(x,1)+K(x,-a))/(1+a) 及两阶偏导
    f = [kernel(x,1,j) for j in range(3)]
    g = [kernel(x,-a,j) for j in range(3)]
    A = [(a*f[j]+g[j])/(1+a) for j in range(3)]
    B = [(f[j]-kernel(x,-a,j,1)-A[j])/(1+a) for j in range(2)]
    D = (kernel(x,-a,0,2)-2*B[0])/(1+a)
    return tuple(z.round() for z in (*A,*B,D))


def root_data(x,a):
    u, ux, uxx, ua, uxa, uaa = T(x,a)
    v, vx, vxx, *_ = T(x,4)
    F = u-v+(4-a)*ua
    G = vx*u-v*ux
    Fx = ux-vx+(4-a)*uxa
    Fa = (4-a)*uaa
    Gx = vxx*u-v*uxx
    Ga = vx*ua-v*uxa
    return F,G,Fx,Fa,Gx,Ga,u,v


def optimum():
    n = KMAX+1
    require(2*n*n*kcoeff(n)*16*240**(n-2) < KERR)
    require(4*240 < (n+1)*(n-1)*(2*n)*(2*n+1))
    x0 = Q('55.89599781851186983106182543')
    a0 = Q('2.67765647291575686493732269')
    h = Q(1,10**19)
    x,a = x0+symmetric(10*h), a0+symmetric(h)
    f0,g0,*_ = root_data(x0,a0)
    f0.inside(-h/1000,h/1000)
    g0.inside(-h/1000,h/1000)
    _,_,fx,fa,gx,ga,u,v = root_data(x,a)
    fx.inside('-.020','-.019')
    fa.inside('-.278','-.277')
    gx.inside('.0018','.0019')
    ga.inside('-.009','-.008')
    require(Q('.277') > Q('.020')*10+Q('.001'))
    require(Q('.0018')*10 > Q('.009')+Q('.001'))
    u.inside('.494','.495')
    v.inside('-.624','-.622')
    theta = (u/(u-v)).round(25)
    d = ((4-a)/(u-v)).round(25)
    V = (4+d*v).round(25)
    b = (1+d*kernel(x,1)-V).round(25)
    p4 = (theta/5).round(22)
    pa = ((1-theta)/(1+a)).round(22)
    p1 = (1-p4-pa).round(22)
    theta.inside('.44237','.44239')
    d.inside('1.18371','1.18373')
    V.inside('3.26263449107312','3.26263449107314')
    b.inside('.21698','.21699')
    p4.inside('.088','.089')
    pa.inside('.151','.152')
    p1.inside('.759','.761')
    print("方差最优值严格介于 3.26263449107312 与 3.26263449107314")
    return x,a,d,V,b,p4,pa,p1


def dual_certificate(x,a,d,V,b):
    P = [V,b,-1-d] + [-d*kcoeff(n)*x**(n-2) for n in range(3,KMAX+1)]
    def verify(order, sign, y0, y1):
        poly = P
        for _ in range(order):
            poly = derivative(poly)
        poly = [sign*w for w in poly]
        if y0 < 0:
            y0,y1 = -y1,-y0
            poly = reflect(poly)
        poly[0] -= 2*KERR
        return positive(poly,y0,y1)
    parts = [verify(1,1,-4,Q('-3.95')),
             verify(0,1,Q('-3.95'),Q('-2.72')),
             verify(2,1,Q('-2.72'),Q('-2.64')),
             verify(0,1,Q('-2.64'),0),verify(0,1,0,Q('.95')),
             verify(1,-1,Q('.95'),1)]
    print("对偶多项式各段的终段数、深度",parts)


def primal_certificate(a,p4,pa,p1,left=55,right=57):
    X,N = 10**5,61
    A = [kcoeff(n)*(p1+p4*(-4)**n+pa*(-a)**n) for n in range(2,N+1)]
    n = N+1
    require(8*X < (n+1)*(n-1)*2*n*(2*n+1))
    require(Q(n-1,n-3) < 2)
    B = derivative(derivative(A))
    parts = [positive(A,0,left),positive(B,left,right),positive(A,right,X)]
    print("最优律有限段的终段数、深度",parts)
    if p4 == 0:
        require(Q('.90')**4 < a.lo/4 <= a.hi/4 < Q('.95')**4)
        require(sum(Q(3,2)**n/fac(n) for n in range(5)) > 4)
        require(p1.lo-Q(13,8)*pa.hi > Q('.3'))
    else:
        require(Q('.90')**4 < a.lo/4 <= a.hi/4 < Q('.91')**4)
    require(sum(Q(27,10)**n/fac(n) for n in range(9)) > 14)
    require(Q(3,2)**2 > 2 and Q(99,70)**2 > 2)
    eps = Q(1,8000**3)
    require(1-3*eps-Q(1,30)*(1+3*eps)-Q(3,900)*(1+2*eps) > Q('.96'))
    require(2*(2*Q(99,70)+Q(2,30)+3*Q(99,70)/900)*(1+eps) < 6)
    require(6/Q('.96') < Q(13,2) < 7)
    require(Q('.759')-Q(13,2)*Q('.089')-Q('.152')/2 > Q('.1'))
    require((3*30**3+2*30**2+5*30)*2*3**30 < 64*10**18)
    require(Q(X**12,fac(12)*fac(10)*fac(23)) > 2*10**22)
    print("最优律的无穷尾界通过")


def two_point():
    x0 = Q('59.532063934232312511329377')
    a0 = Q('3.229863068624302987093051')
    h = Q(1,10**19)
    x,a = x0+symmetric(20*h), a0+symmetric(h)
    u0,v0,*_ = T(x0,a0)
    u0.inside(-h/1000,h/1000)
    v0.inside(-h/1000,h/1000)
    _,ux,uxx,ua,uxa,_ = T(x,a)
    ux.inside('-0.0001','0.0001')
    uxx.inside('.0014','.0015')
    ua.inside('-.84','-.83')
    uxa.inside('.014','.015')
    require(Q('.83') > Q('.0001')*20+Q('.001'))
    require(Q('.0014')*20 > Q('.015')+Q('.001'))
    require(Q('.0014') > Q('.015')*Q('.0001')/Q('.83'))
    p = (1/(1+a)).round(22)
    print("三维两点律的临界比严格介于 3.22986306862430 与 3.22986306862431")
    primal_certificate(a,0,p,1-p,59,60)


def trace_four():
    # 归一单向四次方的群平均常数。x,y 是方向的前两分量。
    for x,y in ((2,1),(3,2),(5,3),(13,8)):
        A = Q(x**4+y**4,(x*x+y*y)**2)
        c = min(A/3,(3-2*A)/9)
        for p,q,r in ((1,0,0),(1,1,0),(1,1,1),(3,-4,2)):
            s = sum((u*x+v*y)**4+(u*x-v*y)**4
                    for u,v,_ in permutations((p,q,r)))
            val = Q(s,12*(x*x+y*y)**2)
            require(val == A/3*(p**4+q**4+r**4)
                    + (1-A)*(p*p*q*q+q*q*r*r+r*r*p*p))
            require(val >= c*(p*p+q*q+r*r)**2)
    require(Q(3*233**2-2*(13**4+8**4),9*233**2) == c)
    # 低阶矩的能量密度，实际二阶等于候选二阶。
    c = Q(97,507)
    for U,V in ((480,550),):
        def l(n):
            return c*((2-Q(1,36))*M(n,1)-1)-M(n,2)/5
        A = [10**6*Q(4+(-4)**n,5*fac(n)*fac(3*n-1))*l(n)
             for n in range(2,17)]
        tail = 2*10**6*Q(4**17*V**15,fac(17)*fac(50))
        require(8*V < 18*51*52*53 and tail < Q(1,10**6))
        A[0] -= 10+tail
        print("固定实位移的能量窗", U,V,positive(A,U,V))
    # 六阶方向的平方分量。三个区间各有一根。
    def cubic(t):
        return t**3-t**2+t/5-Q(1,105)
    for u,v in (('.07','.08'),('.17','.18'),('.75','.76')):
        require(cubic(Q(u))*cubic(Q(v)) < 0)
    require(Q('.86')**2 < Q('.75') and Q('.41')**2 < Q('.17')
            and Q('.26')**2 < Q('.07'))
    require(Q('1.27')**2 > Q('1.5') and Q('1.53') > Q('1.5'))
    e1,e2,e3 = Q(1),Q(1,5),Q(1,105)
    a2 = e1**2-2*e2
    a3 = e1*a2-e2*e1+3*e3
    require(a2 == Q(3,5) and a3 == Q(3,7))
    require(15*(e1*a2-a3)/6 == Q(3,7) and 90*e3 == Q(6,7))


def cubic_variance():
    X,t,L = 486,Q(83,100),Q(4,3)
    d,b,V = Q(213889,10**8),Q(14361,100000),Q(347,100)
    def weight(n):
        return (L*t*t-(2*L*t+t*t)*M(n,1)+(L+2*t)*M(n,2)-M(n,3))
    P = [V,b]+[-d*10**6*Q(X**(n-2),fac(n)*fac(3*n-1))*weight(n)
               for n in range(2,18)]
    P[2] -= 1
    err = 20*d*10**6*Q(4**18*X**16,fac(18)*fac(53))
    require(8*X < 19*54*55*56 and err < Q(1,10**10))
    require(L*t*t+2*L*t+t*t+L+2*t+1 < 10)
    P[0] -= err
    print("单六阶方向方差界",positive(reflect(P),0,4),positive(P,0,1))


def solve(mat, right):
    """有理消元，矩阵很小。"""
    A = [row[:] + [b] for row,b in zip(mat,right)]
    for j in range(len(A)):
        require(A[j][j] != 0)
        A[j] = [Q(x,A[j][j]) for x in A[j]]
        for i in range(len(A)):
            if i != j:
                A[i] = [x-A[i][j]*y for x,y in zip(A[i],A[j])]
    return [row[-1] for row in A]


def fixed_temperatures():
    # 一条斜线、一个固定位移、19 个不同时间点。系数与 sk 无关。
    c = Q(3*233**2-2*(13**4+8**4),9*233**2)
    D,Z,a,N = Q(1,64),25000,100,9
    def term(t,n):
        u = 3*n
        A = u*(c*(7-u)*(u+2)*(u+3)-8*(2*n+1))
        B = -c*u*(u+2)*(u+3)*(u+4)*(u+5)
        return Q(4+(-4)**n,5*fac(n)*t**4)*Q(Z,t**3)**n*(A+B*D/t**2)
    # 分别乘 10^60 后向下取整。tail 包括舍入和级数余项。
    h = [sum(term(a+j,n) for n in range(2,34)) for j in range(2*N+1)]
    unit = 10**60
    h = [(x*unit)//1 for x in h]
    require(4*Z*10 == a**3)
    tail = Q(1,unit)+2*Q(2*(4*34)**5,10**34*fac(34)*a**4)
    require(Q(35,34)**5/350 < Q(1,2) and tail < Q(2,unit))
    weights = solve([h[i:i+N] for i in range(N)],
                    [-v for v in h[N:2*N]])+[Q(1)]
    norm = sum(abs(v) for v in weights)
    require(norm < 253)
    value = sum(weights[i]*weights[j]*h[i+j]
                for i in range(N+1) for j in range(N+1))/unit
    require(value-norm**2*tail > Q(25,10**34))
    require(value+norm**2*tail < Q(26,10**34))
    require((value-norm**2*tail)*D**2/24 > Q(25,10**39))
    require((value-norm**2*tail)*D**2/24 > norm**2*Q(3,10**43))
    print("19 点有理权，AM10 的加权和介于 2.5 与 2.6 乘 10^(-33) 之间")


def boost_test():
    # t^n R^(-4n) alpha^l，R²~2tu，alpha~-t²/(4u²)
    for n in range(2,85):
        for j in range(n//2+1):
            m=n//2
            require(2*j-n <= 0)
            if 2*j-n == 0:
                require(n == 2*m and j == m and 2*n+2*j == 6*m)
            elif 2*j-n == -1:
                require(n == 2*m+1 and j == m)
            elif 2*j-n == -2:
                require(n == 2*m and j == m-1 and 2*n+2*j == 6*m-2)
    require(Q(3,100) < Q(1,2)*Q(1,2)*Q(1,2))
    moments = [Q(4+(-4)**j,5) for j in range(5)]
    require(moments == [1,0,4,-12,52])
    require(sum(a*b for a,b in zip(moments,(16,-24,1,6,1))) == 0)
    l,X = Q(19,22),504
    d = 10**6*sum(Q((4+(-4)**n)*X**(n-2),5*fac(n)*fac(3*n-1))*
                   (l*l-2*l*M(n,1)+M(n,2)) for n in range(2,17))
    tail = 8*10**6*Q(4**17*X**15,fac(17)*fac(50))
    require(-229 < d-tail <= d+tail < -228)
    print("光锥极限幂次、两端零多项式及 X=504 的负平方证书通过")


def endpoint_test():
    c1 = -Q(12,96)+Q(2,8)+Q(3,24)
    require(c1 == Q(1,4))
    require(-3*(Q(2,4)+Q(1,2))-1+c1 == Q(-15,4))
    require(4*Q(-15,4)+4*Q(15,8) == Q(-15,2))
    w1,w4 = Q(29,40),Q(3,20)
    wm = 1-w1-w4
    require(w1-4*w4-wm == 0 and w1+16*w4+wm == Q(13,4))
    require(w1/w4 == Q(29,6))
    bad = w1*kernel(50,1)+w4*kernel(50,-4)+wm*kernel(50,-1)
    bad.inside('-.197','-.196')
    for n in range(2,41):
        require(C(4*n,2*n)*C(2*n,n)*2*n*n*(n-1)*fac(n)*fac(n-2)*fac(2*n-1)
                == fac(4*n))
        require(Q((4*n)**3-4*(4*n)**2,32) == 2*n*n*(n-1))
        require(Q(3,2)-Q(1,2*(2*n-1)) == Q(3*n-2,2*n-1))
    print("角积分、临界权修正与方差 13/4 的反例通过")


def angular_derivative_bound(n):
    return Q(201,100)*(n//2)**2*n*(n-1)*Q(41,10)**(n-2)*(n+Q(27,2))


def moving_gap():
    q = Q(1,10**6)
    require(Q(374,1000)**(-3) < 20)
    require(16/(1-16*q) < 17)
    require(17*(40+4*(1+4*q))+16+12*q < 1000)
    require(4*(1+q*q)**2 < Q(41,10))
    require(2*(1+q*q)**2 < Q(201,100))
    require(Q(2,5)*144 < 60)
    require(1000*q < 1)
    n0,X = 21,550
    centre = m_err = d_err = Q(0)
    for n in range(2,n0):
        a = Q(X**(n-2),fac(n)*fac(3*n-1))
        centre += a * (M(n,1)-1) * Q(4+(-4)**n,5)
        m_err += a * Q(n*(n-1),2)*4**(n-2)
        if n >= 3:
            d_err += a * 6*angular_derivative_bound(n)/(3*n*(3*n+1))
    n = n0
    err = Q(200*n**5*(5*X)**(n-2),fac(n)*fac(3*n-1))
    ratio = Q(n+1,n)**5*Q(5*X,(n+1)*3*n*(3*n+1)*(3*n+2))
    require(ratio < Q(1,2) and err < Q(1,10**30))
    require(centre-err > Q(71,10**6))
    require(m_err+err < Q(74,1000))
    require(d_err+err < Q(57,100))
    require(Q(71,10**6)-Q(74,1000*10**14)-Q(57,100*10**4) > Q(13,10**6))
    print("三维锥下 X=550 的未取等裕量大于 13 乘 10^(-6)")


def pair_gap():
    # 只有三个原坐标盘。负角上做两次正积分后才求角导。
    L,X,N = 4096,504,48
    eps,step,U = Q(1,10**25),Q(4,25),Q(25,4)
    C3,C4 = [1000*angular_derivative_bound(n) for n in (3,4)]
    require(2+25*L < 321**2 and U*321 < 2050)
    require(step*C3+13+step*(C4+6*C3)+1 < 10**7)
    require(65**2-65 >= L and Q(16,7)**3*8*65 < 6250)
    require(Q(32**2,2*2**2) == 128)
    require(Q(25,4)**2*Q(4,25) == Q(25,4))
    def b(n):
        return Q(X**(n-2),fac(n)*fac(3*n-1))
    def error(n):
        h = Q(n*(n-1)*4**(n-2),2)
        h += step*C3*C(n,3)*U**(n-3)
        h += (13+step*(C4+6*C3))*C(n,4)*U**(n-4)
        return eps*h*(2+25*L)**((n-1)//2)
    def gtail(n):
        return Q(256*X**(n-2),fac(3*n+3))*Q(18750,n)**n
    def universal(n):
        return b(n)*eps*10**10*n**8*2050**n
    # 最小漏项。四阶误差与纯轴估计共用上端。
    n = N+1
    require(Q(n+1,n)**8*Q(2050*X,(n+1)*3*n*(3*n+1)*(3*n+2)) < Q(1,2))
    require(2*universal(n) < Q(1,10**27))
    # P40 的零阶项不含 eps，另计。
    require(2*b(n)*4**n < Q(1,10**27))
    require(Q(n+1,n)**2*Q(18750*X,(n+1)*(3*n+4)*(3*n+5)*(3*n+6)) < Q(1,10))
    require(Q(10,9)*gtail(n) < Q(2,10**7))
    require(Q(10,9)*gtail(n)*Q(n*n,2*L) < Q(1,10**7))
    scalar = upper = defect = Q(0)
    for n in range(2,N+1):
        m = (n-1)//2
        R = error(n)
        d1 = eps*1000*angular_derivative_bound(n) if n>=3 else Q(0)
        d2 = Q(2*m**4,L**2)*R
        scalar += b(n)*Q(4+(-4)**n,5*(3*n+2)*(3*n+3))
        upper += b(n)*R/((3*n+2)*(3*n+3))
        defect += b(n)*(2*eps**2*n*(n-1)*4**(n-2)+12*d1/rising(3*n,2)
             +(72*(d2+(2*n+2)*d1)+24*(2*n+1)*d1)/rising(3*n,4))
        # 在径向值上逐阶合成零阶、一阶及径向四阶矩。
        require(Q(3*24*n*(2*n+1)+3*8*2*n*(2*n+1),rising(3*n,4)) == M(n,2))
        require(Q(3*4*n,rising(3*n,2)) == M(n,1))
    small=Q(1,10**27)
    require(scalar+small < Q(1001,10**7))
    require(upper+small < Q(22,10**7))
    require(scalar+upper+2*small < Q(103,10**6))
    require(defect+small < Q(1,10**9))
    slope = Q((N//2)**2,L)*(Q(103,10**6)+Q(4,10**7))+Q(1,10**7)
    require(slope < Q(15,10**6))
    require(-Q(228,10**6)+12*slope+Q(1,10**9) < -Q(47,10**6))
    print("三个原坐标盘下 X=504 的未取等负平方裕量大于 47 乘 10^(-6)")


def simultaneous_disks():
    """三根轴为 P40 边缘且三张坐标盘支撑均成立的耦合。"""
    N,X = 135,150**4//3
    def integrals(c):
        row=[c]
        for j in range(1,2*N):
            row.append((c*(1-c*c)**j+2*j*row[-1])/(2*j+1))
        return row
    def marginal(n,integ):
        a=Q(1)
        h=integ[n-1]
        for j in range(1,n//2+1):
            a*=Q((n-2*j+2)*(n-2*j+1),4*j*(n+j-1))
            h+=a*integ[n+j-1]
        return h*Q(4*fac(3*n-1),8**n*fac(n-1)*fac(2*n-1))
    def radial_tail(n):
        a=Q(1)
        h=v=a
        for j in range(1,n//2+1):
            a*=Q((n-2*j+2)*(n-2*j+1),2*j*(2*n+2*j-1))
            v+=a
            h+=a/4**j
        return h/v/2**(2*n-1)
    def test(items):
        require(len(items) == N-1)
        terms=[(4+(-4)**n)*X**n*fac(N-n)*item/fac(3*n-1)
               for n,item in enumerate(items,2)]
        den=lcm(*(x.denominator for x in terms))
        terms=[0,0]+[int(x*den) for x in terms]
        row=[sum(C(i,j)*terms[j] for j in range(2,i+1)) for i in range(N+1)]
        require(row[2] > 0)
        return bernstein_test(row,False)
    terms=integrals(Q(1))
    for n in range(2,N+1):
        require(marginal(n,terms) == 1)
        require(0 < radial_tail(n) <= Q(1,2**(2*n-1)))
    count=[test([1-2*radial_tail(n) for n in range(2,N+1)])]
    covered=Q(1,4)
    for s,t in [(Q(1,2),Q(78,100)),(Q(62,100),Q(74,100)),
                (Q(67,100),Q(707,1000))]:
        require(s*s <= covered < 1-t*t)
        covered=1-t*t
        I,J=integrals(s),integrals(t)
        count.append(test([marginal(n,I)+2*marginal(n,J)-2 for n in range(2,N+1)]))
    require(covered >= Q(1,2))
    n=N+1
    require(1-4*M(n,1) > Q(1,2))
    require(8*X < (n+1)*3*n*(3*n+1)*(3*n+2))
    require(Q(4*97,100)-Q(283*89,100**2) > Q(135,100))
    require(Q(283,100)**2 > 8)
    require(36*13*150 < 8000**11)
    require(Q(8,3)*15/(150*Q(135,100)) < Q(1,4))
    print("P40 三轴与三个坐标盘同时实现的四个证书", count)


def joint_interpolation():
    X=550
    q=Q(1,40000)
    h=q*q
    g=(1+h)**2
    delta=Q(1,10**8)
    require(Q(1)-q-Q(1,4) > Q(748,1000))
    require(16/(1-16*q) < 17)
    require(1/((1-q)**3*(1+q)) <= 1+4*q)
    require(17*(40+4*(1+4*q))+16+12*q < 800)
    require(4*g < Q('4.01'))
    require((4*(g-1)*(4*g+1)+4*(g-1)*(g+4))/5 < 17*h)
    require(Q(4,5)*800*q/6 < Q(3,1000))
    def b(n):
        return Q(X**(n-2),fac(n)*fac(3*n-1))
    def c(n):
        return 6*b(n)/(3*n*(3*n+1))
    # 原多项式为 H'，除以 f(y)=y²+3y-4。余式即两端插值。
    P=[Q(0)] + [n*c(n) for n in range(2,21)]
    theta=[Q(0)]*(len(P)-2)
    for j in range(len(P)-1,1,-1):
        v=P[j]
        theta[j-2]=v
        P[j-1]-=3*v
        P[j-2]+=4*v
    n=21
    err=Q(1,10**20)
    require(2*10**5*n**5*7**n*b(n)<err)
    require(Q(n+1,n)**5*Q(7*X,(n+1)*3*n*(3*n+1)*(3*n+2)) < Q(1,2))
    for sign in (-1,1):
        R=[sign*v for v in theta]
        R[0]+=Q(96-sign*283,10**6)-err
        require(positive(R,0,Q('1.01'))==(1,0))
        require(positive(reflect(R),0,Q('4.01'))==(1,0))
    upper=sum(c(n)*8*((n-1)//2)**4*Q(25,4)**n/Q(4,25)**2 for n in range(5,21))
    require(upper+err < 22)
    cost=800*Q(96,10**6)*(delta+17*h)*Q(1003,1000)*g/q+22*h+Q(74,1000)*delta
    require(cost < Q(64,10**6))
    print("整体插值在方差亏量 10^(-8) 时的归一误差小于 64 乘 10^(-6)")


def local_hankel():
    # 用整数行消元，再直接对原行检验最终有理向量。不需要证明选权最优。
    X=Q(1,400)
    B,N,K,unit=100,36,44,10**120
    def entry(j):
        u=Q(B+j,B)
        chi=X/u**3
        v=sum((1+4*(-4)**n)*chi**n/fac(n) for n in range(K+1))/u**8
        return (v*unit)//1
    require(10*(4*X)**(K+1)/fac(K+1)<Q(1,unit))
    h=[entry(j) for j in range(2*N+1)]
    mat=[h[j:j+N]+[-h[j+N]] for j in range(N)]
    prev=1
    for j in range(N-1):
        pivot=mat[j][j]
        require(pivot!=0)
        for a in range(j+1,N):
            for b in range(j+1,N+1):
                v=mat[a][b]*pivot-mat[a][j]*mat[j][b]
                mat[a][b],rem=divmod(v,prev)
                if rem:
                    raise ArithmeticError("非整除")
        prev=pivot
    w=[Q(0)]*N+[Q(1)]
    for j in range(N-1,-1,-1):
        w[j]=Q(mat[j][N]-sum(mat[j][k]*w[k] for k in range(j+1,N)),mat[j][j])
    den=lcm(*(x.denominator for x in w))
    z=[int(x*den) for x in w]
    for i in range(N):
        require(sum(y*h[i+j] for j,y in enumerate(z))==0)
    norm=sum(abs(y) for y in z)
    val=sum(y*x*h[i+j] for i,y in enumerate(z) for j,x in enumerate(z))
    require(484*10**6*den < norm < 485*10**6*den)
    factor=36*X**2/5
    D=-factor*Q(val,unit*norm*norm)
    require(D-factor*Q(2,unit)>Q(29,10**91))
    require(D+factor*Q(2,unit)<Q(30,10**91))
    # 热上端、两端插值和候选差分余项。
    q=Q(1,10**6)
    require(1000*q < 1)
    require(1+Q(4,5)*1000*q/6 < Q(101,100))
    require(2*X**2+1000*Q(101,100)*X**3 < 1)
    require(17*1000*Q(101,100)*X**3 < 1)
    require(4*8*X < Q(1,2))
    require(32*16/(1-4*Q(1,4)**2)<1024)
    r=Q(1,10**92)
    scale=Q(101,100)
    require(scale*(1-r)>1 and scale*(1+Q(2*N,B)+r)<Q(7,4))
    require(Q(29,10**91)*r**2 > 1024*r**4+16*(Q(1,10**276)+r**3))
    require(8**6>2*7**6 and 6*4*(2*N+1)<10**4)
    print("每个二倍区间的 73 个时间点与局部平均亏量 10^(-280) 通过")


def pointwise_gap():
    # 极小常数只用指数比较。a=10^(-6) 是下列单调比较的粗上端。
    a=Q(1,10**6)
    m=120000
    h=Q(1,100)
    require(Q(3,4)**(-3)<3)
    require(8/(1-8*h)<9)
    require(9*7*(1+h)**3+4*(3+3*h+h*h)<80)
    require(Q('4.2')/(1+h)>4)
    require(Q('.74')**(-3)<3)
    require(8/(1-8*Q('.011'))<9)
    require(9*7*Q('1.011')**3+4*4 < 100)
    require(Q('.8')+a<Q('.81'))
    require((Q('4.2')-a)/(1+h)>Q('4.15'))
    # 两段端直径及 AM112 的平移与伸缩。a 是 tau 的粗上端。
    L,M,d=10**8,10**20,Q(1,10**12)
    c=Q(1,10)
    require((1+10*a)/(1-c*a*a)<Q('1.6'))
    require((Q('.8')+a+10*a*a)/(1+h-c*a*a)<Q('.81'))
    require((Q('4.2')-a-10*a*a)/(1+h+c*a*a)>Q('4.15'))
    require(100*c*a**3/h<Q('.5'))
    require(100*(h-c*a*a)/(1+c)>Q('.9'))
    require(100*(h+c*a*a)/(1-c)<Q('1.12'))
    require(Q('2.1')/Q('.99')<3)
    require((Q('4.15')-Q('1.12'))/Q('1.02')>Q('2.9'))
    require((Q('4.15')-1)/Q('1.02')>3)
    require(2*(2*m*3+1)<Q('.02')*L and 2<Q('.01')*L)
    require(Q(1,101)-Q(1,3*101**3)>Q(1,110))
    # 小扇段上连续衰减。theta^2<=theta/10^6。
    v=Q(1,10**6)
    require(Q(4,L)/Q('.99')<v)
    require(Q('.9')+(1+Q('.9')*v)*v<1)
    require((1-2*d)*(1+Q('.9')/(110*L*Q('1.02')))>1+20*d)
    require(Q('1.4')*2 < Q('2.9') and 3 < Q('.6')*10)
    require((Q('.4')-2*d)**2+(1-2*d)**2>Q('1.04')**2)
    require(Q('1.04')/(1-2*d)<2)
    require(Q('1.04')*(1-2*d)>(1+20*d)**2)
    require(2*Q(1,100)**2 < (Q(1,4)*c)**2)
    require(1+4*d*d<(1+d)**2 and 10*d-d>2*d)
    require(Q(1,2)<1-Q(4,3)*Q(1,4))
    # AM111 和 AM115 只需指数比较，核对余项和各覆盖圆盘。
    require(2**4>10 and M>4000*m and M*d/8>3*m)
    require(8*a**1000<1 and 6*a**(1000-2)<d*d*a**4)
    require(Q(1,2)+Q(1,2)*Q('0.01')<1)
    require((Q('1.25')-Q('.81'))>Q('.4'))
    require(Q('.16')/4/(1+Q('.16')/4)/2>Q('0.01'))
    require(2**9>400 and M>9)
    require(12*(1-d/2)>10 and Q('1.8')*(1+d/2)<2)
    require(d/2<2*d*(1-d/2) and a**999<d/2)
    require(12*d>a**(1000-5))
    # 从 Poisson 权恢复低簇在 [1,1.004] 的积分。
    require(100*a*a<a and Q(15-1)/Q('1.02')>13)
    require(15*Q('1.01')<16)
    require(16*10+5+25*a<180)
    require(180*Q('.004')+100*a**3<1)
    require(641*10**9<10**12)
    require(Q('1.902')/Q('.102')<20 and 4+4*20**6<10**9)
    require(Q(9,8)**100 > 4500 and Q(m,400)-9 > 276)
    require(Q(7,4)-Q('1.002')<Q('.8'))
    require(10*Q('1.01')+5<20 and 20*10**9<10**12)
    require(Q(60000,200)-9>276)
    require(1+8*Q(7,16)==Q(9,2)<10)
    require(Q(85,1000)+Q(1,10000)<Q('.1'))
    require(Q('1.901')/Q('.1')<20 and Q('7.2')*1000<10**4)
    require(Q(1,9)>Q(1,10) and Q(20000,20)==1000)
    require(1000>3*(9+276))
    print("逐点传播、两点律、有限支撑和负端必要区间的常数通过")


def document():
    path = Path(__file__).with_name("README.md")
    body = path.read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{AM(\d+)\}",body)
    require([int(i) for i in tags] == list(range(1,len(tags)+1)))
    links = re.findall(r"\]\(([^)]+)\)",body)
    for link in links:
        require((path.parent/link).is_file(),link)
    body = body.replace(r"\\","")
    for op,cl in (("\\[","\\]"),("\\(","\\)")):
        require(body.count(op) == body.count(cl),op)
    print("文稿式号和本地链接",len(tags),len(links))


def main():
    coefficients()
    centre_certificates()
    examples()
    x,a,d,V,b,p4,pa,p1 = optimum()
    dual_certificate(x,a,d,V,b)
    primal_certificate(a,p4,pa,p1)
    two_point()
    trace_four()
    cubic_variance()
    fixed_temperatures()
    boost_test()
    endpoint_test()
    moving_gap()
    pair_gap()
    simultaneous_disks()
    joint_interpolation()
    local_hankel()
    pointwise_gap()
    document()
    print("有限检查通过",checks)


if __name__ == '__main__':
    main()
