"""第 139 轮斜几何。只做有限的整数及有理数恒等式，不模拟 Wilson 历史。"""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial as fac, gcd, prod
from pathlib import Path
import re


def bezout(a, b):
    if not b:
        return (1 if a > 0 else -1), 0
    u, v = bezout(b, a % b)
    return v, u - (a // b) * v


def det3(a, b, c):
    return sum(
        a[i] * (b[(i+1) % 3]*c[(i+2) % 3]-b[(i+2) % 3]*c[(i+1) % 3])
        for i in range(3)
    )


def geometry():
    count = 0
    for p, q in product(range(1, 10), repeat=2):
        if gcd(p, q) != 1:
            continue
        u, v = bezout(-p, q)
        assert -p*u + q*v == 1
        cd = (0, q, p)
        for m, hy, hz in product(range(1, 8), range(-2, 3), range(-2, 3)):
            n = -p*hy + q*hz
            if gcd(n, m) != 1:
                continue
            j, k = bezout(n, m)
            cx, cl = (m, -hy, -hz), (j, k*u, k*v)
            assert det3(cx, cd, cl) == 1
            # 去掉共用尺度 g 和斜轴的根号二。第二、第三坐标是横向和、差。
            def coords(col):
                i, a, b = col
                y, z = p*(a + F(i*hy, m)), q*(b + F(i*hz, m))
                return i, y+z, z-y
            assert coords(cx) == (m, 0, 0)
            assert coords(cd) == (0, 2*p*q, 0)
            assert coords(cl)[2] == F(1, m)
            count += 1
        for m in range(1, 8):
            def dimensions(x, y, z, power):
                ratio = F(y)/z
                return x*power, ratio.denominator*y, z/(ratio.denominator*power)
            if q % m == 0 and gcd(q//m, m) == 1:
                assert dimensions(5, p, F(q), 1) == dimensions(5, p*m, F(q,m), 1)
            if gcd(q, m) == 1:
                assert dimensions(5, p, F(q), m) == dimensions(5*m, p, F(q,m), 1)
    print(f"GM2–4 核对 {count} 组斜整基和两次倍率匹配")


def symmetric(values, k):
    return sum(prod(c) for c in combinations(values, k))


def coefficient_tests():
    for i in range(1, 21):
        z = F(i, 47)
        a1 = (1-z)**2/4
        x, y = 1-3*z/2, z/2
        a2 = x*y
        assert a2-a1 == -(1-2*z)**2/4
        lhs = a2*(a2-a1)*(2/z-2/(1-2*z))
        rhs = x*(2*a2-a1) - a2*(1-z)/2
        assert lhs == rhs
        for x in (F(1,7), (1-z)/2, 1-3*z/2):
            y = 1-x-z
            a = x*y
            v = (x, y, z/2, z/2)
            assert symmetric(v, 2) == a+z*(1-z)+z*z/4
            assert symmetric(v, 3) == a*z+(1-z)*z*z/4
            assert prod(v) == a*z*z/4
        s = F(i+2, 11)
        # (t,t,c,c) → (c,c,t,t) 的体积项和对称式
        t, c = F(5,i+1), F(2*i+1,9)
        assert s*t == (s*t/c)*c
        for k in (2,3,4):
            assert symmetric((t*t,t*t,c*c,c*c),k) == symmetric((c*c,c*c,t*t,t*t),k)
    for degree in range(4, 7):
        # 整函数 B 对 z 与 1-z 对称，除 z²(1-z)² 后只可能为常数。
        assert (degree-1-4)//2 + 1 == int(degree >= 5)
    beta = F(3,5)
    for n,d in [(2,0),(3,0),(4,2),(5,3),(5,4),(6,5)]:
        exponent = 5-(2+beta)*n+2*d
        assert exponent == 0 if (n,d)==(5,4) else exponent < 0
    assert all(5-1+F(j,100)-beta*j < 0 for j in [7,8])
    assert 5-9*beta < 0
    print("GM12–25 次数、交换、一次导数与高阶插值幂次通过")


def null_tests():
    for i in range(21):
        q = F(i,20)
        for j in range(21):
            r = (1-q)*F(j,20)
            a = (1, -q, -r, -(1-q-r))
            u, w = symmetric(a,2), prod(a)
            assert u <= -F(2,3) and w >= -F(1,27)
            assert u**2+12*w >= 0
            h = r*(1-q-r)
            x, y = 1-q, (1+q)**2/4
            u = y+h-x*x
            v = x*(h-y)
            assert y*h >= 0 and u**6+v**4 > 0
            if v == 0:
                assert (q, h, u) in [(1, 0, 1), (0, F(1,4), -F(1,2))]
        # q=2-√3 是 q²-4q+1 的小根
        assert (1+q)**2-3*(1-q)**2 == -2*(q*q-4*q+1)
    q = F(1,3)
    assert -1+q*(1-q)+(1-q)**2/4 == -F(2,3)
    assert -q*(1-q)**2/4 == -F(1,27)
    for x,y,b in product(range(1,7),range(7),range(7)):
        lhs = (x*x-y*y+b*b)**2+4*x*x*y*y - x*x*(x*x+y*y+b*b)
        assert lhs == x*x*(y*y+b*b)+(y*y-b*b)**2
        a = F(y,b+1)**2
        assert (1+a)**3+4*(1-3*a) == (a-1)**2*(a+5)
    print("GM25、GM29–30 原斜锥面及复根界通过")


# 四元稀疏多项式，指数按原变量幂记录，用于独立检验 Fourier 反演。
zero = (0,0,0,0)
one = {zero: F(1)}


def add(*polys):
    result = {}
    for poly in polys:
        for key, val in poly.items():
            result[key] = result.get(key, 0) + val
    return {key:v for key,v in result.items() if v}


def scale(poly, val):
    return {key: v*val for key,v in poly.items() if v*val}


def mul(*polys):
    result = one
    for poly in polys:
        out = {}
        for a, u in result.items():
            for b, v in poly.items():
                key = tuple(i+j for i,j in zip(a,b))
                out[key] = out.get(key, 0) + u*v
        result = out
    return result


def power(poly, n):
    return mul(*([poly]*n))


def monomial(i,n):
    return {tuple(n if k==i else 0 for k in range(4)): F(1)}


def lap(poly):
    result = {}
    for key,val in poly.items():
        for i,k in enumerate(key):
            if k>=2:
                new = key[:i]+(k-2,)+key[i+1:]
                result[new] = result.get(new, 0)+val*k*(k-1)
    return result


def numerator(n,d,oblique,kappa):
    t,r,b,c = [monomial(i,2) for i in range(4)]
    s1,s2 = add(t,r),add(b,c)
    p1 = scale(power(add(t,scale(r,-1)),2),F(1,4)) if oblique else mul(t,r)
    p2 = mul(b,c)
    u = add(p1,p2,mul(s1,s2))
    v = add(mul(p1,s2),mul(p2,s1))
    w = mul(p1,p2)
    if d==0:
        bpoly = one
    elif d==2:
        bpoly = u
    elif d==4:
        bpoly = add(power(u,2),scale(w,kappa))
    elif d==12:
        bpoly = add(power(u,6),power(v,4))
    else:
        raise ValueError(d)
    return mul(monomial(0,n), bpoly)


@lru_cache(None)
def half(k):
    return F(fac(2*k), 4**k*fac(k))


@lru_cache(None)
def ball(p,b):
    """单位三球矩除 π。b=-1 使用 δ(1-r²)。"""
    return prod(half(i) for i in p)*fac(max(0,b))/half(sum(p)+b+2)


def fourier_series(poly,alpha,tests):
    """在 t=1，直接展开分母 (1+r²)^(-alpha)。"""
    out = []
    for test in tests:
        total = 0
        for idx,v in poly.items():
            a = tuple(k-i//2 for k,i in zip(test,idx[1:]))
            if min(a)>=0:
                j = sum(a)
                total += v*(-1)**j*comb(alpha+j-1,j)*fac(j)/prod(fac(i) for i in a)
        out.append(total)
    return out


def inversion(n,d,oblique,kappa=F(9,5)):
    poly = numerator(n,d,oblique,kappa)
    tests = [(0,0,0),(1,0,0),(0,1,0),(1,1,0),(1,1,1),(2,0,0),(0,2,1)]
    expected = fourier_series(poly,2*n+d,tests)
    m,l = n+2*d, n-d-2
    assert l>=-1
    terms = [F(0) for _ in tests]
    for j in range(m//2+1):
        b = l+j
        divisor = 4**j*fac(j)*fac(max(0,b))
        assert all(sum(k)==m-2*j for k in poly)
        for key,value in poly.items():
            assert all(i%2==0 for i in key[1:])
            q = tuple(i//2 for i in key[1:])
            weight = value*(-1)**sum(q)/divisor
            for idx,test in enumerate(tests):
                p = tuple(v+a for v,a in zip(q,test))
                terms[idx] += weight*ball(p,b)
        poly = lap(poly)
    assert not poly
    for k,test in enumerate(tests):
        factor = F(2*(-1)**sum(test)*fac(3*n+2*sum(test)-1),
                   8**n*fac(2*n+d-1)*prod(fac(2*i) for i in test))
        actual = factor*terms[k]
        assert actual == expected[k], (n,d,oblique,test,actual,expected[k])
    return len(tests)


def inverse_checks():
    count = 0
    for oblique in (False,True):
        for n,d in ((2,0),(3,0),(4,2),(6,2),(5,4),(7,4),(14,12),(16,12)):
            count += inversion(n,d,oblique)
        for kappa in (0,12):
            count += inversion(5,4,oblique,F(kappa))
    print(f"GM31–34 在整球及锥面积分后通过 {count} 份 Fourier 系数核对")


def constants():
    # 交错级数相邻模比在 n>=2 下降。
    def ratio(n):
        return F(4*6**4*(n+1)**2,n*(n-1)*prod(range(4*n+1,4*n+5)))
    assert ratio(2) < 2 and ratio(3)<1
    assert all(ratio(i+1)<ratio(i) for i in range(2,100))
    assert sum(F(6**j,fac(j)) for j in range(14))>400
    a,b = F(1,6), F(1,400)
    # 128g(u)/(u³ e^u) 的粗下端和相应复值的粗上端，u>=6。
    lo = (1-b*b)-2*b-a*(1+b*b+2*b)-3*a*a*(1+2*b)
    hi = (4*F(10,7)+4*a+6*F(10,7)*a*a)*(1+b*b)
    assert lo>F(7,10) and hi<7
    assert (2**3)*F(1,16)**2 < 1
    assert F(1,2)*F(26,10)*(1-F(27,40))/(1+F(27,10))>F(1,10)
    assert 4*(F(1,256)+F(1,7*128)) < F(1,20)
    assert F(36,10)>F(326264,100000)
    print("GM35–40 正负余量、方差方向与除数费用通过")


def cubature():
    nodes = [(kind,F(a,30)) for kind, ids in
             (("plane",[1,2,7,9,10]),("diagonal",[1,4,5,10,14])) for a in ids]
    weights = [F(305129315,6337777446),F(371061035,4033131102),
               F(49282820,562122561),F(75215795,547709162),F(1328351737,137318511330),
               F(500000,5972967),F(115625,561561),F(3424,85085),F(350893,4594590),
               F(96875,442442)]
    assert min(weights)>0 and sum(weights)==1

    def point(kind,x):
        if kind=="plane":
            return x*(1-x),0
        return 2*x-3*x*x,x*x*(1-2*x)

    def odd(m):
        return prod(range(1,2*m,2))

    tested=0
    for i,j in product(range(5),range(3)):
        d=2*i+3*j
        if d>8:
            continue
        expected=sum(F(comb(i,a)*comb(i-a,b)*odd(a+b+j)*odd(i-a+j)*odd(i-b+j),
                       odd(d+1)) for a in range(i+1) for b in range(i-a+1))
        actual=sum(weight*u**i*v**j for weight,(u,v) in
                   zip(weights,[point(*p) for p in nodes]))
        assert actual==expected,(i,j,actual,expected)
        tested+=1
    assert tested==10
    print("GM41–42 十个方向的正权角积分通过")


def bernstein(poly,a,b):
    n=len(poly)-1
    shifted=[sum(comb(k,j)*poly[k]*a**(k-j)
                 for k in range(j,n+1))*(b-a)**j for j in range(n+1)]
    return [sum(F(comb(k,j),comb(n,j))*shifted[j] for j in range(k+1))
            for k in range(n+1)]


def variance_test():
    p=[F(1)]
    for r in [F(7,20),F(117,200),F(81,100),F(193,200)]*2:
        p=[b-a*r for a,b in zip(p+[0],[0]+p)]
    assert sum(map(abs,p)) < 256
    def term(n,j):
        return F(fac(2*j+1)*comb(2*n+j-1,j),prod(range(3*n,3*n+2*j)))
    poly=[F(331,100),F(99,500)]
    for n in range(2,21):
        poly.append(-(n==2)-F(459600*412**(n-2),fac(n)*fac(3*n-1))*
                    sum(x*term(n,j) for j,x in enumerate(p)))
    points=[-4,-3,F(-27,10),F(-26,10),-2,-1,0,1]
    lower=min(min(bernstein(poly,a,b)) for a,b in zip(points,points[1:]))
    assert F(4*412,22*63*64*65)<F(1,2)
    tail=2*F(459600*256*412**19*4**21,fac(21)*fac(62))
    assert tail<F(1,10**33)
    assert lower-tail>F(3,10000)
    assert F(3,10000)/459600==F(1,1532000000)
    print("GM43–44 Bernstein 最小系数乘一百万取整为", int(lower*10**6))


def local_references():
    path = Path(__file__).resolve().with_name("README.md")
    doc = path.read_text(encoding="utf-8")
    assert [int(i) for i in re.findall(r"\\tag\{GM(\d+)\}",doc)]==list(range(1,45))
    for target in re.findall(r"\]\(([^()]+?\.md)\)", doc):
        assert (path.parent/target).is_file(), target
    print("44 个式号与相对链接通过")


if __name__=="__main__":
    geometry()
    coefficient_tests()
    null_tests()
    inverse_checks()
    constants()
    cubature()
    variance_test()
    local_references()
