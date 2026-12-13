"""独立复算两枚素数论证、删前提测试、余弦角界和积分证书。只用标准库。"""

from fractions import Fraction as F
from itertools import permutations, product
from math import comb, gcd, isqrt
from pathlib import Path
import re
import sys
import json

sys.path.insert(0, str(Path(__file__).resolve().parent))
import certificate as cert


def geometry():
    """由新周期恢复每根旧周期。与直接检验行列式相独立。"""
    n = 0
    for p in (3, 4, 5, 7, 8, 9, 11, 13):
        for d in range(1, p):
            if gcd(p, d) != 1:
                continue
            r = pow(d, -1, p)
            k = (r * d - 1) // p
            for a, b in product(range(p), repeat=2):
                t, x, y, z = F(2, p + 18), F(11, 7), F(4, 5), F(7, 3)
                old = (t, a * y / p, b * z / p, d * x / p)
                new = (r * t, r * a * y / p, r * b * z / p, x / p)
                pure = (p * t, 0, 0, 0)
                whole = (0, a * y, b * z, 0)
                long = (0, 0, 0, x)
                # d*N-k*(pure+whole) 是旧热圈，p*N-r*(pure+whole) 是旧纵轴。
                for j in range(4):
                    assert d * new[j] - k * (pure[j] + whole[j]) == old[j]
                    assert p * new[j] - r * (pure[j] + whole[j]) == long[j]
                assert (x / p) * (p * t) == x * t
                n += 1
    for q in range(8, 160):
        for l in range(-(q // 8), q // 8 + 1):
            u = F(l, q)
            t = 1 / (q * (1 - u*u))
            h = -t * u
            a, b = t + h, h - t
            v = 1 - (q + l) * b
            assert 1 - (q + l) * a == 0 and v == 2 / (1 - u)
            assert b / v == F(-1, 2 * q) and a * v == 2 * t
            # 同一小格上两坐标都为偶数，换回原轴仍整。
            for y in (t, h, a, b, v):
                assert (y * (4 * (q*q - l*l))).denominator == 1
                assert (y * (4 * (q*q - l*l))) % 2 == 0
            n += 1
    return n


def moments():
    """用形式幂系数再验差分消去。"""
    n = 0
    for k in range(1, 13):
        weights = {l: (-1)**abs(l) * comb(2*k, k+l) for l in range(-k, k+1)}
        # 展开 (1-l²t)^(-a) exp(-s l²t/(1-l²t)) 中 t^j s^i 的系数。
        for j in range(k + 1):
            for a in range(0, 2*k - 2*j + 1, 2):
                for i in range(j + 1):
                    if a + i == 0:
                        coef = int(i == j)
                    else:
                        coef = comb(a + j - 1, j - i)
                    val = sum(w * coef * l**(a + 2*j) for l, w in weights.items())
                    if a + 2*j < 2*k:
                        assert val == 0
                    elif coef:
                        assert (-1)**k * val > 0
                    n += 1
    # k=2 时，第一非零角的余数为零，第二非零角严格不为零。
    for q in range(4, 4097):
        v = q*q - 1
        assert v % (q*q - 1) == 0 and (2*v) % (q*q - 4) != 0
        n += 1
    for k in range(9, 3073):
        lam = F(k, 32)
        j = (k + 15) // 16
        delta = F(1, 8)
        h = 1 - (lam - delta) / j
        assert F(1, 2) < h < 1
        assert lam - 1 - j + j * h == delta - 1
        assert lam - 1 - j + j * (h - delta / (2*j)) == delta / 2 - 1
        n += 1
    return n


def modular():
    """在不同特征的有限域上用双线性 Parseval，数值均为精确剩余类。"""
    count = 0
    for p, mod in ((3, 1009), (5, 1031), (7, 1009), (11, 991), (13, 53)):
        assert all(mod % i for i in range(2, isqrt(mod) + 1))
        assert (mod - 1) % p == 0
        root = next(pow(a, (mod - 1) // p, mod) for a in range(2, mod)
                    if pow(a, (mod - 1) // p, mod) != 1)
        e = [pow(root, i, mod) for i in range(p)]
        assert sum(e) % mod == 0 and e[0] == 1
        pinv = pow(p, -1, mod)
        rows = list(product(range(p), repeat=2))
        keys = [(u, v, d) for u, v in rows for d in range(p)]

        def invkey(u, v, d):
            return d*u % p, d*v % p, pow(d, -1, p)

        def transform(g, sign=1):
            return {(u, v, d): (sum(g[u, v, z] * e[(sign*d*z) % p] for z in range(p))
                                * (1 if sign == 1 else pinv)) % mod
                    for u, v, d in keys}

        def energy(g, y):
            return sum(p * sum(g[u, v, d] * y[u, v, d] for d in range(p))
                       - sum(g[u, v, d] for d in range(p)) * sum(y[u,v,d] for d in range(p))
                       for u, v in rows if u or v) % mod

        def mirror(g):
            return {key: g[(-key[0]) % p, (-key[1]) % p, key[2]] for key in keys}

        def even(g):
            other = mirror(g)
            return {key: (g[key] + other[key]) % mod for key in keys}

        for shift in (1, 3):
            # 不要求热权为正，只检验有限群线性与二次恒等式。
            h = {(u,v,z): ((2 + u + 3*v + 2*z + shift)**3 + 3*u*v*z) % mod
                 for u, v, z in keys}
            fh = transform(h)
            fw = {(u, v, d): fh[invkey(u,v,d)] if d else (u + v + shift) % mod
                  for u, v, d in keys}
            w = transform(fw, -1)
            assert transform(w) == fw and energy(w,w) == energy(h,mirror(h))
            assert energy(even(w),even(w)) == energy(even(h),even(h))
            # 再对两个横向坐标正向变换，直接比较整张角表。
            for d in range(1, p):
                r = pow(d, -1, p)
                for a, b in rows:
                    old = sum(fw[u,v,d] * e[(a*u+b*v) % p] for u, v in rows)
                    new = sum(fh[u,v,r] * e[(r*(a*u+b*v)) % p] for u, v in rows)
                    assert (old - new) % mod == 0
                    count += 1
            # 构成精确不变的纵向频谱，逐个方向核剪切平方。
            fg = {key: (fh[key] + fw[key]) % mod for key in keys}
            g = transform(fg, -1)
            sym = even(g)
            fsym = even(fg)
            assert transform(sym) == fsym
            for a in range(-6, 7):
                for j in range(2):
                    # 负频还原时横行变成相反数，不能把任意数组直接视为偶表。
                    raw = sum((g[u,v,(z+a*(u,v)[j]) % p]-g[u,v,z])**2
                              for u, v, z in keys)
                    dual = sum((2-e[(a*(u,v)[j]) % p]-e[(-a*(u,v)[j]) % p])
                               * fg[u,v,z]*fg[-u % p,-v % p,-z % p]
                               for u, v, z in keys if z)
                    assert (p * raw - dual) % mod == 0
                    lhs = sum((sym[u,v,(z+a*(u,v)[j]) % p]-sym[u,v,z])**2
                              for u, v, z in keys)
                    rhs = sum((2-e[(a*(u,v)[j]) % p]-e[(-a*(u,v)[j]) % p])
                              * fsym[u,v,z]*fsym[u,v,(-z)%p]
                              for u, v, z in keys if z)
                    assert (p * lhs - rhs) % mod == 0
                    count += 1
    return count


def counterexamples():
    n = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        def spectrum(x):
            return p * sum(v == 0 for v in x)
        # 三坐标线模型的全部同盒扭角。
        for a, b, d in product(range(p), range(p), range(1, p)):
            r = pow(d, -1, p)
            assert spectrum((a,b,d)) == spectrum((r*a % p,r*b % p,r))
            n += 1
        assert 3*(p-1) + 3**2 == 3*p+6
        assert F(9*p*p, 3*p+6) < 3*p
        assert (p % p, 0, 0) == (0, 0, 0)
        k = isqrt(p)
        h = [1] + [0]*(p-1)
        d = [0]*k + [F(2,k)]*(p-k)
        w = [u+v for u,v in zip(h,d)]
        norm = lambda x: sum(z*z for z in x)
        var = lambda x: norm(x) - F(sum(x)**2, p)
        assert var(w) == var(h) and var(d) > 0
        assert var(d)/norm(w) == F(4*(p-k)*k,p*(k*k+4*(p-k)))
        for r in {1, p//2, p-1}:
            m2 = 0
            for x,y,z in product(range(p),repeat=3):
                score = (x<r and y<r) + (x<r and z<r) + (y<r and z<r)
                m2 += score**2
            assert m2 == 3*r*r*p + 6*r**3
            assert 9*p*r**3 >= r*m2
            n += 1
    # 六剪切在无绕回半径附近的检验。
    for r in range(1, 6):
        for j,k in permutations(range(3), 2):
            pts = [v for v in product(range(-r,r+1), repeat=3)
                   if any(v) and max(range(3), key=lambda t: abs(v[t])) == k]
            for q in (38*r+3, 38*r+5):
                images = {tuple((x + (i==j)*h*v[k]) % q for i,x in enumerate(v))
                          for h in range(3,19,3) for v in pts}
                assert len(images) == 6*len(pts)
                n += 1
    return n


def nested():
    """按余类直接做投影，按真实和模窄坐标两次分组。"""
    projections, blocks = 0, 0
    for p, a in ((3,5), (5,7), (7,11), (11,13), (13,17)):
        q = p*a
        for radius in range(q//2+1):
            x = [1+(z*z+2*z+radius**3) % 17 if min(z,q-z) <= radius else 0
                 for z in range(q)]
            for l in (p,a):
                stride = q//l
                sums = [sum(x[z::stride]) for z in range(stride)]
                norm2 = F(sum(v*v for v in sums),l)
                assert norm2 <= (F(1,l)+F(2*radius,q))*sum(v*v for v in x)
                # 窄段里至多凑齐 floor(2R/(q/l))+1 个点。
                assert max(sum(v != 0 for v in x[z::stride])
                           for z in range(stride)) <= 1+2*radius//stride
                projections += 1
        # 模 q 的每个坐标先取余，再模 p，与直接取模 p 相同。
        y = [((z+1)**3 + z*z) % 13 for z in range(-2*q,3*q)]
        short = [sum(y[j::p]) for j in range(p)]
        long = [sum(y[j::q]) for j in range(q)]
        assert all(short[j] == sum(long[j::p]) for j in range(p))
        assert sum(v*v for v in short) >= sum(v*v for v in long)
        # 八块。真坐标超过 b 的标签可以仍折回窄段，显式加入这种情形。
        points = list(product(range(p), repeat=3))
        for b in range(p//2):
            small = {z for z in range(p) if min(z,p-z)<=b}
            g = F(len(small),p)
            s = {v: sum(z in small for z in v) for v in points}
            bulk = [v for v in points if not s[v]]
            for shift in range(3):
                w = {v: 1 + (v[0]**2 + 3*v[1]*v[2] + 7*v[0]*v[1]
                         + shift + s[v]**3) % 23 for v in points}
                ws = [sum(w[v]**2 for v in points if s[v]==k) for k in range(4)]
                total, size = sum(w[v] for v in bulk), len(bulk)
                var = F(sum(w[v]**2 for v in bulk)) - F(total*total,size)
                var_rows = err = 0
                for j in range(3):
                    cross = [0]*3
                    norm_h = [0]*3
                    norm_d = [0]*3
                    for x,y in product(range(p),repeat=2):
                        k = int(x in small)+int(y in small)
                        row = [(x,y)[:j]+(z,)+(x,y)[j:] for z in range(p)]
                        original = [w[v] for v in row]
                        h = [(w[v]+shift)//3 if v[j] in small else 0 for v in row]
                        d = [wi-hi for wi,hi in zip(original,h)]
                        assert min(d)>=0
                        cross[k] += F(sum(h)*sum(d),p)
                        norm_h[k] += F(sum(h)**2,p)
                        norm_d[k] += F(sum(d)**2,p)
                        if x or y:
                            err += sum(v*v for v in d)-F(sum(d)**2,p)
                        if k==0:
                            outer = [w[v] for v in row if v[j] not in small]
                            var_rows += sum(v*v for v in outer)-F(sum(outer)**2,len(outer))
                    for k in range(3):
                        assert norm_h[k] <= g*ws[k+1]
                        assert norm_d[k] <= 2*(ws[k]+g*ws[k+1])
                        assert cross[k]**2 <= norm_h[k]*norm_d[k]
                        blocks += 1
                assert 0 <= var <= var_rows <= err
                for v in points:
                    if not any(v) or not s[v]:
                        continue
                    good = [j for j in range(3) if v[j] in small and any(v[:j]+v[j+1:])]
                    assert len(good) >= min(s[v],2)
    exps = (F(0),F(1),F(1,2),F(1,2))
    assert max(x+y for x,y in zip(exps[1:],exps)) == F(3,2)
    assert 3*4==12 and 3*(1+4)==15
    for n in range(1, 36):
        assert sum(F(1,2**(j+1)) for j in range(n)) == 1-F(1,2**n)
        assert sum(F(j,2**(j+1)) for j in range(n)) == 1-F(n+1,2**n)
    return projections, blocks


def rectangle():
    cases = 0
    for x,y,d in product(range(1,12), range(1,12), (3,17,71)):
        shape = (1,x,y)
        r = max(shape)
        g = d**4*r**2
        for j,k,l in permutations(range(3)):
            a,b,c = shape[j],shape[k],shape[l]
            width = F(d, g*a)
            # 三组相邻层的交叉项。全部先平方。
            assert width*d*d*b*c <= F(1,d)
            assert width*d*d*a*c*d*c == F(c*c,r*r)
            assert width*d*a*d*r <= F(1,d)
            assert width*(d*r)**2 <= F(1,d)
            assert (d*g)**3 == d**15*r**6
            cases += 1
    # 只须固定 kappa<1/5。新短时长、两素数乘积和增量各有严格余量。
    for k in range(1,200):
        kap = F(k,1000)
        assert 2*(1-2*kap) > 1+kap
        assert 1-4*kap > 1-5*kap > 0
        u = 1+F(k,10)
        time_ratio = (1+u)/2
        assert u-time_ratio == time_ratio-1 > 0
        cases += 1
    # 去掉所有 p 整除坐标的点。所用的整行不受影响，十个像均保留。
    for p in (3,5,7):
        q = p*127
        for n in (2,3,4):
            groups = {(j,k):[] for j,k in permutations(range(3),2)}
            for v in product(range(-n,n+1),repeat=3):
                if all(t%p==0 for t in v):
                    continue
                k = max(range(3),key=lambda i:abs(v[i]))
                possible = [j for j in range(3) if j!=k and
                            any(v[i]%p for i in range(3) if i!=j)]
                assert possible
                groups[possible[0],k].append(v)
            for (j,k),pts in groups.items():
                image = {tuple((z+h*v[k]*(i==j))%q for i,z in enumerate(v))
                         for v in pts for h in range(3,31,3)}
                assert len(image)==10*len(pts)
                assert all(any(u[i]%p for i in range(3) if i!=j) for u in image)
                cases += 1
            for d in range(1,q):
                if gcd(d,q)==1:
                    assert all((d*t % q)%p for t in range(1,p))
                    assert (pow(d,-1,q)*d)%p==1
                    cases += 1
    # 等差列中排除小素因子后再数其余整除事件。
    for wheel, cutoff in ((2,2),(6,3),(30,5),(210,7),(2310,11)):
        for count in (7, 23, 67):
            terms = [1+wheel*(200+i) for i in range(count)]
            roots = set()
            for val in terms:
                x = val
                for q in range(2,isqrt(val)+1):
                    if x % q == 0:
                        roots.add(q)
                    while x % q == 0:
                        x //= q
                if x>1:
                    roots.add(x)
            assert all(gcd(wheel,q)==1 and q>cutoff for q in roots)
            avg = F(0)
            for q in roots:
                num = sum(v%q==0 for v in terms)
                assert F(num,count) <= F(1,q)+F(1,count)
                avg += F(num,q*count)
            assert avg <= F(1,cutoff)+sum(F(1,q*count) for q in roots)
            cases += 1
    return cases


def trim(a):
    a = list(a)
    while a and not a[-1]:
        a.pop()
    return a


def add(a,b,sign=1):
    return trim([(a[i] if i < len(a) else 0) + sign*(b[i] if i < len(b) else 0)
                 for i in range(max(len(a),len(b)))])


def multiply(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return trim(out)


def sturm_roots(poly):
    seq = [poly, [i*x for i,x in enumerate(poly) if i]]
    while len(seq[-1]) > 1:
        a = list(seq[-2])
        b = seq[-1]
        while len(a) >= len(b):
            coeff = F(a[-1], b[-1])
            a = add(a, [0]*(len(a)-len(b)) + [coeff*x for x in b], -1)
        assert a
        seq.append([-x for x in a])
    def changes(v):
        arr = [sum(x*v**i for i,x in enumerate(a)) for a in seq]
        signs = [x > 0 for x in arr if x]
        return sum(x != y for x,y in zip(signs,signs[1:]))
    return changes(-1)-changes(1)


def determinant_test():
    # y=(w-1)/(w+1)，两根 R=(3±sqrt(y²+1/4))/8 在 y=±i/2 分歧。
    # f=A*w+B/w，b=(1-f)/(1+f)，按实系数清分母算 det(b-R)。
    cases = 0
    nonreal = 0
    for i, j in product(range(1, 29), repeat=2):
        a, b = F(i, 64), F(j, 64)
        den = [1+a+b,2*(a-b),-1+a+b]
        num = [1-a-b,2*(b-a),-1-a-b]
        x = add([8*t for t in num],[3*t for t in den],-1)
        det = add(multiply(x,x), multiply([F(1,4),0,1],multiply(den,den)),-1)
        roots = sturm_roots(det)
        # 单位圆上 |b|=1>|R|，故盘内按重数总计四根。
        if a+b < F(9,23):
            assert roots == 4
            cases += 1
        elif roots < 4:
            assert roots in (0,2)
            nonreal += 1
    assert nonreal
    return cases, nonreal


def triangle():
    """另取 x=(1-t²)/(1+t²)，在整段上做一套收敛级数。"""
    n = 96
    v, total = F(1), F(1)
    for j in range(1,n+1):
        v = ((-1)**j+4*j*v)/(4*j+1)
        assert abs(v) <= 1
        total += F(comb(2*j,j),12**j)*v
    tail = F(1,2*3**n)
    # B(1/2,1/4)=8/sqrt(3) * total，加上双侧尾界。
    root = cert.lower_root(F(3))
    hi_root = root+F(1,cert.Q)
    assert root**2 < 3 < hi_root**2
    pi_lo = 16*cert.atan_inv(5,36)-4*cert.atan_inv(239,13)
    pi_hi = 16*cert.atan_inv(5,37)-4*cert.atan_inv(239,12)
    lo = 3*pi_lo*root/(8*(total+tail))
    hi = 3*pi_hi*hi_root/(8*(total-tail))
    assert F("1.797210352103") < lo < hi < F("1.797210352104")
    assert hi-lo < F(1,10**37)
    # 热时间转动的负实端点必须保留。对 u=cos²(phi) 核分解。
    assert multiply(multiply([-1,2],[-1,2]),[1,4]) == [1,0,-12,16]
    for j in range(1,256):
        u = F(j,256)
        assert 1 + 16*u**3-12*u**2 == (2*u-1)**2*(4*u+1) >= 0
        # 下半圆的调和函数 H=Im(z³-z)。
        im = -2*u/(1+u*u)
        re_part = (1-u*u)/(1+u*u)
        assert im**2+re_part**2 == 1
        assert im*(3*re_part**2-im**2-1) <= 4*im**2
        assert im*(3*(re_part/3)**2-(im/3)**2-1) >= -2*im/3
    r = F("1.79721")
    mu = F(1,10**9)
    p = r+mu
    for k in (2,3):
        b = k-r-2*mu
        s = p/b+mu
        d = 1+s+mu
        g = F(99,100) if k==2 else F(1,3)-mu
        ar = F(50,49) if k==2 else 3/lo+13*(F(1,4)-g/(1+g))
        assert 1 < s < d-1 and d < 2*s and b*d < 4
        assert d-(d-1)*ar > F(1,4*10**6)
    return cert.floor_text(lo,32), cert.floor_text(hi,32)


def power_margins():
    rho = F('1.373138')
    eps = F('0.0000000001')
    p = rho + F(1,10**8)
    b = 3-rho-F(2,10**8)
    b2 = b-1
    s = F('0.8440409')
    d = F('1.84404095')
    gamma0 = F('0.3333')
    assert 1 < 3-rho and p/b < s < d-1
    for j in (2,3):
        assert j*(1-10*eps)-p-(b-3+j) >= F(7,10**9)
    assert 1+3*gamma0-F('1.98') == F('0.0199')
    assert F('.99')*b2>F('.6') and F('.01')**1 > F('.95')**100
    hp = 100-F(1,10**8)
    assert 94*b2>F('14.7') and 4*F('.95')*b2*hp>(F('14.7')+b2)**2
    assert hp-p+1>F('14.7') > 9*cert.pi_bounds()[1]/2+F('0.004001')
    for x in [F(1,2),p]:
        assert F(162,100)*x>(x+F('.01'))**2
    assert F('.47') < F('1.6')/(4*s) < d/(4*s) < F('.55')
    assert (F(4,3))**4*3*s > F('1.6')**4
    assert F('.55')**3333 < F('.82')**10000
    assert F(3,4)**2 > F('.5') and (1 + sum(cert.D))*s*F('1.05') < 4
    assert 0 < cert.ZETA < 1
    assert 3 - 3/d > rho
    assert min(F(56,3),F(45,2),30) > 18 and 18 - 6 - 6 == 6
    assert F(13,2) > 6 and 3*14 + 21 == 63
    assert F(198,450) < F(1,2) and 196+30 < 450
    return d


def links():
    root = Path(__file__).resolve().parent
    count = 0
    card = json.loads((root/"card.json").read_text())
    for key,ext in (("notes","*.md"),("code","*.py")):
        contents = {p.name for p in root.glob(ext)}
        assert contents == {Path(p).name for p in card[key]}
        assert all(p.startswith("math_tools/handoffs/2026-12-13/physical-audit92/")
                   for p in card[key])
    for doc in root.glob("*.md"):
        for href in re.findall(r"\]\(([^) \n]+)\)",doc.read_text()):
            path = href.partition("#")[0]
            if path and "://" not in path:
                assert (root/path).is_file(), (doc.name, path)
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("复算需要保留 Python 断言")
    print("周期基和偶步", geometry())
    print("高阶差分、反向角及分母指数", moments())
    print("有限域换轴与剪切", modular())
    print("反向表和不交像", counterexamples())
    print("合数行投影与窄坐标分组", nested())
    print("长方盒折叠倍率与选模", rectangle())
    print("双根行列式，满足中心条件及删条件出现非实交点",determinant_test())
    print("热时间三角形临界幂，两端截至小数点后 32 位",triangle())
    threshold = power_margins()
    value = cert.bound(2048)
    assert value > F('1.3731381259') > 3 - 3/threshold
    print("文稿本地链接", links())
    print("全部有理判定通过")
