"""第 102 轮相对场。仅核对有限代数、自由核和组合计数。"""
from fractions import Fraction as F
from itertools import product
from math import cos, sin, pi, sqrt, prod
from random import Random


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def cross(x, y):
    return tuple(x[i-2]*y[i-1] - x[i-1]*y[i-2] for i in range(3))


def mul(p, q):
    v, w = p[1:], q[1:]
    return (p[0]*q[0]-dot(v, w),) + tuple(
        p[0]*b + q[0]*a + c for a, b, c in zip(v, w, cross(v, w)))


def inv(q):
    return (q[0],) + tuple(-v for v in q[1:])


def sub(p, q):
    return tuple(a-b for a, b in zip(p, q))


def quat_tests():
    rng = Random(102)
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    for j, b in enumerate(basis):
        image = [mul(mul(v, b), inv(v)) for v in basis[1:]]
        assert tuple(map(sum, zip(*image))) == tuple((3 if j == 0 else -1)*x for x in b)
    for _ in range(256):
        a, f, g = [tuple(rng.randrange(-6, 7) for i in range(3)) for _ in range(3)]
        s = dot(a, a)
        p = (F(1-s, 1+s),) + tuple(F(2*x, 1+s) for x in a)
        v = p[1:]
        assert mul(p, inv(p)) == basis[0]
        sq, sym = 0, 0
        for b in basis[1:]:
            d = sub(mul(mul(p, b), inv(p)), b)[1:]
            r = sub(d, tuple(2*p[0]*x for x in cross(v, b[1:])))
            assert r == tuple(2*x for x in cross(v, cross(v, b[1:])))
            sq += dot(d, d)
            sym += dot(r, r)
        assert sq == 8*dot(v, v) and sym == 8*dot(v, v)**2
        hess = p[0]*(dot(f, f)+dot(g, g))+2*mul(mul((0,)+f, p), (0,)+g)[0]
        assert hess == p[0]*dot(sub(f, g), sub(f, g))+2*dot(v, cross(f, g))
    print("四元数有理恒等式 256 组，颜色和的谱 3,-1,-1,-1")


def planar():
    # 四邻好路横穿，或八邻坏路纵穿。
    n = 4
    all_bits = (1 << (n*n))-1
    left = sum(1 << (i*n) for i in range(n))
    right, bottom = left << (n-1), (1 << n)-1
    top = bottom << (n*(n-1))

    def reaches(mask, source, sink, diagonal):
        s = source & mask
        while True:
            h = s | ((s & ~left) >> 1) | ((s & ~right) << 1)
            v = h if diagonal else s
            r = (h | v >> n | v << n) & mask
            if r == s:
                return bool(r & sink)
            s = r

    count = 0
    for q in range(all_bits+1):
        x = reaches(q, left, right, False)
        y = reaches(all_bits ^ q, bottom, top, True)
        assert x != y
        count += x
    print(f"4×4 掩码 {all_bits+1}，四邻横穿 {count}，其余有八邻纵穿")


def ising():
    for n in range(4, 12, 2):
        u = [F((-1)**(i//2)*(i+1), i+3) for i in range(n)]
        num = den = 0
        for a in product((-1, 1), repeat=n):
            w = prod(1+u[i]*a[i]*a[(i+1) % n] for i in range(n))
            num += w*a[0]*a[n//2]
            den += w
        assert num/den == (prod(u[:n//2])+prod(u[n//2:]))/(1+prod(u))
    print("周期符号环有理枚举通过，长度 4、6、8、10")


def spectral():
    rng = Random(103)
    for _ in range(96):
        n = rng.randrange(3, 22)
        data = [(rng.randrange(1, 20), rng.randrange(1, 20), rng.randrange(20, 40))
                for _ in range(7)]
        w = [sum(a*b**j*c**(n-j) for a, b, c in data) for j in range(n+1)]
        assert all(w[j]**2 <= w[j-1]*w[j+1] for j in range(1, n))
        for j in range(1, n+1):
            assert w[0]-w[j] <= j*(w[0]-w[1])
            assert w[n]**j*w[0]**(n-j) >= w[j]**n
    print("非负混合谱的整数对数凸与外推 96 组")


def alignment():
    # 相同的单步谱无法判定多步谱。左乘 i 在 (1,i,j,k) 基中交换前两轴和后两轴。
    for u in (F(1, 5), F(1, 9), F(1, 13)):
        c, s = (1-u*u)/(1+u*u), 2*u/(1+u*u)
        corr = F(1, 2)
        d = [c*c+corr*s*s, c*c-corr*s*s/3]
        assert d[0] == 1-(1-corr)*s*s and d[1] == 1-(1+corr/3)*s*s
        d += d[1:]*2
        common = [v*v for v in d]
        switched = [d[j]*d[j ^ 1] for j in range(4)]
        assert prod(common) == prod(switched)
        assert max(common) > max(switched) and dot(common, common) > dot(switched, switched)
    print("旋转对齐反向核验 3 组，相同单步谱与总行列式可有不同双步谱")


def charge_types():
    adj = {v for v in product((-1, 0, 1), repeat=3) if sum(map(abs, v)) == 1}
    common = []
    for z in product(range(-2, 3), repeat=3):
        if z == (0, 0, 0) or z in adj:
            continue
        common.append(len(adj & {sub(v, z) for v in adj}))
    assert max(common) == 2
    assert 3*(F(1, 6)+F(6-max(common), 432)) == F(19, 36)
    assert 3*(F(1, 6)+F(6, 432)) == F(13, 24)
    assert F(1, 2)+F(1, 72) < F(19, 36) < F(2, 3)
    print("非近邻位移 118 个，最多两个共同邻点，分离下端 19/36")


def gauss(n):
    for j in range(n):
        x = cos(pi*(j+0.75)/(n+0.5))
        for _ in range(10):
            a, b = 1., x
            for k in range(2, n+1):
                a, b = b, ((2*k-1)*x*b-(k-1)*a)/k
            d = n*(a-x*b)/(1-x*x)
            x -= b/d
        yield (x+1)/2, 1/((1-x*x)*d*d)


def green(n):
    # 先积第三个角，再把 [0,π]^2 对半分，在三角形内用极坐标。
    origin = near = 0.
    for (s, w), (r, v) in product(gauss(n), repeat=2):
        th = s*pi/4
        upper = pi/cos(th)
        x, y = r*upper*cos(th), r*upper*sin(th)
        h = 2*sin(x/2)**2+2*sin(y/2)**2
        val = w*v*r*upper**2/(4*pi*sqrt(h*(2+h)))
        origin += val
        near += val*(cos(x)+cos(y))/2
    assert abs(6*(origin-near)-1) < 2e-12
    return origin


def energy(radius, wired):
    # 精确求正八分之一盒上的解。x 轴关于半格 1/2 反对称，另两轴反射对称。
    pts = list(product(range(-radius, 1), range(radius+1), range(radius+1)))
    mat = []
    for i, p in enumerate(pts):
        row = [F(0)]*(len(pts)+1)
        row[-1] = F(p == (0, 0, 0))
        for dim, step in product(range(3), (-1, 1)):
            q = list(p)
            q[dim] += step
            q[1], q[2] = abs(q[1]), abs(q[2])
            sign = 1
            if q[0] == 1:
                q[0], sign = 0, -1
            q = tuple(q)
            if q in pts:
                row[i] += 1
                row[pts.index(q)] -= sign
            elif wired:
                row[i] += 1
        mat.append(row)
    for i, row in enumerate(mat):
        d = row[i]
        mat[i] = [x/d for x in row]
        for j, other in enumerate(mat):
            if j != i and other[i]:
                mat[j] = [x-other[i]*y for x, y in zip(other, mat[i])]
    return 3*mat[pts.index((0, 0, 0))][-1]


if __name__ == "__main__":
    quat_tests()
    planar()
    ising()
    spectral()
    alignment()
    charge_types()
    g = green(32)
    assert abs(g-green(24)) < 2e-13
    print(f"自由核数值 g3={g:.13f}，6g3={6*g:.13f}")
    lo, hi = F(0), F(2)
    for r in range(3):
        low, high = energy(r, True), energy(r, False)
        assert lo < low < F(1, 2) < high < hi
        print(f"最近邻 r={r}，零外延 {low} < 1/2 < 自由边 {high}")
        lo, hi = low, high
