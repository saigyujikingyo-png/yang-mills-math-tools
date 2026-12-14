"""离线标准库复算。精确数、有限回归及原稿版本核对分开。"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import comb, cos, exp, fsum, log, pi, sin, sqrt
from pathlib import Path
from random import Random


def versions():
    base = Path(__file__).resolve().parent.parent / "physical-flataudit103"
    expected = {
        "TRIANGLE.md": "a88788de8e49fe8f0e089285e618239b57378ce8319468f4a09a8c56b16ddf53",
        "CONSTANT.md": "53bf88b5e085e37e3d39a98d228336b76849a3bc751984fa98bd9a53db0dd635",
    }
    changed = [k for k, digest in expected.items() if not (base / k).exists()
               or sha256((base / k).read_bytes()).hexdigest() != digest]
    print("audited files", len(expected), "absent or changed", changed)


def exact_constants():
    # 原 T6、T7 的几何和显式链长。
    assert (2 - F(2, 3)) * F(3, 4) == 1
    delta, L, radius = F(1, 1024), 4096, F(1, 128)
    kappa = F(3, 32 * (L + 1))
    assert 6**2 * delta < F(1, 4)**2
    assert L * delta == 4 and (2*L + 2) * F(4, 3) * kappa == F(1, 4)
    assert 2*L*(F(4, 3) - F(4, 5)) < 2*L
    assert L / radius == 524288 and 16 * radius == F(1, 8)
    assert radius**2 * kappa > F(1, 2**30) and 6*8 - 30 > 10

    # H1、H3 和非负、实值情形的 M_1 下界。
    assert 2 * F(1, 2) == 1 and F(2, 3) * F(1, 2) == F(1, 3)
    eps = F(1, 8)
    assert F(22, 9)**2 < 6 and F(5, 7)**2 > F(1, 2)
    assert (1-eps)**2 * F(22, 9) / (4*(1+eps)) - eps*F(5, 7) > F(8, 25)
    assert F(2, 3)*eps**2*F(8, 25)**2 >= F(1, 1000)

    p, r, q = F(7, 4), F(1, 4), F(8, 7)
    assert q == 2/p and r+p == 2
    # H4 中 L/A=32 是二次约束的较大根。
    j = 1 / (q*(q-1))
    assert j == F(49, 8) and 32 * r*(1-r) > 1
    assert (32*r*(1-r)+1)**2 == 4*r*r*32*j
    assert 1 + F(3, 16)*32 + F(1, 2)*14 == 14 and 32*j == 14**2
    assert 4*(p-1) * 4 + 4*F(7, 4) == 19
    assert (2*14**2 - 14)**2 > 19**2 * 2 * 14**2 and 32 < 6**2
    assert (14+6)**2 == 400
    # H5 和 H6。用 pi>3 和 Gamma(17/16)<=1。
    a = F(1, 10)
    assert 0 < a < r and 1+p/2 < 2 and (1+a)**4 < 100*a*(r-a)
    assert 2**8*8 < 3**7
    assert 32*10*64 == 20480 and 400*10*64 == 256000
    C0, Csign = 7_300_000, 2*10**14
    assert 3**7 * 20480**4 < C0**3
    assert 1000**7 * 256000**4 < Csign**3
    assert F(5, 2)*Csign == 5*10**14
    assert (4_000 - 1)**2 >= 2*C0
    CD, CS = C0 + 4_000, 3*C0 + 4_000
    assert (CD, CS) == (7_304_000, 21_904_000)
    assert 2703**2 > CD and 4*(CD+2703)**2 < 214_000_000_000_000
    assert 3*214_000_000_000_000 == 642_000_000_000_000
    # H10，H12，二进分解的好函数、坏函数、加倍弧。
    assert 1 + F(3, 4) + F(3, 4)**2/2 > 2
    assert 2 + 2/F(2, 3)**2 + F(3, 2)/F(1, 3) == 11
    assert 22*2*CD == 321_376_000
    # 对 Z=U'-bW' 的二阶型按有理值核对。
    for b, du, dw in product(map(lambda k: F(k, 4), range(-4, 5)), repeat=3):
        z = du-b*dw
        original = 2*du**2-4*p*b*du*dw+p*(p+1)*b*b*dw*dw
        split = 2*z*z-4*(p-1)*b*z*dw-r*(p-1)*b*b*dw*dw
        assert original == split
        assert 2*b*du-p*b*b*dw == 2*b*z+r*b*b*dw
    print("exact constants, Gaussian comparison and signed Hessian passed")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def exact_triangles():
    unit = [(F(1), F(0)), (F(-1), F(0)), (F(0), F(1)), (F(0), F(-1)),
            (F(3, 5), F(4, 5)), (F(-4, 5), F(3, 5))]
    points = []
    for direction in unit:
        for radius in (F(0), F(1, 4), F(1), F(7, 3), F(19)):
            v = tuple(x*radius for x in direction)
            z = tuple(x*min(radius, 1) for x in direction)
            points.append((v, z, max(0, radius-1)))
    checks = 0
    for sample in combinations(points, 3):
        v, z, r = zip(*sample)
        total = tuple(map(sum, zip(*z)))
        left = sum(dot(z[i], plus(v[i], v[j])) for i, j in product(range(3), repeat=2)
                   if i != j)
        base = sum(dot(x, x) for x in z)
        extra = dot(total, total)+sum(t*(1+dot(x, total)) for t, x in zip(r, z))
        assert left == base+extra and extra >= 0
        checks += 1
    # 有理标量有限矩阵，权重吸收在矩阵元中，包含零核和非收缩矩阵。
    rng = Random(103214)
    strict_sign = 0
    for n in (3, 4, 7):
        for trial in range(60):
            R = [[F(0)] * n for _ in range(n)]
            A = [[F(0)] * n for _ in range(n)]
            for i in range(n):
                for j in range(i, n):
                    R[i][j] = R[j][i] = F(rng.randint(0, 5), 2*n)
                    if i != j:
                        A[i][j] = F(rng.randint(-9, 9), 2*n)
                        A[j][i] = -A[i][j]
            witness = n == 3 and trial == 0
            if witness:
                R = [[F(x) for x in row] for row in ((1, 1, 0), (1, 1, 1), (0, 1, 1))]
                A = [[F(x) for x in row] for row in ((0, 1, 1), (-1, 0, 1), (-1, -1, 0))]
            b = first = second = wrong_zero = F(0)
            for i, j in product(range(n), repeat=2):
                a, r = A[i][j], R[i][j]
                z = a/max(r, abs(a)) if r or a else F(0)
                h = 2*z*a-r*z*z
                assert 0 <= h <= 2*abs(a)
                b += min(r*r, a*a)
                first += 2*r*z*(dot(A[j], R[i])-A[j][i])
                second += h*(dot(R[i], R[j])-r)
                if not r:
                    wrong_zero += h*dot(R[i], R[j])
            assert b <= first + second
            if witness:
                assert (b, first, second, wrong_zero) == (4, -4, 8, 4)
                assert b > first + second - wrong_zero
            strict_sign += first < 0 or second < 0
    print("exact Huber triangles", checks, "kernels", 180, "signed summands", strict_sign)

def gram(m, n, mode):
    if mode == "poisson":
        return m*n/(m+n)**2
    if mode == "resolvent":
        return 1.0 if m == n else 2*m*n*log(m/n)/(m*m-n*n)
    raise ValueError(mode)


def square(modes, coefficients, mode):
    return fsum(x*y*gram(m, n, mode) for m, x in zip(modes, coefficients)
                for n, y in zip(modes, coefficients))


def spectral_trials():
    # 对两个平方函数分别用闭式 Gram 矩阵，避免用同一数值积分自证。
    examples = [([1], 2), ([1, 2], 9/4), ([1, 3, 5], 6), ([3, 9, 15, 21], 8)]
    samples = 4096
    for modes, K in examples:
        n = 2*len(modes)
        full = poisson = minimum = residual = l1 = 0.0
        for i in range(samples):
            x = (2*i + 1)*pi/samples
            f = K+2*fsum(cos(m*x) for m in modes)
            assert f >= -1e-12
            coefficients = [-2*sin(m*x) for m in modes]
            d2 = square(modes, coefficients, "resolvent")
            p2 = square(modes, coefficients, "poisson")
            assert -1e-12 <= d2 <= 5*p2+1e-12
            d = sqrt(max(0.0, d2))
            h = d2/f if d < f else 2*d-f
            full += d2/samples
            poisson += p2/samples
            l1 += d/samples
            minimum += min(f*f, d2)/samples
            residual += h*K*(K-1)/samples
        assert abs(full-n) < 2e-11 and abs(4*poisson-n) < 2e-11
        assert 0 < minimum <= residual <= 2*K*(K-1)*l1+1e-12
        assert l1 <= K*(2+11*max(0, log(n/K**2)))
        print("Chowla n,K,clipped,H7 residual,L1", n, K,
              round(minimum, 6), round(residual, 6), round(l1, 6))

    # 中点积分核对正弦乘子。解析值在 e^(-ay) sin y 上取。
    for a in (1/7, 1., 5/3, 13.):
        step = 0.0002/a
        numerical = step*fsum(exp(-a*y)*sin(y)
                              for y in ((j+.5)*step for j in range(160000)))
        assert abs(a*numerical-a/(a*a+1)) < 2e-8
    # 反例。重复的频率留下非零卷积余项，有限群非零字符原样成投影。
    assert 2**2-2 == 2
    for q in (3, 5, 8, 12):
        values = [sum(cos(2*pi*j*m/q) for m in range(1, q)) for j in range(q)]
        assert abs(min(values)+1) < 1e-12
        R = [1+x for x in values]
        assert max(abs(sum(R[k]*R[(j-k) % q] for k in range(q))/q - R[j])
                   for j in range(q)) < 1e-12
    # 方向近似。给定整标记的坏方向至多两个。
    for u, v, w in product(range(-5, 6), repeat=3):
        if u or v or w:
            assert sum(u+v*j+w*j*j == 0 for j in range(15)) <= 2
    print("counterexamples and 1330 integer labels passed")


def weighted_identity():
    # g=(1+cos x)^4, g^(7/4)=(1+cos x)^7。固定尺度比较空间分部积分和热方程。
    def coefficients(k):
        return [comb(2*k, k+j)*(2 if j else 1)/2**k for j in range(k+1)]

    c, h = coefficients(4), coefficients(7)
    mesh = 2048
    error = 0
    p, r = 7/4, 1/4
    for t in (0.0625, 0.25, 0.5, 1.0, 3.0):
        direct = byparts = dtime = hessian = 0.
        for i in range(mesh):
            x = (2*i+1)*pi/mesh
            cs = [cos(m*x) for m in range(8)]
            ss = [sin(m*x) for m in range(8)]
            def value_and_derivatives(coeff):
                vals = [z*exp(-m*m*t) for m, z in enumerate(coeff)]
                return (fsum(z*cs[m] for m, z in enumerate(vals)),
                        -fsum(m*z*ss[m] for m, z in enumerate(vals)),
                        -fsum(m*m*z*cs[m] for m, z in enumerate(vals)))
            W, Wp, Wpp = value_and_derivatives(c)
            H, Hp, Hpp = value_and_derivatives(h)
            dtime += (Hpp*W**r+r*H*W**(r-1)*Wpp)/mesh
            hessian += (r*(1-r)*H*W**(-p)*Wp**2-2*r*Hp*W**(r-1)*Wp)/mesh
            u = fsum(z*cs[m]/(1+(m*t)**2) for m, z in enumerate(c))
            d = -fsum(t*m*z*ss[m]/(1+(m*t)**2) for m, z in enumerate(c))
            g = (1+cs[1])**4
            assert abs(d) <= u + 1e-12
            direct += (g/u)*d*d/mesh
            byparts += (d*d - d**4/(3*u*u))/mesh
        error = max(error, abs(direct-byparts), abs(dtime-hessian))
    assert error < 1e-9
    print("resolvent weighted H1 and heat H4, max absolute mismatch", error)


if __name__ == "__main__":
    versions()
    exact_constants()
    exact_triangles()
    weighted_identity()
    spectral_trials()
