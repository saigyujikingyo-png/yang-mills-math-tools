"""第 103 轮幂等式、指数核及 Wilson 回代。Python 标准库，离线只读。"""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import cos, exp, factorial, fsum, log, pi, sin, sqrt
from pathlib import Path
from random import Random

UPSTREAM = Path(__file__).resolve().parent.parent / "physical-flataudit103"
DIGESTS = {
    "TRIANGLE.md": "a88788de8e49fe8f0e089285e618239b57378ce8319468f4a09a8c56b16ddf53",
    "CONSTANT.md": "53bf88b5e085e37e3d39a98d228336b76849a3bc751984fa98bd9a53db0dd635",
    "README.md": "6ada336934717074fd07a7dc3d5695aa7f81fc8f5a7056b57e31fd17eb3c3f1d",
}
C = F(1, 4000000)
W = 9


def exact():
    changed = [key for key, digest in DIGESTS.items()
               if not (UPSTREAM/key).is_file()
               or sha256((UPSTREAM/key).read_bytes()).hexdigest() != digest]
    print("upstream changed or absent", changed)

    def lower(x, n):
        return sum(x**k/factorial(k) for k in range(n+1))

    p = F(15, 8)
    a, b = p*p/(p-1), (2-p)*(p-1)/2
    assert (a, b) == (F(225, 56), F(7, 128))
    assert (2-p)**2/(a*(2/p)*(2/p-1)) == b
    assert 16*(1-p/2) == 1
    assert lower(F(7, 10), 6) > 2
    d = 4*b/(3*(4-p))
    L0 = 2*(p+2)/d
    assert L0 == F(1581, 7)
    bound = 4*L0*16*F(7, 10)*(a-1)
    assert bound < 32000
    assert 3**15*32000**8 < 1500000**7
    assert 3*1500000 == 2*(1501-1)**2 < 2*(2000-1)**2
    assert F(6, 64) < F(1, 9) and F(3, 8)*2/F(3, 2) == F(1, 2)
    assert F(1, 2) - F(1, 32) > 0 and 2**2*F(1, 32) == F(1, 2)/4
    assert F(2, 1024) == F(1, 512) and 20**2 < 511
    assert F(9, 10)*F(511, 512) > F(8, 9)
    assert lower(F(220, W)-2, 90) > 512/C
    assert 440*F(9, 8)/C == 495/C == 1980000000
    assert 4*495/C < 2000**3
    assert 2*(1/C+2000)**2 == 32032008000000
    assert lower(F(220-1-W, W), 90) > 64*W*4/C
    assert lower(F(240-1-W, W), 90) > 64*W*16/C
    assert 128*240*10000*C < 288
    # Rational points u=x^8, w=y^15 make all Bellman powers rational.
    # The diagonal x=y tests the boundary w=u^p of the convex domain.
    samples = [(F(i, 3), F(j, 3)) for j in range(1, 8) for i in range(1, j+1)]
    def bellman(x, y):
        return a*y**16-x*y**15
    for (x, y), (t, z) in product(samples, repeat=2):
        du = t**8-x**8
        dw = z**15-y**15
        grad_u, grad_w = -y**15/(8*x**7), (2*a/p)*y-x
        remainder = bellman(t, z)-bellman(x, y)-grad_u*du-grad_w*dw
        assert remainder >= d*(y**15/x**7)*du**2/(t**8+x**8)
    print("exact convex remainders", len(samples)**2)
    for m, s in product(range(1, 18), (F(1, 17), F(1, 3), F(7), F(11, 8))):
        rho = F(1, 2**16)
        gamma = 1-rho**2
        q = lambda u: 1/(1+(m*u)**2)
        assert (rho**2 + gamma*q(s))*q(rho*s) == q(s)
        assert rho*m*rho*s*q(rho*s)+gamma*m*s*q(s)*q(rho*s) == m*s*q(s)
    print("exact Bellman upper bound", bound, "support constant", 1500000)
    print("exact Chowla and heat constants", 495/C, 2*(1/C+2000)**2)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def triangles():
    points = []
    for direction in ((F(1), F(0)), (F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13))):
        for scale in (F(-5), F(-1), F(-1, 4), F(0), F(1, 3), F(1), F(17)):
            v = tuple(scale*d for d in direction)
            z = tuple(vv/max(1, abs(scale)) for vv in v)
            points.append((v, z))
    for a, b in product(points, repeat=2):
        v = add(a[0], b[0])
        z = add(a[1], b[1])
        assert dot(v, z) >= dot(z, z)
    for a, b, d in product(points, repeat=3):
        x, y, z = a[1], b[1], d[1]
        sums = (add(x, y), add(y, z), add(z, x))
        t = add(add(x, y), z)
        assert sum(dot(s, s) for s in sums) == sum(dot(s, s) for s in (x, y, z, t))

    rng = Random(103291)
    for case in range(40):
        n = 3+case % 4
        pairs = list(product(range(n), repeat=2))
        r = [[F(0)]*n for _ in range(n)]
        v = [[F(0)]*n for _ in range(n)]
        for i, j in pairs:
            if i <= j:
                r[i][j] = r[j][i] = F(rng.randint(0, 25), 16)
            if i < j:
                v[i][j] = F(rng.randint(-10, 10), 9)
                v[j][i] = -v[i][j]
        h = e = d = dplus = total = F(0)
        for i, j in pairs:
            f, a = r[i][j], v[i][j]
            z = a/max(f, abs(a)) if a else F(0)
            h += min(f*f, a*a)
            ra = sum(r[i][k]*v[k][j] for k in range(n))
            defect = sum(r[i][k]*r[k][j] for k in range(n))-f
            e += f*z*(a-ra)
            d += defect*(2*a*z-f*z*z)
            dplus += max(defect, F(0))*abs(a)
            total += f*f*z*z
        assert h == total and h <= 2*e+d <= 2*e+2*dplus
    print("exact vector triples", len(points)**3, "signed kernel inequalities", 40)


def resolvent():
    # Trigonometric polynomials with nonnegative values. The scale integral
    # defining S^2 is evaluated analytically with its full frequency Gram matrix.
    records = []
    for n in (1, 2, 6, 13):
        coeff = [1-j/(n+1) for j in range(1, n+1)]
        mesh = 512
        variance = 2*fsum(x*x for x in coeff)
        gram = [[0.5 if i == j else i*j*log(j/i)/(j*j-i*i)
                 for i in range(1, n+1)] for j in range(1, n+1)]
        energy = clipped = 0.0
        for k in range(mesh):
            theta = 2*pi*k/mesh
            f = 1+2*fsum(b*cos(i*theta) for i, b in enumerate(coeff, 1))
            a = [2*b*sin(i*theta) for i, b in enumerate(coeff, 1)]
            sq = dot(a, [dot(row, a) for row in gram])
            assert f > -1e-12 and sq > -1e-12
            energy += sq/mesh
            clipped += min(f*f, sq)/mesh
        assert abs(2*energy-variance) < 2e-10 and clipped >= float(C)*variance
        records.append(round(variance/clipped, 6))
        for s in (0.03, 0.12, 1, 5):
            left = right = mass = 0.0
            for k in range(mesh):
                angle = 2*pi*k/mesh
                b = [2*c*cos(i*angle) for i, c in enumerate(coeff, 1)]
                g = 1+fsum(b)
                u = 1+fsum(c/(1+(i*s)**2) for i, c in enumerate(b, 1))
                v = fsum(2*i*s*c*sin(i*angle)/(1+(i*s)**2)
                         for i, c in enumerate(coeff, 1))
                assert u >= abs(v)-1e-12
                left += g*v*v/u/mesh
                right += (v*v-v**4/(3*u*u))/mesh
                mass += v*v/mesh
            # Periodic trapezoidal quadrature, not a certified integration.
            assert abs(left-right) < 2e-6 and left >= 2*mass/3-2e-6
    print("resolvent variance/clipping ratios", *records)


def finite_lift():
    # q-periodic convolution, heat eigenvalues, exact finite Fejer lift on
    # another circle sampled at more than four times its Fourier degree.
    q, degree, mesh = 13, 5, 37
    theta = [2*pi*j/q for j in range(q)]
    lam = [6*(.62+.38*cos(a))**3 for a in theta]
    kernel = [fsum(x*cos(k*a) for k, x in enumerate(lam)) for a in theta]
    assert min(kernel) > -1e-11
    c = [1-abs(j)/(degree+1) for j in range(-degree, degree+1)]
    spectrum = [w*lam[j % q] for j, w in zip(range(-degree, degree+1), c)]
    energy = defect = 0.0
    for i, a in enumerate(theta):
        for j in range(mesh):
            z = 2*pi*j/mesh
            weights = [(1+2*fsum((1-m/(degree+1))*cos(m*(z-t))
                                 for m in range(1, degree+1)))/q for t in theta]
            f = fsum(w*kernel[(i+k) % q] for k, w in enumerate(weights))
            roots = list(zip(range(-degree, degree+1), spectrum))
            direct = fsum(l*cos(m*(a+z)) for m, l in roots)
            error = fsum(l*(l-1)*cos(m*(a+z)) for m, l in roots)
            assert f > -1e-11 and abs(direct-f) < 1e-10
            energy += (f-lam[0])**2/(mesh*q)
            defect += error**2/(mesh*q)
    assert abs(energy-(fsum(t*t for t in spectrum)-lam[0]**2)) < 1e-9
    assert abs(defect-fsum(t*t*(t-1)**2 for t in spectrum)) < 1e-8
    for v in product(range(-2, 3), repeat=3):
        if v != (0, 0, 0):
            assert sum(dot(v, (1, k, k*k)) == 0 for k in range(1, 30)) <= 2
    print("finite lift angular energy and defect", round(energy, 6), round(defect, 6))


def truncation():
    # Use an intentionally large cutoff here so that a substantial part of
    # each odd field is dropped. This tests the projection cost independently
    # of the very small threshold in the theorem.
    mesh = 251
    angles = [2*pi*k/mesh for k in range(mesh)]
    for indices in ((1, 2), (2, 7, 13), (1, 5, 7, 22, 59)):
        k = 9/4 if indices == (1, 2) else 2*len(indices)
        f = [k+2*fsum(cos(m*x) for m in indices) for x in angles]
        assert min(f) >= -1e-10
        for s in (0.07, 0.8):
            a = [fsum(2*m*s*sin(m*x)/(1+(m*s)**2) for m in indices)
                 for x in angles]
            threshold = 0.7*sqrt(fsum(y*y for y in a)/mesh)
            b = [x if abs(x) > threshold else 0.0 for x in a]
            assert 1 < sum(x == 0 for x in b) < mesh and abs(fsum(b)) < 1e-10
            def convolve(v):
                return [fsum(v[j]*f[(i-j) % mesh] for j in range(mesh))/mesh
                        for i in range(mesh)]
            assert max(abs(x-y) for x, y in zip(convolve(a), a)) < 1e-10
            assert max(abs(x-y-k*(k-1)) for x, y in zip(convolve(f), f)) < 1e-10
            cost = fsum((x-y)**2 for x, y in zip(convolve(b), b))
            dropped = fsum((x-y)**2 for x, y in zip(a, b))
            assert cost <= dropped+1e-10
    print("odd convolution truncations", 6)
    # The Fejer counterexample to dropping the near-projection assumption.
    for n in (2, 6, 64, 512):
        coeff = [1-F(k, n+1) for k in range(1, n+1)]
        var = sum(x*x for x in coeff)
        defect = sum(x*x*(1-x)**2 for x in coeff)
        assert var == F(n*(2*n+1), 6*(n+1))
        assert defect == F((n+1)**4-1, 30*(n+1)**3)
    print("Fejer defect/variance", float(defect/var))


def large_roots():
    for ratio in (1.5, 1.75):
        for length in (40, 80, 160):
            n = int(exp(ratio*length))
            eta = exp(length/2)
            def moving(t):
                return 2*n*exp(-t*length)*fsum(exp(-t*length*m*m) for m in range(1, 8))
            def heat(t):
                return 1+n*exp(-t*length)+moving(t)
            old = 1-heat(1.5)**2/(heat(1)*heat(2))
            low = moving(1)
            new = (128/float(C)**2*low+32*220/float(C)*(eta-1))/heat(1)
            assert old > .999 and moving(1)/heat(1) < new
            if ratio == 1.75 and length == 160:
                assert new < 1e-6
            print("L, log N/L, best centered cost/K, split upper/K",
                  length, ratio, f"{old:.8g}", f"{new:.8g}")


def short_window():
    # L=4*k*log(2). Every heat root at j/4 is rational. Include m=0,1,2
    # and bound m>=3 by a geometric progression of ratio z^(-7*j).
    k = 150
    z = F(2**k)
    def bounds(j):
        base = 1+z**(8-j)*(1+2*z**(-j)+2*z**(-4*j))
        tail = 2*z**(8-j-9*j)/(1-z**(-7*j))
        return base, base+tail
    a, A = bounds(4)
    b, B = bounds(5)
    d, D = bounds(6)
    e, E = bounds(8)
    assert F(49, 100) < 1-D**2/(a*e) <= 1-d**2/(A*E) < F(51, 100)
    assert 0 < a-B**2/d
    q = A-b**2/D
    assert q/a < 2/z**2
    assert q*(B/d)**4 < 2*z**6
    # R<=2*z^2, hence B<=z^(4/3). This B is the threshold of SHORT.md,
    # distinct from the capital B above that bounds a heat trace.
    assert 4*(1+(2*k+1)*F(7, 10)) < 10000
    threshold = F(2**(4*k//3))
    assert threshold**3 == z**4
    upper = 288*threshold*q/(a*C**2)
    assert upper < F(1, 10**14)
    print("certified short-window M/K upper", float(upper), "old relative cost in (.49,.51)")
    # Invariance of U under any common exponential shift. Use rational
    # fourth-time multipliers and keep a repeated zero root.
    for roots in ((F(1), F(1), F(1, 5)), (F(1), F(3, 5), F(5, 7))):
        x, y, z0 = [sum(t**j for t in roots) for j in (4, 5, 6)]
        h = y/z0
        q0 = x-y*y/z0
        assert q0 == sum(t**4*(1-h*t)**2 for t in roots)
        for a0 in (F(1, 3), F(1), F(4, 3), F(91)):
            X, Y, Z = x*a0**4, y*a0**5, z0*a0**6
            assert X-Y*Y/Z == q0*a0**4
            assert (X-Y*Y/Z)*(Y/Z)**4 == q0*h**4 >= h**4*(1-h)**2


if __name__ == "__main__":
    exact()
    triangles()
    resolvent()
    finite_lift()
    truncation()
    large_roots()
    short_window()
