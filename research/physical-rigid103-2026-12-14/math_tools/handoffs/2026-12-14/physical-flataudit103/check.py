"""第 103 轮独立核对。Python 标准库，离线只读。"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import cos, exp, expm1, fsum, hypot, log, log1p, pi, sin, sqrt
from pathlib import Path
from random import Random

BASE = Path(__file__).resolve().parent.parent
VERSIONS = {
    "affinex103/ANGLE.md": "4291396d394c42b3f6856f7d2daac961ad2cefedae409a6b8df532529e1b2893",
    "affinex103/COLDPOSE.md": "c47ac2b9b32ed1f18d4ab64f504d3299e5a349b4acbb49888b79b4edb2b573d5",
    "affinex103/COUNT.md": "d8f9a7631d0ea9120af35231de6eae24e94be9b4a9a524fda56546752ce32f6a",
    "affinex103/FAMILY.md": "2be796ad210d3977ebf0cf358ad4aed5ca1b4a0e9b26f8089ea61fcaf972e0f2",
    "affinex103/FLAT.md": "2c2de1e6fc2fb0ecaf2f7fa833b69e8986e4e291819aacf7b3f59e1aafaa3b4b",
    "affinex103/README.md": "a66cbfee9c3f380d58e9634579216709272c04736c1008a6dc4437d1b7587f13",
    "affinex103/SLOW.md": "f866f98eb6b91a2a2d5fdc8b3306e45082559b68e1a973a8fc84b19b9e690370",
    "affinex103/TWO.md": "e3302a46d6ebbd22e8b5caec185dcc708a5099b5632e1a189624a50760658d06",
    "affinex103/check.py": "214b2e7df0ad718a3a34aca1a5d74084f0210d9e0322d85515ce2a6997263764",
    "rigid103/ROWS.md": "fff1520e0be6fac030805e332d6a720d205204ca95584d43067f5b5cef2cd975",
    "rigid103/POWER.md": "e3504cea26fc7cc5f7e7e411bff1994d1559c96aa20ca93f56046fea8c01de04",
}


def versions():
    changed = []
    for name, digest in VERSIONS.items():
        path = BASE / ("physical-" + name)
        if not path.exists() or sha256(path.read_bytes()).hexdigest() != digest:
            changed.append(name)
    print("audited file digests", len(VERSIONS), "changed or absent", changed)


def exact():
    # (A1) On Haar characters, every interval [1,b] attains equality.
    total = 0
    for b in range(1, 11):
        for marks in combinations(range(1, 11), b):
            multiplicity = Counter(i+j for i, j in product(marks, repeat=2))
            overlap = F(sum(multiplicity[m] for m in marks), b)
            assert overlap <= F(b-1, 2)
            if marks == tuple(range(1, b+1)):
                assert overlap == F(b-1, 2)
            total += 1
    # (A2) 4(1-x)-[(1-x^2+y^2)+(1-x^2-y^2)]=2(1-x)^2.
    for i, j in product(range(-12, 13), repeat=2):
        x, y = F(i, 12), F(j, 12)
        assert 4*(1-x)-(1-x*x+y*y)-(1-x*x-y*y) == 2*(1-x)**2
    # (T2) sqrt(17)/4 - sqrt(65)/8 > 1/100, clearing both radicals.
    z = F(17, 16)-F(65, 64)-F(1, 10000)
    assert z > 0 and z*z > 4*F(65, 64)/10000
    assert (F(5, 4)+F(1, 100))**2 < 2
    assert 6*100+1 == 601
    # (T6) Hessian lower bound after subtracting 2/3 times X^2.
    assert (2-F(2, 3))*F(3, 4) == 1
    assert F(6, 32) < F(1, 4)
    L = 4096
    kappa = F(3, 32*(L+1))
    assert 2*(L+1)*F(4, 3)*kappa == F(1, 4)
    r = F(1, 128)
    N = L/r
    assert N == 524288 and 8*2*r == F(1, 8)
    assert r*r*kappa > F(1, 2**30)
    # n = 8 * 2**N, so 512 * 64**(-n) < 2**(-30 * 2**N - 1).
    assert 6*8-30 > 9+1 and N > 0
    assert F(4,3)-F(4,5) < 1
    assert F(3*601*3,4) <= 1353
    # Normalized rows, extension times, triangle coefficient.
    assert F(37, 50) < F(31, 36)**2
    times = [F(12, 3), F(32)*F(12,20), 6*F(7,15)**2,
             8*F(7,15)**2, F(24,16), 2*F(5,7)]
    assert min(times) == F(98,75) > F(5,4)
    assert 2*F(1,4)+2*F(1,64)-4*F(1,16) == F(9,32)
    assert F(28,100) / (2*(F(1,4)+F(1,64)+F(1,16))) > F(42,100)
    # TWO: moving the split and the crossing point simultaneously.
    V = lambda x: 4*x**3 - 3*x**4
    assert V(F(11,12))-V(F(1,4)) == F(197,216)
    assert (1-V(F(11,12)))/(1-V(F(1,4))) < F(1,25)
    y0 = F(8977,10000)
    u = y0**16
    assert 2*y0**3 >= 1
    A = V(y0)/V(u)-1
    B = (V(y0)-V(u))/(1-V(u))
    f = B/(A+B)
    c = A*f
    assert 0 < B < 1 and c == B*(1-f) == V(y0)-V(u) > F(9259,10000)
    for k in range(1, 180):
        y = F(k, 128)
        x = y**16
        val = V(x)-int(x >= u)
        assert V(y)-V(x) >= A*max(val,0)+B*max(-val,0)
    print("exact windows", total, "retained times", *times)
    print("TWO exact lower threshold > 9259/10000", float(c), "crossing fraction", float(f))


def matrix_product(a, b):
    return [[fsum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def square_norm(a):
    return fsum(x*x for row in a for x in row)


def defect(a, b):
    return sqrt(fsum((x-y)**2 for r, s in zip(a, b) for x, y in zip(r, s)))


def triangles():
    # Real kernels on finite atoms. Ordinary matrix entries here absorb 1/n.
    rng = Random(71139)
    count = 0
    def phi(v):
        return hypot(1., *v)
    def excess(a, b):
        return phi(a)-(1-fsum(x*y for x,y in zip(a,b)))/phi(b)
    for _ in range(2000):
        v = [[rng.uniform(-1,1)*10**rng.uniform(-4,4) for _ in range(3)]
             for _ in range(3)]
        assert fsum(excess(v[i],v[j]) for i,j in product(range(3),repeat=2)
                    if i != j)+1e-11 >= .01*min(1,max(hypot(*a)**2 for a in v))
    for n in (3,5,8):
        for mode in ("positive", "zeros"):
            for _ in range(8):
                r = [[0.]*n for _ in range(n)]
                a = [[0.]*n for _ in range(n)]
                for i in range(n):
                    for j in range(i,n):
                        r[i][j] = r[j][i] = rng.uniform(.1,2)/n
                        if mode == "zeros" and (i+j)%4 == 0:
                            r[i][j] = r[j][i] = 0.
                        if i != j:
                            a[i][j] = rng.uniform(-2,2)/n
                            a[j][i] = -a[i][j]
                r2, ar = matrix_product(r,r), matrix_product(a,r)
                rhs = sqrt(square_norm(a))*(defect(ar,a)+defect(r2,r))
                lhs = fsum(min(r[i][j]**2,a[i][j]**2) for i,j in product(range(n),repeat=2))
                assert lhs <= 601*rhs+1e-12
                if mode == "positive":
                    first = fsum(r[i][j]*r[j][k]*r[k][i]*
                                 excess([a[j][k]/r[j][k]],[a[i][j]/r[i][j]])
                                 for i,j,k in product(range(n),repeat=3))
                    second = fsum(a[i][j]/hypot(a[i][j],r[i][j])*
                                  (r[i][j]*ar[j][i]+a[i][j]*r2[i][j])
                                  for i,j in product(range(n),repeat=2))
                    assert abs(first-second) < 2e-12 and first <= rhs+1e-12
                count += 1
    print("triangle vector checks", 2000, "finite kernel checks", count)


def derivative_norm(coeff):
    # Integral over s in (0,infinity) performed analytically, s ds weight.
    return fsum(x*y/(i+j+2)**2 for i,x in enumerate(coeff) for j,y in enumerate(coeff))


def circle():
    # Parseval and the clipped integral in T4. Numerical angular quadrature.
    ratios = []
    for n in (1,4,8,24):
        c = [1-j/(n+1) for j in range(1,n+1)]
        variance = 2*fsum(x*x for x in c)
        cut = full = 0.
        mesh = 1024
        for k in range(mesh):
            theta = 2*pi*k/mesh
            f = 1+2*fsum(x*cos(j*theta) for j,x in enumerate(c,1))
            assert f > -1e-12
            d = [-2*j*x*sin(j*theta) for j,x in enumerate(c,1)]
            g = derivative_norm(d)
            cut += min(f*f, g)/mesh
            full += g/mesh
        assert abs(4*full-variance)<1e-10 and cut > 0
        ratios.append(round(variance/cut,5))
    print("Poisson horizontal derivative, variance/clipped regression", *ratios)


def fejer():
    # q-cycle lazy random walk kernel cubed, scaled to violate op contraction.
    q, n, count = 13, 5, 80
    theta = [2*pi*j/q for j in range(q)]
    lam = [1.7*(.6+.4*cos(x))**3 for x in theta]
    r = [fsum(x*cos(m*a) for m,x in enumerate(lam)) for a in theta]
    assert max(lam)>1 and min(r)>-1e-12
    c = [1-j/(n+1) for j in range(1,n+1)]
    def deriv(a):
        return [-2*j*w*lam[j]*sin(j*a) for j,w in enumerate(c,1)]
    first = second = 0.
    for k in range(count):
        alpha = 2*pi*k/count
        weight = [(1+2*fsum(w*cos(j*(alpha-a)) for j,w in enumerate(c,1)))/q
                  for a in theta]
        assert min(weight)>-1e-13 and abs(fsum(weight)-1)<1e-12
        for z, angle in enumerate(theta):
            y = [r[(z+l)%q] for l in range(q)]
            f = fsum(v*w for v,w in zip(y,weight))
            target = lam[0]+2*fsum(w*lam[j]*cos(j*(angle+alpha))
                                     for j,w in enumerate(c,1))
            assert abs(f-target)<2e-12
            d = deriv(angle+alpha)
            for l, prob in enumerate(weight):
                first += prob*(f-y[l])**2/(count*q)
                dd = [a-b for a,b in zip(d,deriv(angle+theta[l]))]
                second += prob*derivative_norm(dd)/(count*q)
    target_a = fsum(x*x for x in lam)-lam[0]**2-2*fsum(
        (w*lam[j])**2 for j,w in enumerate(c,1))
    target_b = fsum(w*w*(1-w)*lam[j]**2 for j,w in enumerate(c,1))
    assert abs(first-target_a)<1e-11 and abs(second-target_b)<1e-11
    print("Fejer finite-group discrepancies", abs(first-target_a), abs(second-target_b))


def heat():
    # T9 exact minimization on rational half-time roots, including a repeated one.
    for roots in ([F(1),F(1),F(1,2)], [F(1),F(3,4),F(3,4),F(1,7)]):
        k,l,m = [sum(z**j for z in roots) for j in (2,3,4)]
        c = l/m
        assert sum(z*z*(1-c*z)**2 for z in roots)==k-l*l/m
        for b in (F(1), F(2), F(99,101)):
            assert sum(z*z*(1-b*z)**2 for z in roots)==k-l*l/m+m*(b-c)**2
    # One vacuum plus 2**(64*L) circles shifted by L, with gaps L.
    # Remove the common linear term before differencing the logarithms.
    for L in (1,3,6,9,15):
        def tail(t):
            return 2*fsum(exp(-L*t*k*k) for k in range(1,60))
        def residual(t):
            return log1p(tail(t)+exp(-(64*log(2)-t)*L))
        J = (residual(1)+residual(32))/2-residual(16.5)
        J2 = (residual(1)+residual(2))/2-residual(1.5)
        d = 31*L+residual(1)-residual(32)
        p = tail(1)*exp(-residual(1))
        # This models five tests only. The proof does not fix a numerical C.
        ratio = p/(-expm1(-2*J2))
        assert 0 < J2 <= J and 1 < ratio < 7
        print("shifted circles L,d,J,M/K,ratio", L, d, J, p, ratio)
    # Removing the vacuum deletes a necessary term in T10.
    for L in (1,2,4,8):
        def excited(t):
            return log1p(fsum(exp(-t*L*(m*m-1)) for m in range(2,50)))
        J2 = (excited(1)+excited(2))/2-excited(1.5)
        assert 0 < -expm1(-2*J2) < 2*exp(-3*L)
    print("vacuum deletion, M/K*=1, last normalized cost", -expm1(-2*J2))


if __name__ == "__main__":
    versions()
    exact()
    triangles()
    circle()
    fejer()
    heat()

