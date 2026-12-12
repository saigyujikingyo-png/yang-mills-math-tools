"""Independent deterministic checks. General estimates are proved in the text."""
from cmath import exp as cexp
from fractions import Fraction as F
from itertools import product
from math import (acos, acosh, ceil, cos, cosh, exp, expm1, gcd, log2, pi,
                  prod, sin, sinh, sqrt)
from pathlib import Path
from random import Random
import re

BASE = Path(__file__).resolve().parent


def close(x, y, tol=2e-9):
    assert abs(x-y) <= tol*(1+abs(x)+abs(y)), (x, y)


def local_recursion():
    # LOCAL, A21--A23. Dyadic initial scales, binary-log iteration budget.
    for power in (28, 51, 64, 79, 131, 256, 700, 1024, 2080):
        # B = h sqrt(M*) >= h, with 2^scale replacing sqrt(M*).
        for scale in (0, power//8, power//4):
            B = F(1 << scale, 1 << power)
            b = 1 << ((power-scale-6)//2)
            assert B*b*b <= F(1, 64)
            k0 = ceil(2*log2(2+power*0.69314))+5
            count = 0
            while b > 1:
                small = ceil(B*b**3)
                assert 1 <= small < b
                if small > 1:
                    assert small <= 2*B*b**3 and small <= F(b, 32)
                b = small
                count += 1
            assert count <= k0
    # B b^2 <= 1/64 and m <= 5 b absorb the squared Taylor error.
    for b in (2, 5, 47, 95, 119):
        B = 1/F(64*b*b)
        for m in range(b, 5*b+1):
            assert B*B*m**5/(B*m**3) <= F(25, 64)
    print("A18--A23 short-window rate and iteration counts OK")


def triangle():
    # U2 with R_i(z) a signed average of four quadratic monomials.
    # For |z|max <= r each |f_i| <= r^2 and |e_i| <= 2r |z_{>=i}|.
    rng = Random(29417)
    cases = 0
    for n in (1, 2, 4, 7):
        for power in (8, 12, 18):
            r = F(1, 2**power)
            c = 1+8*n
            for _ in range(48):
                s = sorted(rng.choice((F(0), r, 2*r, c*r, F(1, 2), F(1), F(3)))
                           for _ in range(n))
                z = [r*F(rng.randrange(-15, 16), 15) for _ in range(n)]
                left = right = F(0)
                for i in range(n):
                    monomials = [(rng.randrange(n), rng.randrange(n), rng.choice((-1, 1)))
                                 for _ in range(4)]
                    rem = sum(sign*z[j]*z[k] for j, k, sign in monomials)/4
                    f = sum((sign*z[j]*z[k] for j, k, sign in monomials
                             if j < i and k < i), F(0))/4
                    assert abs(f) <= r*r
                    assert (rem-f)**2 <= 4*r*r*sum(t*t for t in z[i:])
                    left += (s[i]*z[i]+rem)**2
                    if s[i] >= c*r:
                        right += (s[i]-c*r)**2*(z[i]+f/s[i])**2
                assert left+8*n*n*r**4 >= right
                cases += 1
    # Rate powers h^2/r^2, r^4/h^2, d^2, h/d and number of tilt nets.
    r, d = F(2, 3), F(1, 3)
    assert (2-2*r, 4*r-2, 2*d, 1-d) == (r,)*4
    print("U1--U4, U19 triangular magnetic bound and balancing powers", cases)


def orbit():
    # U6. Exact exterior-square identity for a real pair; complex weighted
    # version for arbitrary unitary phases, including repeated modes.
    rng = Random(1181)
    for _ in range(400):
        a = [2.0**rng.randint(-4, 4) for _ in range(3)]
        v = [a[i]*complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for i in range(3)]
        b = [a[i]*(1-cexp(1j*rng.choice((0.0, .001, 1.3, 2.6)))) for i in range(3)]
        curl = sum(abs(b[i]*v[j]-b[j]*v[i])**2 for i in range(3) for j in range(i))
        div = abs(sum(x.conjugate()*y for x, y in zip(b, v)))**2
        close(curl+div, sum(abs(x)**2 for x in v)*sum(abs(x)**2 for x in b))

    # U11--U12. The two window times are within a factor two.
    # From S >= radial and S <= linear+error, infer S <= 5 error+40 r0^2/t.
    cases = 0
    for t, u in product((F(1), F(7, 6), F(3, 2), F(2)), repeat=2):
        for a, b, c in product((0, 1, 2, 3, 9, 21, 100), repeat=3):
            radial = (a-c)**2/t+(b-c)**2/u
            linear = (a*a+b*b)/(t+u)
            error = max(radial-linear, F(0))
            assert linear+error <= 5*error+40*c*c
            cases += 1
    print("U5--U12 weighted curl and radial energy constants", cases)


def solve(a, y):
    rows = [list(map(F, row))+[F(value)] for row, value in zip(a, y)]
    for i in range(len(y)):
        pivot = rows[i][i]
        assert pivot > 0
        rows[i] = [x/pivot for x in rows[i]]
        for j, row in enumerate(rows):
            if i != j:
                rows[j] = [x-row[i]*u for x, u in zip(row, rows[i])]
    return [row[-1] for row in rows]


def shift():
    theta, q = F(9, 4), F(1, 4)
    w = (1-q)**3/(1+q)
    assert q+1/q == theta+2 and w == F(27, 80)
    # U14. Y is a sequence with periodic or antiperiodic seam.
    # Sum the infinite geometric series by grouping equal shifts.
    for n, twist in product((3, 4, 5, 8, 11, 13), (-1, 1)):
        y = [F(i*i-3*i+1, n) for i in range(n)]
        matrix = [[(2+theta if i == j else 0) for j in range(n)] for i in range(n)]
        for j in range(n):
            matrix[j][(j+1) % n] -= twist if j == n-1 else 1
            matrix[j][(j-1) % n] -= twist if j == 0 else 1
        x = solve(matrix, [theta*t for t in y])

        def action(values, jump):
            return sum((values[(i+jump) % n]*twist**((i+jump)//n)-values[i])**2
                       for i in range(n))/2

        left = action(x, 1)+theta*sum((u-v)**2 for u, v in zip(x, y))/2
        period = n if twist == 1 else 2*n
        right = sum(w*q**(p-1)*action(y, p) for p in range(1, period+1))/(1-q**period)
        assert left == right

    # U15--U16. Arbitrary counts, including primes. No divisibility assumption.
    for B, P in ((101, 4), (421, 8), (4093, 26), (10000, 40), (65537, 90)):
        sig = [F(0)]*(P+2)
        weights = [F(0)]+[w*p*p*q**(p-1) for p in range(1, P+1)]
        c = [F(0)]*(P+2)
        for p in range(P, 0, -1):
            count = (B+p-1)//p
            last = p*count-B
            assert 0 <= last <= count
            assert (p-1)*last+p*(count-last) == B
            sig[p] = F((p-1)*last, B)
            c[p] = (weights[p]-sig[p+1]*c[p+1])/(1-sig[p])
            assert 0 < c[p] <= 2*weights[p]
        assert sum(c) == sum(weights)
        for p in range(1, P+1):
            assert weights[p] == (1-sig[p])*c[p]+sig[p+1]*c[p+1]
    print("U13--U16 exact twisted resolvent and one-circle mixtures OK")


def static():
    # SU(N) order-N triples act freely on their joint eigenvalue orbit.
    tested = 0
    for N in range(2, 13):
        for zeta in product(range(N), repeat=3):
            if gcd(N, *zeta) != 1:
                continue
            rows = [tuple(j*z % N for z in zeta) for j in range(N)]
            assert len(set(rows)) == N
            assert all(any(x != y for x, y in zip(rows[i], rows[j]))
                       for i in range(N) for j in range(i))
            tested += 1

    # U26--U27. Smallest allowed curvature and twisted finite differences.
    Tcrit, tau = 1, .91
    for n, angle in product((10, 17, 32, 65, 130), (0, pi/6, -pi/2, 2*pi/3, pi)):
        h = tau/n
        phases = [(2*pi*j+angle)/n for j in range(n) if j or angle]
        ell = [4*sin(p/2)**2/h**2 for p in phases]
        curvature = -(angle/Tcrit)**2
        assert min(1+(curvature-.001)/x for x in ell) > 0.15
        product_det = prod(abs(1-cexp(1j*p)) for p in phases)
        close(product_det, n if not angle else abs(1-cexp(1j*angle)))
        if angle:
            close(sum(1/v for v in ell), tau*tau/(4*sin(angle/2)**2))
        else:
            close(sum(1/v for v in ell), h*h*(n*n-1)/12)
    print("U22--U27 regular static SU(N) tuples and twisted determinants", tested)


def total():
    # U28--U29. Integrable tilt and radial margin.
    assert F(16, 15)*F(2, 3) < F(5, 6)
    assert F(2, 3)-F(1, 3) > 0 and 1-F(1, 3) == F(2, 3)
    for mu in (1, 4, 11, 100):
        b = F(1, 32*mu)

        def f(s):
            return s-mu*s*s if s <= b else b-mu*b*b+F(15, 16)*(s-b)

        points = [b*i/5 for i in range(20)]+[F(1, 2), F(4)]
        for s, t in product(points, repeat=2):
            assert 0 <= s-f(s) <= mu*s*s
            assert F(15, 16)*t <= f(s+t)-f(s) <= t
    print("U28--U29 total-price proof, kinetic replacement inequalities OK")


def prefactor():
    # U30. Encode roots of the determinant constraint by lifts modulo 2N.
    # Multiplication by the twist corresponds to adding the even triple 2z.
    cases = 0
    for N, z in ((2, (1, 1, 1)), (3, (0, 1, 2)), (4, (2, 3, 0)),
                 (6, (2, 3, 0)), (10, (5, 4, 8)), (12, (3, 4, 6))):
        assert gcd(N, *z) == 1
        orbits = set()
        for t in product(range(N), repeat=3):
            base = [2*a-(N-1)*u for a, u in zip(t, z)]
            orbit = frozenset(tuple((b+2*j*u) % (2*N) for b, u in zip(base, z))
                              for j in range(N))
            assert len(orbit) == N
            assert all(sum(col) % (2*N) == 0 for col in zip(*orbit))
            orbits.add(orbit)
            cases += 1
        assert len(orbits) == N*N
        det = prod(abs(1-cexp(2j*pi*j/N)) for j in range(1, N))
        close(N*N/det**3, 1/N)

    # U33--U34. Direct two-variable Gaussian integration gives the real
    # ground-to-ground overlap for normalized cross sections.
    for u, v in product((.1, .5, 1.3, 2.0), repeat=2):
        x, y = acosh(1+u/2), acosh(1+v/2)
        a, b = sqrt(u+u*u/4), sqrt(v+v*v/4)
        discr = (1+u/2+a)*(1+v/2+b)-1
        overlap = exp((x+y)/4)*sqrt(2)*(a*b)**.25/sqrt(discr)
        close(overlap**2, sqrt(sinh(x)*sinh(y))/sinh((x+y)/2))
        assert 1e-3 < overlap <= 1+1e-14
        if u == v:
            close(overlap, 1)

    # U35. Exact angular row on SU(2) conjugacy spheres.  For a sphere at
    # angle x the Riemannian orbit volume is 4 pi sin(x)^2 in the unit S^3.
    for x, velocity in product((.3, .8, 1.3, 2.6), (.1, 1., 3.)):
        for h in (.005, .0025):
            dx = h*velocity
            ss = sin(x-dx/2)*sin(x+dx/2)
            chord_log = (dx*dx-4*sin(dx/2)**2)/(2*h*h)
            row = exp(chord_log)*(-expm1(-2*ss/h**2))/(4*pi*ss)
            scaled = (row*4*pi*sin(x)**2-1)/h**2
            coeff = velocity**4/24+velocity**2/(4*sin(x)**2)
            close(scaled, coeff, .001)

    # U36. Discrete determinant including twisted, antiperiodic, negative
    # curvature, and odd or even n. Include the continuum O(h^2) rate.
    tau = .9
    for n, angle in product((9, 28, 45, 81, 160), (pi/8, pi/3, -2*pi/3, pi)):
        h = tau/n
        for lam in (-angle**2, 0., .1, 1., 2.):
            factors = [4*sin((2*pi*j+angle)/(2*n))**2+h*h*lam for j in range(n)]
            assert min(factors) > 0
            determinant = prod(factors)
            tn = (cos(n*acos(1+h*h*lam/2)) if lam < 0 else
                  cosh(n*acosh(1+h*h*lam/2)))
            continuum = cos(tau*sqrt(-lam)) if lam < 0 else cosh(tau*sqrt(lam))
            close(determinant, 2*(tn-cos(angle)))
            assert abs(determinant-2*(continuum-cos(angle))) < 4*h*h
    print("U30--U36 fixed orbits, Gaussian overlap, orbit volume, determinant", cases)


def fibre():
    # U37--U38. Toy finite covers with a non-faithful cyclic deck action on
    # the horizontal coordinate. Every admissible chain has m initial lifts
    # and a unique near lift of each next step, including the terminal one.
    for m in (2, 4, 6, 8):
        period = 9*m
        twist = 7
        for increments in product((-1, 0, 1), repeat=4):
            endpoint = sum(increments)
            g = (endpoint-twist) % 9
            classes = []
            for lift in range(m):
                point = 9*lift
                for delta in increments:
                    candidates = [(point+delta+9*t) % period for t in range(m)]
                    near = [q for q in candidates
                            if min((q-point) % period, (point-q) % period) <= 1]
                    assert len(near) == 1
                    point = near[0]
                ids = [t for t in range(m)
                       if (9*lift+twist+g+9*t-point) % period == 0]
                assert len(ids) == 1
                classes += ids
            assert len(set(classes)) == 1
        assert sum(F((-1)**i, m) for i in range(m)) == 0

    # U39. Remove the constant mode of a periodic horizontal Gaussian
    # before taking the determinant, including exactly zero curvature.
    tau = .9
    for n, lam in product((5, 12, 57, 132), (-1., -.3, 0., .2, 1.8)):
        h = tau/n
        reduced = prod(4*sin(pi*j/n)**2+h*h*lam for j in range(1, n))
        tn = (cos(n*acos(1+h*h*lam/2)) if lam < 0 else
              cosh(n*acosh(1+h*h*lam/2)))
        close(reduced, 2*(tn-1)/(h*h*lam) if lam else n**2)
        scaled = sqrt(n)/sqrt(2*pi*h*h*reduced)
        close(scaled, 1/sqrt(2*pi*n*h*h)/sqrt(reduced/n**2))
    print("U37--U39 finite cover and zero-phase determinant OK")


def documents():
    tags = []
    for file in sorted(BASE.glob("*.md")):
        body = file.read_text()
        for a, b in [(r"\(", r"\)"), (r"\[", r"\]"), (r"\begin{", r"\end{")]:
            assert body.count(a) == body.count(b), (file, a, b)
        for token in re.findall(r"\]\(([^()\s]+)\)", body):
            if not token.startswith(("http", "#")):
                assert (BASE/token.split("#", 1)[0]).is_file(), (file, token)
        tags += re.findall(r"\\tag\{([^}]+)\}", body)
    assert sorted(tags) == sorted(["U2a"]+["U"+str(k) for k in range(1, 40)])
    print("U1--U39 document links, delimiters and equation tags OK")


if __name__ == "__main__":
    local_recursion()
    triangle()
    orbit()
    shift()
    static()
    total()
    prefactor()
    fibre()
    documents()
