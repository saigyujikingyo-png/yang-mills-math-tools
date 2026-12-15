"""Finite checks for R1--R14. Run with python3 -I -B check.py."""

from fractions import Fraction as F
from math import cos, exp, gcd, pi
from pathlib import Path
import re


def divisors(n):
    return [r for r in range(1, n + 1) if n % r == 0]


def mobius(n):
    k, s = 2, 1
    while k * k <= n:
        if n % k == 0:
            n //= k
            s = -s
            if n % k == 0:
                return 0
        k += 1
    return -s if n > 1 else s


def ramanujan(d, m):
    return sum(r * mobius(d // r) for r in divisors(gcd(d, m)))


def sigma(n, exponent):
    return sum((F(1, r**exponent) for r in divisors(n)), F())


def close(a, b, tol=1e-12):
    assert abs(a - b) <= tol * (1 + abs(a) + abs(b)), (a, b)


def modular_geometry():
    # Input Gram matrix [[y^2+theta^2,theta],[theta,1]].
    checks = 0
    for d in range(1, 18):
        for a in range(d):
            if gcd(a, d) != 1:
                continue
            b = pow(a, -1, d) if d > 1 else 0
            k = (1 - a*b) // d
            assert d*k + a*b == 1
            for y in [F(1, 9), F(1, 2), F(8, 3)]:
                for delta in [F(-2, 5), F(), F(4, 9)]:
                    theta = F(a, d) + delta
                    # Primitive spatial and temporal columns in the old basis.
                    s = (d*y, d*theta - a)
                    t = (b*y, b*theta + k)
                    norm = s[0]**2 + s[1]**2
                    dot = t[0]*s[0] + t[1]*s[1]
                    area = s[0]*t[1] - t[0]*s[1]
                    assert area == y
                    assert area/norm == y / (d*d*(y*y + delta*delta))
                    assert dot/norm == F(b, d) + delta / (d*d*(y*y + delta*delta))
                    checks += 1
            for T, W in [(F(1, 5), F(13, 7)), (F(5, 6), F(2, 11))]:
                y, v = (T+W)/2, (W-T)/2
                assert y*y - v*v == T*W
                yp, vp = y/(d*d*T*W), v/(d*d*T*W)
                assert yp-vp == 1/(d*d*W)
                assert yp+vp == 1/(d*d*T)
                assert 1/(d*d*(yp+vp)) == T
                assert 1/(d*d*(yp-vp)) == W
                for P, D in [(3, 0), (5, 7)]:
                    assert -y*(P+D) + v*P == -T*P - y*D
                    assert -y*(P+D) - v*P == -W*P - y*D
                checks += 1
    return checks


def mixed_comparison():
    checks = 0
    for U in [F(3, 2), F(5), F(23, 7)]:
        for V in [2*U, U, 3*U/4, U/2]:
            s, t = V + 1/U, U + 1/V
            assert s/V == t/U == 1 + 1/(U*V)
            assert V**2/s**2 == U**2/t**2
            assert s - t == (V-1/V) - (U-1/U)
            assert s/t == V/U
            for P in [F(1), F(21)]:
                for D in [F(), F(1, 23), F(54, 5)]:
                    L = P/U + s*D/2
                    assert L**2 >= (2*V/U)*P*D >= P*D
                    assert L >= (P+D)/U
                    assert P*V + s*D/2 >= L
                    checks += 1

    # In R9 the linear term must be a*Y, and the logarithm log Y.
    for T in [F(1, 11), F(2, 13), F(1, 20)]:
        for W in [F(1, 3), F(7, 4)]:
            Y, s = T+W, 1/T+1/W
            assert s-(1/T-T)+(W-1/W) == Y
            assert s*T*W == Y
            for a in range(1, 5):
                A, B = F(1, 2**a), F(1, 3**a)
                assert 1 + A*B - A - B == (1-A)*(1-B) > 0
                checks += 1
    return checks


def two_variable_scaling():
    checks = 0
    for A in [F(1, 3), F(2)]:
        for B in [F(1, 2), F(3, 4), F(5)]:
            for S in [5, 13, 47]:
                T = A/S
                W = S*B-T
                Ap, Bp = 1/(B-A/S**2), 1/A + 1/(S*W)
                assert Ap/S == 1/W
                assert Bp*S == 1/T + 1/W
                assert Bp*S/2 >= 1/W
                for P, D in [(F(1), F()), (F(7), F(1, 17))]:
                    u, v = P/S, S*D/2
                    assert (P+D)**2 - P**2 == 4*u*v + 4*v**2/S**2
                    assert A*u+B*v == P*T+(T+W)*D/2
                    assert Ap*u+Bp*v == P/W + (1/T+1/W)*D/2
                    for n in range(1, 8):
                        # r=2B/n for n>2. Geometric series for the bound.
                        if n > 2:
                            r = 2*B/n
                            z = exp(-float(r*v/2))
                            assert z**2 - z**n <= n*(z-z**2) + 1e-15
                    checks += 1
    for k in range(2, 20):
        y = F(1, k*k)
        x = F(5)
        t, r = x/y, k
        assert (t*(t-r*x)*(1/x**2-F(1, r*r)/(r*x)**2)
                == (1-F(1, k))*(1/y**2-1))
        checks += 1
    return checks


def check_arithmetic():
    # Exact Euler factors for the average of sigma_-3 over m=j (mod q).
    checks = 0
    for q in range(1, 40):
        for j in range(q):
            left = sum(F(ramanujan(d, j), q*d**4) for d in divisors(q))
            right = F(1, q)
            for p in divisors(q):
                if p < 2 or len(divisors(p)) != 2:
                    continue
                a, multiple = 0, q
                while multiple % p == 0:
                    a += 1
                    multiple //= p
                factor = sum(F(1, p**(3*k)) for k in range(a) if j % p**k == 0)
                factor *= 1-F(1, p**4)
                if j % p**a == 0:
                    factor += F(1, p**(3*a))
                right *= factor
            assert left == right > 0
            checks += 1
        assert sum((sum(F(ramanujan(d, j), q*d**4) for d in divisors(q))
                    for j in range(q)), F()) == 1
        for j in range(q):
            for d in divisors(q):
                numeric = sum(cos(2*pi*a*j/d) for a in range(d) if gcd(a, d) == 1)
                close(numeric, ramanujan(d, j), 1e-10)
    assert F(1, 2)*(1+F(1, 16)) == F(17, 32)
    assert F(1, 2)*(1-F(1, 16)) == F(15, 32)
    for n in range(1, 90):
        # The s=1 finite part has nonintegral normalized single-mode weight.
        p = n + 1
        while len(divisors(p)) > 2:
            p += 1
        assert n*sigma(p, 1) == n+F(n, p)
        assert (n*sigma(p, 1)).denominator == p
        checks += 1
    return checks


def check_continuous_kernel():
    # Independent midpoint quadrature after x=tan(s) in the Fourier kernel.
    # There are no probabilistic tests and no external integration libraries.
    from math import tan
    errors = []
    for k in [0.0, 0.125, 0.75, 2.0, 4.0]:
        n = 200000
        ds = pi/(2*n)
        value = 2*ds*sum(cos(k*tan((j+0.5)*ds))*cos((j+0.5)*ds)**2
                         for j in range(n))
        exact = pi/2*(1+k)*exp(-k)
        close(value, exact, 1e-8)
        errors.append(abs(value-exact))
    # Check the leading derivative coefficient of the R3 transform.
    for A in [F(1, 3), F(4, 3)]:
        for d in range(1, 10):
            B1, B2 = F(2, 3), F(5, 3)
            # c(y) = w*y^2/4, y = S/(A d^2)+1/(2 B d^2)+o(1).
            coef = (F(1, 2)/(A*d*d)) * (1/(2*B1*d*d)-1/(2*B2*d*d))
            assert coef == (1/B1-1/B2)/(4*A*d**4)
    return max(errors)


def short_windows():
    checks = 0
    # In the complex inversion r_B stays strictly interior, and the phase
    # has a first derivative away from zero or definite second derivative.
    for Y in [3, 5, 17, 79, 1000]:
        for y in [F(Y), F(3*Y, 2), F(2*Y), F(-Y), F(-2*Y)]:
            for p in [F(1, 5), F(1), F(9)]:
                for coef in [F(1, 3), F(1, 2), F(2, 3), F(3)]:
                    a = p*Y*Y*coef
                    slope = -p+a*(y*y-1)/(1+y*y)**2
                    curve = 2*a*y*(3-y*y)/(1+y*y)**3
                    if a <= p*Y*Y/2:
                        assert abs(slope) >= p/2
                    else:
                        assert abs(curve) >= p/(100*Y)
                    checks += 1
    for y in [-10, -1, 0, 7, 50]:
        T = (1-1j*y)/1000
        for B in [0.5, 1.5]:
            W = 2*B-T
            for d in [1, 2, 7]:
                v = 1/(d*d*T)
                r = 1/(d*d*W)
                close(v.real, 1000/(d*d*(1+y*y)))
                close(v.imag, 1000*y/(d*d*(1+y*y)))
                assert r.real > 0
                for P in [2*pi, 10*pi]:
                    for D in [0, 1.0, 10]:
                        close(-T*(P+D/2)-W*D/2, -T*P-B*D)
                        checks += 1
    # J=S^alpha, and the two integrated errors from R17.
    for alpha in [F(1, 3), F(1, 2), F(2, 3), F(3, 4), F(4, 5)]:
        assert alpha/2-2 < 0
        assert 9*alpha/2-4 < 0
        assert alpha/2-1 < 0
        assert (5*alpha/2-2 == 0) == (alpha == F(4, 5))
        assert (5*alpha/2-2 <= 0)
        checks += 1
    assert 1-F(4, 5) == F(1, 5)
    return checks


def inverse_hyperbolic():
    from cmath import acosh as complex_acosh, cosh as complex_cosh
    from math import acosh, asinh, cosh, log, sqrt
    checks = 0
    for real in [0, 0.001, 0.1, 0.9, 1.5, 2.5]:
        for imag in [-1.56, -1.25, -0.03, 0, 0.03, 1.25, 1.56]:
            U = complex_cosh(complex(real, imag))
            assert U.real > 0
            close(abs(complex_acosh(U).imag), abs(imag))
            close((abs(U+1)-abs(U-1))/2, cos(imag))
            checks += 1
    for p in range(1, 7):
        for q in range(7):
            for m in range(1, 14):
                # D=mass squared. Work with E^2 and E*E' to stay rational.
                D = F(m, 9)
                E2 = p*p + q*q + D
                for h in [-2, -1, 0, 1, 2]:
                    EEprime = h*D
                    # s=q/E, so E*(E-s*q)=E^2-q^2.
                    lhs = (EEprime+q*q)**2
                    rhs = (E2-q*q)**2-p*p*(E2-q*q)
                    assert rhs == D*(p*p+D)
                    assert (lhs <= rhs) == ((EEprime+q*q)**2 <= D*(p*p+D))
                    close(asinh(sqrt(D)/p), acosh(sqrt(E2-q*q)/p))
                    checks += 1
    # Equality in R20 and the small-step comparison used for R22.
    for Y in [F(1, 3), F(1, 2), F(1), F(3, 2), F(7)]:
        close(acosh((Y+1/Y)/2), abs(log(Y)))
        delta = abs(log(Y))
        for n in [1, 2, 4, 8, 16, 32, 64]:
            product = cosh(delta/n)**n
            assert 1 <= product <= exp(delta**2/(2*n)) + 1e-12
            if n > 1:
                assert product <= previous + 1e-12
            previous = product
            checks += 1
    return checks


def check_document():
    readme = Path(__file__).with_name("README.md")
    body = readme.read_text(encoding="utf-8")
    assert re.findall(r"\\tag\{R(\d+)\}", body) == [str(x) for x in range(1, 23)]
    links = re.findall(r"\]\(([^()]*?\.md)\)", body)
    for link in links:
        assert (readme.parent / link).is_file(), link
    return len(links)


if __name__ == "__main__":
    print("geometry", modular_geometry())
    print("mixed", mixed_comparison())
    print("scaling", two_variable_scaling())
    print("arithmetic", check_arithmetic())
    print("max quadrature discrepancy", f"{check_continuous_kernel():.3g}")
    print("short windows", short_windows())
    print("inverse hyperbolic", inverse_hyperbolic())
    print("local links", check_document())
    print("finite checks passed")
