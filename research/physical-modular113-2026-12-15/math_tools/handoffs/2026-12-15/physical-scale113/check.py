"""Read-only arithmetic and numerical checks for the scale limits in #113."""

from fractions import Fraction as Q
from math import cos, exp, fsum, gcd, hypot, isclose, pi, sin, sqrt
from pathlib import Path
import re


def divisors(n):
    assert n > 0
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    sign = 1
    d = 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            sign = -sign
        d += 1
    return -sign if n > 1 else sign


def ramanujan(d, m):
    return sum(j * mobius(d // j) for j in divisors(gcd(d, m)))


def sigma(n, degree):
    return sum(Q(1, j**degree) for j in divisors(n))


def verify_cumulative():
    # E integration at a fixed momentum, including its threshold delta.
    count = 0
    for p in range(7):
        for energy in range(p, 12):
            a = energy**2 - p**2
            for upper in range(1, 15):
                weight = Q(3, 5)
                cut = 2 * weight * (max(0, upper - energy) +
                                    energy * (energy <= upper))
                assert cut == 2 * upper * weight * (a <= upper**2 - p**2)
                count += 1
    # A model saturating S5 in the downwards direction on the threshold.
    # Its positive-mass remainder has a threshold gap scaling as 1/Y.
    def cumulative(Y, a, k):
        return Y * (a * Y**2 >= k**2) + (a * Y**2 >= k**2 + 1)

    for k in range(5):
        for Y in (Q(1, 4), Q(1), Q(5, 3), Q(12)):
            for r in (Q(1), Q(5, 4), Q(2), Q(7)):
                for u in (Q(0), Q(1, 5), Q(k**2), Q(k**2 + 1), Q(50)):
                    a = u / Y**2
                    v = cumulative(Y * r, a, k)
                    assert cumulative(Y, a / r**2, k) / r <= v
                    assert v <= r * cumulative(Y, r**2 * a, k)
                    assert cumulative(Y * r, a / r**2, k) / r <= cumulative(Y, a, k)
                    count += 1
    # K52 sandwiches a stretched excess window by the original windows.
    for k in range(1, 7):
        for r in (Q(1), Q(4, 3), Q(5, 2)):
            P = Q(k, 7)
            for u in (Q(0), Q(1, 19), Q(1), Q(2)):
                for v in (u / r, u, r * u):
                    for delta in (Q(0), Q(1, 19), Q(1), Q(2)):
                        assert (P + u <= P + delta / r) <= (
                            P / r + v <= P / r + delta
                        ) <= (P + u <= P + r * delta)
                        count += 1
    # The weak limit of delta_(a+1/R) would gain a spurious threshold atom.
    a = Q(5, 7)
    for r in range(1, 30):
        assert not a + Q(1, r) <= a
        assert a + Q(1, r + 1) <= a + Q(1, r)
    return count


def verify_scale():
    count = 0
    for u in (Q(1, 3), Q(1), Q(9, 4), Q(20)):
        for cu in range(4):
            for value in range(4):
                for b1 in range(4):
                    for b2 in range(4):
                        a = Q(value) + 4 * u**4 * cu
                        d12 = a - u**2 * (4 * u**2 * cu + b2)
                        d21 = a - (2 * u)**2 * (u**2 * cu + b1)
                        assert (u**3 * b1 - (2 * u)**3 * b2 / 32
                                == u * (d12 - d21) / 4)
                        count += 1
    # Exact action of a change of integer basis on the modular heights.
    for a, b, c, d in ((1, 2, 0, 1), (0, -1, 1, 0), (2, 1, 3, 2),
                       (1, 0, 11, 1), (5, -2, -2, 1)):
        assert a * d - b * c == 1
        for x, y in ((Q(0), Q(1)), (Q(2, 5), Q(7, 3)), (Q(-2), Q(1, 19))):
            q = (c * x + d)**2 + c**2 * y**2
            xp = ((a * x + b) * (c * x + d) + a * c * y**2) / q
            yp = y / q
            for h in range(-4, 5):
                for k in range(-4, 5):
                    if gcd(h, k) != 1:
                        continue
                    u, v = a * h + c * k, b * h + d * k
                    assert gcd(u, v) == 1
                    assert (((h * xp + k)**2 + (h * yp)**2) / yp
                            == ((u * x + v)**2 + (u * y)**2) / y)
                    count += 1
    return count


def verify_divisors():
    count = 0
    assert sigma(2, 4) == Q(17, 16)
    for d in range(1, 40):
        for m in range(0, 30):
            numeric = fsum(cos(2 * pi * a * m / d) for a in range(d)
                           if gcd(a, d) == 1)
            assert abs(ramanujan(d, m) - numeric) < 1e-11
            count += 1
    # S12 multiplied by zeta(5), coefficient by coefficient, including m=0.
    # S18 for k=0 uses zeta(4) instead, with the same convolution.
    for m in range(0, 50):
        for n in range(1, 75):
            for s in (4, 5):
                v = sum(Q(ramanujan(d, m), d**s) * Q(1, (n // d)**s)
                        for d in divisors(n))
                target = Q(1, n**(s - 1)) if m % n == 0 else 0
                assert v == target
                count += 1
    for k in range(1, 64):
        average = Q(0)
        for m in range(k):
            value = sum(Q(ramanujan(d, m), d**4) * sigma(k // d, 4)
                        for d in divisors(k))
            assert value == sigma(gcd(k, m), 3)
            average += value / k
            count += 1
        assert average == sigma(k, 4)
    # LA6 in the residue zero, with the density of the class restored.
    for period in range(1, 15):
        for d in range(1, 32):
            n = period * d // gcd(d, period)
            hits = sum(m % d == 0 for m in range(0, n, period))
            assert Q(hits * period, n * d**3) == Q(gcd(d, period), d**4)
            count += 1
    return count


def integral(f, a, b, n=8192):
    """Composite Simpson quadrature. These checks are numerical only."""
    h = (b - a) / n
    return h / 3 * (f(a) + f(b) +
                    fsum((2 + 2 * (i % 2)) * f(a + h * i)
                         for i in range(1, n)))


def phi(v):
    # q = exp(s), avoiding q=0.
    return integral(lambda s: exp(2 * s - exp(s) - v * v * exp(-s) / 4),
                    -24, 4.5)


def verify_kernels():
    errors = []
    for v in (0, 0.25, 1.0, 2.0, pi, 5.0, 9.5):
        # s=tan(theta); truncate where (1+s^2)^(-5/2) is negligible.
        # A uniform direct mesh also resolves the oscillatory tail.
        fourier = 2 * integral(lambda s: cos(v * s) / (1 + s * s)**2.5,
                               0.0, 360.0, 72000)
        errors.append(abs(fourier - 4 * phi(v) / 3))
        radial = 4 * integral(lambda p: (hypot(p, v) + 1) * exp(-hypot(p, v)),
                              0, 55, 24000)
        errors.append(abs(radial - 8 * phi(v)))
        plane = 4 * pi * integral(lambda p: p * (hypot(p, v) + 1)
                                  * exp(-hypot(p, v)), 0, 55, 24000)
        exact = 4 * pi * (v**2 + 3 * v + 3) * exp(-v)
        errors.append(abs(plane - exact))
    errors.append(abs(2 * integral(lambda s: cos(s)**6, 0, pi/2) - 5 * pi/16))
    errors.append(abs(2 * pi * integral(lambda s: sin(s) * cos(s)**5,
                                        0, pi/2) - pi/3))
    assert max(errors) < 1e-9, max(errors)
    return max(errors)


def verify_epstein():
    # n=1 terms in the continuous comparison model.  The other n follow
    # by replacing t with |n|t and rescaling.  No imported zeta routine.
    for t in (2, 4, 8):
        h = 1 / t
        n = 60 * t
        line = h * fsum((1 + (j * h)**2)**-4 for j in range(-n, n + 1))
        assert isclose(line, 5 * pi / 16, abs_tol=0.002)
        plane = h**2 * fsum((1 + (j * h)**2 + (k * h)**2)**-4
                            for j in range(-n, n + 1)
                            for k in range(-n, n + 1))
        assert isclose(plane, pi / 3, abs_tol=0.003)
    return line, plane


def verify_tilt():
    count = 0
    for k in range(-6, 7):
        for l in range(-6, 7):
            g = gcd(k, l)
            if not g:
                continue
            a, b = next((i, j) for i in range(-6, 7) for j in range(-6, 7)
                        if k * i + l * j == g)
            c, d = -l // g, k // g
            assert a * d - b * c == 1
            for Y2, Z2 in ((Q(1), Q(1)), (Q(2), Q(1, 2)), (Q(7, 3), Q(13))):
                L2 = c * c * Y2 + d * d * Z2
                alpha = (a * c * Y2 + b * d * Z2) / L2
                u, v = a - alpha * c, b - alpha * d
                assert k * u + l * v == g
                assert c * u * Y2 + d * v * Z2 == 0
                length2 = Y2 * Z2 / L2
                assert length2 == u * u * Y2 + v * v * Z2
                assert g**2 / length2 == k * k / Y2 + l * l / Z2
                for theta in (Q(-1), Q(-2, 5), Q(0), Q(4, 9), Q(1)):
                    t2 = Q(53, 21)
                    lp2 = t2 + theta**2 * length2
                    tp2 = t2 * length2 / lp2
                    w = theta * length2 / lp2
                    assert tp2 * lp2 == t2 * length2
                    assert w == theta / (theta**2 + t2 / length2)
                    assert tp2 / lp2 == (t2 / length2) / (theta**2 + t2 / length2)**2
                    count += 1

    def sinc(v):
        return sin(pi * v) / (pi * v) if v else 1

    for f in (Q(0), Q(1), Q(1, 3), Q(9, 4), Q(11, 7), Q(-7, 6)):
        result = 2 * integral(lambda x: (1 - x) * cos(2 * pi * float(f) * x),
                              0, 1)
        assert abs(result - sinc(float(f))**2) < 1e-11
    # The large-time rescaling in S20, with v=p*sqrt(t/P).
    for P in (0.25, 1, 3, 8):
        t = 1e5
        def value(v):
            rho = hypot(P, v * sqrt(P / t))
            return (rho + 1 / t) / P * exp(-P * v * v / (rho + P))
        result = 2 * integral(value, 0, 15) / sqrt(2 * pi)
        assert abs(result - 1) < 9e-5
    return count


def verify_document():
    p = Path(__file__).with_name("README.md")
    s = p.read_text(encoding="utf-8")
    assert re.findall(r"\\tag\{S(\d+)\}", s) == [str(i) for i in range(1, 25)]
    for name in re.findall(r"\]\(([^()]*\.md)\)", s):
        assert (p.parent / name).is_file(), name
    # Double slashes are equation line breaks, including \\[4pt].
    s = s.replace("\\\\", "")
    for left, right in (("\\[", "\\]"), ("\\(", "\\)")):
        assert s.count(left) == s.count(right)


if __name__ == "__main__":
    verify_document()
    print("cumulative tests", verify_cumulative())
    print("scale and basis tests", verify_scale())
    print("divisor tests", verify_divisors())
    print("tilted bases and inversions", verify_tilt())
    print("max numerical kernel difference", verify_kernels())
    print("Epstein line and plane", verify_epstein())
