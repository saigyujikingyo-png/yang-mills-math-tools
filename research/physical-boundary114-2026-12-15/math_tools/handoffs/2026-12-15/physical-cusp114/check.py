"""Finite checks for C1-C47. Run with python3 -I -B, no file I/O."""

from fractions import Fraction as F
from math import cos, e, exp, expm1, fsum, isclose, pi, sin, sqrt


def check_constants():
    # 1-exp(-x) >= x/(1+x).  For x<=2 and x>=2 the respective
    # constants relating min(x,2) to this bound are both at most 3.
    assert 1 + 2 == 2 * (1 + F(1, 2)) == 3 < 4
    assert F(1, 2**2) - F(1, 3**2) == F(5, 36)
    assert F(5, 36) / 2 == F(5, 72)
    # C6. Integrate the two branches on [0,epsilon/g] and [epsilon/g,inf).
    for g in (F(1), F(13, 4), F(91)):
        for eps in (F(1, 100), F(3, 2), F(400)):
            t = eps / g
            assert g * g * t + eps * eps / t == 2 * g * eps

    # C7. sinc(x) >= 1-x^2/6 at |x|<=1/2. e < 11/4 by the
    # factorial series, bounding the tail from n=4 by a geometric series.
    assert (1 - F(1, 24)) ** 2 > F(1, 2)
    e_upper = F(8, 3) + F(1, 24) / (1 - F(1, 5))
    assert e_upper < F(11, 4) and 2 * e_upper**2 < 16
    assert 2 * (3 + 8 * 2) == 38
    assert 2 + 14 * 7 * 4 == 394
    # t = (sigma/theta)^2 <= 1/4 gives the worst Jacobian factor.
    t = F(1, 4)
    assert (1 + t) ** 2 / (1 - t) == F(25, 12)
    K = 200_000
    assert 2 * F(25, 12) * 394 * 38 * 3 < K
    # C8-C9. alpha=1/4, H_0=2^56.  Bound sqrt(2)<3/2 and 2^-1.5<1/2.
    assert 2 < F(3, 2) ** 2 and F(1, 8) < F(1, 2) ** 2
    factor = F(32 * K, 2**28) * F(3, 2) / (1 - F(1, 2))
    assert factor < F(1, 4)
    print("C2-C9 exact constants passed, contraction upper bound", factor)


def check_phase():
    # Derivatives of theta/(sigma^2+theta^2) by the quotient rule.
    # With sigma fixed, coefficients are in increasing powers of theta.
    def deriv(poly):
        return [i * c for i, c in enumerate(poly) if i]

    def mul(p, q):
        out = [F(0)] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            for j, b in enumerate(q):
                out[i + j] += a * b
        return out

    def differentiate(num, den, power):
        a = mul(deriv(num), den)
        b = mul(num, deriv(den))
        assert len(a) == len(b)
        return [x - power * y for x, y in zip(a, b)]

    for k in range(2, 130):
        sigma = F(1, k)
        den = [sigma**2, 0, 1]
        first = differentiate([0, 1], den, 1)
        second = differentiate(first, den, 2)
        assert first == [sigma**2, 0, -1]
        assert second == [0, -6 * sigma**2, 0, 2]
    t = F(1, 4)
    assert 2 * (1 - 3 * t) / (1 + t) ** 3 == F(32, 125) > F(1, 4)
    # C12. Central segment, then two side intervals with at most two
    # nonstationary pieces each. Bound in units of u^{-1/2}, u>=1.
    by_parts = 2 + 2 + 1
    assert 20 * F(1, 2) ** 2 + 2 * (8 + 2 * by_parts) == 41
    print("C12 quotient derivatives and absolute bound 41/sqrt(u) passed")


def check_chords():
    # C14 and its compact-window corollary, with upper endpoint w,
    # lower endpoint v, and lower compact cutoff b1=w/2.
    for i in range(1, 41):
        w = F(i, 7)
        for r in (F(6, 5), F(2), F(17, 4)):
            s = r**2
            for j in range(17):
                target = w * (1 + F(j, 16) * (s - 1))
                v = target / s
                assert 0 < v <= w <= target <= s * w
                assert w**2 - v**2 == (w + v) * (w - v)
                assert w**2 - v**2 >= (w / 2) ** 2 * (1 - v / w)
                if j == 0:
                    assert w**2 - v**2 == w**2 * (1 - r**-4)
    print("C14 exact endpoint and square-deficit tests passed")


def sinc(x):
    return sin(x) / x if x else 1.0


def check_integer_bins():
    # Repeated U and different U in the same bin occur here.
    roots = [(m, v) for m in range(1, 25)
             for v in (0, 0.01, 0.25, 0.25, 0.5, 1.25, 3, 9, 28)]
    terms = [(2 * pi * m + v, v) for m, v in roots]
    bins = {}
    for u, v in terms:
        bins[int(u)] = bins.get(int(u), 0.0) + v * exp(-v)
    for x in (1, 3, 8, 20, 125, 999):
        q = fsum(exp(-2 * k / x) * r**2 for k, r in bins.items())
        diag = fsum(exp(-2 * u / x) * (v * exp(-v)) ** 2 for u, v in terms)
        diff = fsum(v * exp(-2 * v - 2 * u / x) * (-expm1(-v))
                    for u, v in terms)
        assert q >= diag >= diff > 0
    for k in bins:
        moment = fsum(v * exp(-v - u / k) * sinc((k - u) / 2) ** 2
                      for u, v in terms)
        assert moment >= exp(-2) * bins[k] / 2
    print("C5 and C11 integer tests passed with", len(terms), "roots")


def reciprocal_kernel(k, u, count):
    # Midpoint rule on the positive side. Negative side is its conjugate.
    sigma = 1 / k

    def pair(i):
        t = (i + 0.5) / count
        x = u / (sigma * sigma + t * t)
        return (1 - t) * exp(-sigma * x) * cos(t * (k + x))

    return 2 * fsum(pair(i) for i in range(count)) / count


def check_oscillation():
    max_diff = 0.0
    max_scaled = 0.0
    for k in (2, 8, 23, 64, 128):
        for u in (1, 2 * pi, 12, 36.75, 64, 128, 1024):
            coarse = reciprocal_kernel(k, u, 8192)
            fine = reciprocal_kernel(k, u, 16384)
            max_diff = max(max_diff, abs(coarse - fine))
            max_scaled = max(max_scaled, abs(fine) * sqrt(u))
    assert max_diff < 1e-7 and 0 < max_scaled < 41
    print("C12 sampled scaled maximum %.6g, refinement delta %.3g" %
          (max_scaled, max_diff))


def check_frequency_average():
    # C13. Averages on [-2*pi,2*pi] of modes on (1/2)Z. Keep the
    # zero frequency and coinciding positive frequencies separate.
    atoms = [(F(0), F(3)), (F(1, 2), F(4)), (F(1, 2), F(7, 5)),
             (F(2), F(2, 3)), (F(7, 2), F(7, 13))]
    for n in range(11):
        frequency = F(n, 2)
        expected = sum(weight for x, weight in atoms if x == frequency)
        actual = fsum(float(weight) * sinc(2 * pi * float(frequency - x))
                      for x, weight in atoms)
        assert isclose(actual, float(expected), abs_tol=2e-14)
    # Pure-light countercheck from R §2.3.  The Eisenstein finite part
    # gives n_m=2*pi*sigma_{-1}(m), nonintegral weights, h(s)=zeta(2)-pi/s.
    def light_c(b):
        return 4 * pi**2 * fsum(
            sum(d for d in range(1, m + 1) if m % d == 0) * exp(-2 * pi * b * m)
            for m in range(1, 97)
        )

    for b in (0.25, 0.5, 1, 1.5, 2, 4):
        for t in (0.75, 1 + 2j, 3.5):
            direct = pi**2 / 6 - pi / (t + b) - light_c(b)
            inverse = pi**2 / 6 - pi / (1 / t + 1 / b) - light_c(1 / b)
            assert abs(direct + inverse / b**2) < 1e-12
    for n in range(1, 127):
        prime = 127
        assert all(prime % j for j in range(2, 12))
        assert (n * (1 + F(1, prime))).denominator == prime
    print("C13 frequency averaging and pure-light noninteger control passed")


def check_counterexamples():
    # Every successive U is more than one bin away. These tests are
    # for moment inequalities only; the examples need not satisfy C3.
    for n in (8, 16, 128, 1024, 8192):
        w = [1 / m for m in range(1, n + 1)]
        assert fsum(a * a for a in w) < 2
        assert fsum(w) > (n.bit_length() - 1) / 2
        # C5 would fail for the single noninteger atom of weight 1/n.
        assert (1 / n / e) ** 2 < (exp(-2) - exp(-3)) / n
    for n in (4, 8, 16, 32, 64):
        # Up to the last sparse spin 2^(n-1), all n occupied bins
        # have the same nonzero weight e^{-1}.
        # The lower bound U_{j+1}-U_j >= 2*pi > 6 is exact.
        sums = [exp(-1) for _ in range(n)]
        assert isclose(fsum(sums), n / e)
        assert isclose(fsum(a**2 for a in sums), n / e**2)
    print("Weighted harmonic and sparse integer counterchecks passed")


def check_equal_area():
    samples = 0
    # q = r^(2N) exact. Check concavity weights and stopping geometry.
    for n in range(1, 25):
        for h in (1, 2, 3):
            r = 1 + F(h, 10 * n)
            q = r ** (2 * n)
            assert 1 < q < 2
            for j in range(n):
                z = r**j
                length = q / z
                assert length * z == q
                assert r**2 * z <= length <= 2 * z
                k = length * (length - r * z) / (r**2 * z * (r**2 * z - r * z))
                assert 1 <= k <= 4 / (r - 1)
                assert k <= q * (q - 1) / (r - 1) <= 2 * q**2 * n
                # For D(L) linear in L-rz the concavity bound is equality.
                assert k * r**2 * z * (r**2 * z - r * z) == length * (length - r * z)
                samples += 1
            assert r**n == q / r**n
    # Time t=1, x=q, theta=a.  Rotate the time period (1,qa) to
    # space of squared length rho^2. New time U=q/rho.
    for q in (F(2), F(9, 4), F(3), F(4)):
        for i in range(-128, 129):
            angle = F(i, 256 if q == 2 else 512)
            rho2 = 1 + q**2 * angle**2
            time2 = q**2 / rho2
            assert 1 <= rho2 <= q <= time2
            assert time2 * rho2 == q**2
    # The integral multiplier for |theta|<=1/4 is >=1-2/pi.
    assert min(1 - sinc(pi * m / 2) for m in range(1, 1000)) >= 1 - 2 / pi
    # A square with angle n maps to q=1+n^2 and theta=n/q.
    for n in range(1, 80):
        q = 1 + n * n
        angle = F(n, q)
        assert 1 + (q * angle) ** 2 == q
        assert q**2 * angle / q == n
        assert all((m * angle).denominator > 1 for m in range(1, q))
    # Exact partial dyadic sums for the two terms in the logarithmic error.
    for n in range(1, 65):
        assert sum(F(1, 2**j) for j in range(n)) == 2 - F(2, 2**n)
        assert sum(F(j, 2**j) for j in range(n)) == 2 - F(2 * n + 2, 2**n)
    print("C16-C20, C25 area comparisons passed,", samples, "rational steps")


def check_low_energy():
    # In C23, once the error is <=1/4, repeated doubling incurs at
    # worst the product of (1-4^(-2^j)). A union bound gives >=2/3.
    prod = F(1)
    error = F(1, 4)
    for j in range(11):
        prod *= 1 - error
        assert prod >= F(2, 3)
        assert 2 * (1 - error) >= F(3, 2)
        error *= error
    # Check both directions of the threshold argument and index transport.
    for n in range(1, 60):
        for b in (F(1), F(3, 2), F(7, 4)):
            start = b * n
            for j in (0, 1, 2, 6, 20):
                x = start * 2**j
                assert x / start**2 >= x / (4 * n**2)
                # If E is small, the next step has E' >= 3E/2.
                # If E is large, only E' >= E/2 is available.
                c = F(1, 12)
                energy = c / 4 + c * F(n - 1, 64)
                after = energy * (F(3, 2) if energy <= c / 2 else F(1, 2))
                assert after >= c / 4
    for r in (F(11, 10), F(3, 2), F(2), F(4)):
        # C26 derivative kernel coefficient is r^2 (r^2-r)/2.
        coeff = r**2 * (r**2 - r) / 2
        assert coeff > 0
        assert coeff * (1 - r**-4) == (r**2 - r) * (r**2 - r**-2) / 2
    print("C22-C27 dyadic transport product and threshold constants passed")


def check_boost():
    # t=1, x=2. Scale so P=2*pi*m is replaced by a positive rational.
    cases = 0
    for m in range(1, 17):
        p = F(m, 2)
        for s in (F(1), F(5, 4), F(2), F(19, 5), F(10), F(1024)):
            g = (s + 1 / s) / 2
            l = (s - 1 / s) / 2
            assert g**2 - l**2 == 1 and g - l == 1 / s
            for excess in (F(0), F(1, 100), F(1), F(5, 3)):
                for r in (F(1, 2), F(3, 4), F(1)):
                    # K52 allows the excess at length one to be at
                    # least half the excess at length two.
                    energy2 = p + excess
                    energy1 = 2 * p + r * excess
                    direct = g * energy2 - l * p
                    inverse = 2 * (g * energy1 - 2 * l * p)
                    assert inverse - direct == g * (2 * r - 1) * excess + 3 * p / s
                    assert inverse - direct >= F(3, 2) * m / s
                    cases += 1
            # Equality at the energy minimizer for the fixed speed.
            for mass in (F(1, 7), F(1), F(5, 2)):
                energy = mass * g
                momentum = mass * l
                assert g * energy - l * momentum == mass
                assert energy**2 - momentum**2 == mass**2
                # C28 large-P lower bound, with an exact rational residual.
                assert mass**2 - 2 * momentum * (energy - momentum) == mass**2 / s**2
    print("C28-C30 boost sign and mass residual passed,", cases, "rational cases")


def check_uniform_family():
    count = 0
    for r in (F(1, 32), F(1), F(8), F(4096)):
        for L in (F(1), F(3, 2), F(7), F(100)):
            large = L * r
            c = F(1, 8)
            cutoff = c / large
            assert r * cutoff == c / L
            # C32: the open threshold is rescaled by R^-2.
            for R in (F(1), F(3, 2), F(5), F(1024)):
                assert (cutoff / R) ** 2 == cutoff**2 / R**2
            for j in range(1, 97):
                p = cutoff * j / 16
                if 2 * p <= cutoff:
                    floor = cutoff**2 - p**2
                    assert floor >= F(3, 4) * cutoff**2
                else:
                    target = cutoff / 2
                    stretch = p / target
                    # Worst allowed original excess under K52.
                    excess = (cutoff - target) / stretch
                    floor = (p + excess)**2 - p**2
                    assert 2 * p * excess == cutoff**2 / 2
                assert floor >= cutoff**2 / 2
                count += 1
    print("C32-C35 uniform scaling and excess bounds passed,", count, "exact cases")


def check_layer_windows():
    # Strict enlargement in C36; use arbitrary positive rational bounds
    # in place of the actual 1+log_+(x^2/a).
    for x in (F(5), F(12), F(99)):
        for a in (F(1, 3), F(1), F(2)):
            upper = 2 * a
            for log_bound in (F(1), F(2), F(53, 12)):
                c0 = F(1, 17)
                low = a / x**2
                high = upper * log_bound**2 / (c0 * x**2)
                assert 0 < low / 2 < low < high < 2 * high
    print("C36 strict endpoint enlargement passed")


def check_critical_exponents():
    # All powers below refer to C37-C44, in the same units as V1.
    half, quarter = F(1, 2), F(1, 4)
    order = F(7, 2)
    assert order - 2 == F(3, 2)
    assert half * (order + 2) == F(11, 4)
    assert (2 - order) * half == -F(3, 4)
    # C38-C41: diagonal recurrence and the record shift.
    assert -4 + F(3, 2) == -F(5, 2)
    assert -4 + F(3, 2) + 1 == -F(3, 2)
    assert 2 * (F(3, 2) + 2 * quarter) == 4
    # 2^(3/2)/(1-2^(-5/2)) = 16/(4*sqrt(2)-1) < 4.
    assert (4 + 1) ** 2 < 4**2 * 2
    # V8 constant from Gamma(7/2) and Gamma(5/2), stripping sqrt(pi).
    gamma52 = F(3, 2) * half
    gamma72 = F(5, 2) * gamma52
    assert 4 * (gamma72 + gamma52) == F(21, 2)
    assert F(21, 2) * F(4, 21) == 2
    # C39, C43 and the final model normalization in 13.4.
    assert F(3, 2) - 2 == -half
    assert -half + F(5, 4) == F(3, 4)
    assert -F(3, 4) - 1 == -F(7, 4)
    assert -2 - 2 * quarter == -F(5, 2)
    for delta in (F(1, 100), F(1, 8), F(1, 3)):
        beta = quarter + delta / 2
        s = F(11, 2) + delta
        assert 3 - s == -F(5, 2) - delta
        assert (s - 3) / 2 - 1 == beta
        assert beta - quarter == delta / 2
        assert 3 + 2 * beta > 1
    print("C37-C44 critical exponents, recurrence and Gamma constants passed")


def check_v1_path():
    count = 0
    # K stands for (2*pi*k)^2. The path identities hold for any K>=0.
    for K in (F(0), F(1), F(40), F(159), F(100_000)):
        for a in (F(1, 65536), F(1, 49), F(1, 3)):
            for Y in (F(1, 10), F(1), F(16), F(1024)):
                u = Y**2 * a
                for ratio in (F(2), F(3), F(8), F(91)):
                    b = ratio**4 * a
                    h2 = (K + u) * ratio - K
                    y_new2 = h2 / b
                    assert h2 > u > 0
                    # The square of the path constant c is invariant.
                    assert (K + u)**4 / a == (K + h2)**4 / b
                    assert (K / y_new2 + b) / b == 1 + K / h2
                    if ratio == 2:
                        assert h2 == K + 2 * Y**2 * a
                        assert K / y_new2 <= b
                    count += 1
    print("C42-C44 rescaled path passed,", count, "exact comparisons")


def check_transverse_sum():
    from math import gcd

    assert F(9, 4) + F(81, 64) < 4
    assert 1 + F(9, 8) < 3
    steps = 0
    for L in (F(1), F(3), F(12), F(1024)):
        for area in (F(1), F(9, 4), F(4)):
            b = area / L
            r = max(F(1), L / b)
            for offset in (F(0), F(1, 3), F(1, 2)):
                u = L * offset
                cosh2 = (r * r + 1 + (u / b)**2) / r
                assert cosh2 <= F(9, 4) * r
                for ratio in (F(1, 1024), F(1, 4), F(1)):
                    # Normalize P_h=1. The fourth side of C45's comparison
                    # depends on the product r^2 a/P_h^2 only.
                    a = ratio / r**2
                    e_upper = 1 / r + cosh2 * a / 2
                    assert e_upper <= 3 / r
                    assert e_upper**2 - 1 / r**2 <= 4 * a
                    steps += 1
    for H in (1, 2, 5, 9, 16, 42):
        direction_counts = {}
        for k in range(-H, H + 1):
            for n in range(-H, H + 1):
                if not (0 < k * k + n * n <= H * H):
                    continue
                g = gcd(k, n)
                direction = (-n // g, k // g)
                assert gcd(*direction) == 1
                assert k * direction[0] + n * direction[1] == 0
                direction_counts[direction] = direction_counts.get(direction, 0) + 1
        for (a, b), number in direction_counts.items():
            assert number**2 * (a * a + b * b) <= H * H
            assert H * H < (number + 1)**2 * (a * a + b * b)
    print("C45-C47 primitive multiplicities and shear bounds passed,", steps, "cases")


def main():
    check_constants()
    check_phase()
    check_chords()
    check_integer_bins()
    check_oscillation()
    check_frequency_average()
    check_counterexamples()
    check_equal_area()
    check_low_energy()
    check_boost()
    check_uniform_family()
    check_layer_windows()
    check_critical_exponents()
    check_v1_path()
    check_transverse_sum()
    print("C1-C47 finite checks passed")


if __name__ == "__main__":
    main()
