"""Finite rational checks for Windows.md. No imports from the research tree."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt


def multiply(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x * y
    return c


def evaluate(a, x):
    z = 0
    for c in a[::-1]:
        z = z * x + c
    return z


def interpolation():
    # Read the same dimensional coefficients at two overlapping scales.
    count = 0
    for p in range(1, 10):
        coeff = [Q(0)] + [Q((-1)**i * (i+2), 2*i+3) for i in range(p)]
        for scale in (3, 6, 12):
            nodes = [1 + Q(i+1, p) for i in range(p)]
            rebuilt = [Q(0)] * (p+1)
            for x in nodes:
                basis = [0, 1/x]
                for y in nodes:
                    if x != y:
                        basis = multiply(basis, [-y/(x-y), 1/(x-y)])
                value = evaluate(coeff, scale * x)
                rebuilt = [a + value * b for a, b in zip(rebuilt, basis)]
            assert [a / scale**i for i, a in enumerate(rebuilt)] == coeff
            for x in [Q(2), Q(5, 2), Q(15, 4), Q(4)]:
                assert evaluate(rebuilt, x) == evaluate(coeff, x * scale)
                count += 1
    return count


def shifted_cutoff():
    # T_n(2x-1), followed by H(x), then x = b exp(-E).
    count = 0
    polys = [[1], [-1, 2]]
    for _ in range(20):
        c = multiply([-2, 4], polys[-1])
        for i, u in enumerate(polys[-2]):
            c[i] -= u
        polys.append(c)
    for h in (7, 13, 19, 25):
        for m in (1, h//2, h-1, h):
            cutoff = [sum(comb(h, k) * comb(h-k, j-k) * (-1)**(j-k)
                          for k in range(m, j+1)) for j in range(h+1)]
            assert not any(cutoff[:m]) and sum(cutoff) == 1
            for n, cheb in enumerate(polys):
                polynomial = multiply(cutoff, cheb)
                assert not any(polynomial[:m])
                for b in (Q(1), Q(5, 4), Q(3)):
                    shifted = [a * b**j for j, a in enumerate(polynomial)]
                    assert sum(map(abs, shifted)) <= 3**h * 7**n * b**(n+h)
                    x = Q(2, 3)
                    assert evaluate(shifted, x/b) == evaluate(cutoff, x) * evaluate(cheb, x)
                    count += 1
    return count


def subtraction():
    count = 0
    for p in range(2, 12):
        for b in (Q(1, 2), Q(1, 3), Q(7, 10)):
            for q in (Q(1, 12), Q(1, 32), Q(1, 128)):
                for top in (Q(0), Q(3, 5), Q(1)):
                    for sign in (-1, 1):
                        coeff = [0] + [sign * (-1)**j * q**(p-j)
                                       for j in range(1, p)] + [top]
                        diff = evaluate(coeff, 1) - b**(1-p) * evaluate(coeff, b)
                        low = sum((1-b**(j+1-p))*coeff[j] for j in range(1, p-1))
                        assert diff == (1-b) * top + low
                        assert abs(low) <= q*q / b / (1-q/b)
                        if p == 2:
                            assert low == 0
                        count += 1
    return count


def paired_roots():
    # Complex factors are stored as (x-u)^2 + v^2. Test exact double
    # zeros, repeated pairs and real zeros at the two allowed end points.
    count = 0
    for m in range(5):
        for rightpair in (False, True):
            for leftover in (0, 1):
                poly = [Q(5, 7)]
                centers = []
                for i in range(m):
                    if rightpair and i == m-1:
                        poly = multiply(poly, [9, -6, 1])
                    else:
                        u = Q(9+2*i, 8)
                        v = Q(i % 2, 16)
                        centers.append(u)
                        poly = multiply(poly, [u*u + v*v, -2*u, 1])
                        if not v:
                            assert evaluate(poly, u) == 0
                if leftover:
                    poly = multiply(poly, [-Q(1, 2), 1])
                p = len(poly)
                assert (p-1)//2 == m
                for tau in (Q(1, 4), Q(1, 16), Q(1, 64)):
                    for i in range(65):
                        x = 1 + Q(i, 64)
                        value = evaluate(poly, x)
                        assert value >= 0
                        if all(abs(x-u) >= tau for u in centers):
                            assert x**(1-p) * value >= poly[-1] * Q(1, 4)**(p-1) * tau**(2*m)
                            count += 1
    # A positive combination cannot remove every low degree for p=3.
    assert evaluate([0, 9, -12, 4], Q(3, 2)) == 0
    return count


def exponent_tests():
    count = 0
    for gamma in (Q(1, 2), Q(1)):
        for j in range(1, 20):
            delta = Q(j, 20) / gamma
            gap = 1 - gamma * delta
            for p in range(1, 11):
                for d in (Q(0), Q(1, 3), Q(p, 2), Q(p), Q(2*p)):
                    # Upper and lower power envelopes when W(r) has order r^d.
                    exponent = delta * d
                    upper_loss = min(exponent, gap)
                    if exponent < gap:
                        assert min(p, exponent) == upper_loss == exponent
                    if p >= 3 and gamma == 1 and d == Q(p, 2):
                        assert (exponent < 2*gap) == (delta < Q(4, p+4))
                    if gamma == 1 and p == 6 and d == 3:
                        # Five and six particle channels are simultaneously present.
                        observed_loss = 6 - max(6 - 3*delta, 5 - delta)
                        assert min(observed_loss, gap) == upper_loss
                        assert (observed_loss < exponent) == (delta > Q(1, 2))
                    count += 1
    return count


def occupancy_weights():
    count = 0
    for n in range(1, 21):
        weight = 2 * sum(Q(1, factorial(l) * factorial(n-l))
                         for l in range(0, n+1, 2))
        assert weight == Q(2**n, factorial(n))
        if n % 2 == 0:
            # Divide out pi^(-n/2). Compare the Gaussian ball in W12
            # to A_n(t) ~ 2^n t^(-n/2) / (n! (2*pi)^(n/2)) in W9a.
            m = n//2
            ball_factor = Q(1, 2**m * factorial(m))
            from_heat = Q(2**n, factorial(n) * 2**m * factorial(m))
            assert weight * ball_factor == from_heat
            if n == 6:
                assert from_heat == Q(1, 540)
        count += 1
    return count


def atan_interval(n):
    # Even number of terms gives a lower bound for atan(1/n).
    lo = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(24))
    return lo, lo + Q(1, 49*n**49)


def floor_sqrt(x):
    return isqrt(x.numerator // x.denominator)


def ceil_sqrt(x):
    y = floor_sqrt(x)
    return y if y*y == x else y+1


def gaussian_shells():
    # Machin identity. All enclosures use integers and rational numbers.
    a, b = atan_interval(5)
    c, d = atan_interval(239)
    pi_lo, pi_hi = 16*a-4*d, 16*b-4*c
    assert Q(3) < pi_lo < pi_hi < Q(22, 7)
    assert pi_hi - pi_lo < Q(1, 10**30)
    assert 1 + 4*pi_lo**2 > 36
    checks, rows = 0, []
    precision = 2**110
    for n in (32, 64, 128, 256):
        t, r = n**4, Q(1, n**3)  # r=t^(-3/4)
        z = floor_sqrt(t*t*r/400)
        assert 36 * (1 + (2*pi_hi*z/t)**2) < (6+r/2)**2
        six_subsets = comb(2*z+6, 6)
        # For n=5, test 3^4 prefixes and certify a whole interval of
        # final lattice coordinates without approximating its end points.
        bounds = {}
        for l in (0, t//40, t//20):
            lo = floor_sqrt((1 + (2*pi_lo*l/t)**2) * precision**2)
            hi = ceil_sqrt((1 + (2*pi_hi*l/t)**2) * precision**2)
            bounds[l] = Q(lo, precision), Q(hi, precision)
        sizes = []
        for prefix in product(bounds, repeat=4):
            left = sum(bounds[l][0] for l in prefix)
            right = sum(bounds[l][1] for l in prefix)
            assert 4 <= left <= right <= Q(21, 5)
            low, high = 6-r/2-left, 6+r/2-right
            assert 1 < low < high
            first = floor_sqrt((low*low - 1)*(t/(2*pi_lo))**2) + 1
            last = ceil_sqrt((high*high - 1)*(t/(2*pi_hi))**2) - 1
            assert 1 + (2*pi_lo*first/t)**2 > low**2
            assert 1 + (2*pi_hi*last/t)**2 < high**2
            size = last-first+1
            assert n//10 <= size <= n//3
            sizes.append(size)
            checks += 1
        rows.append((n, t, z, six_subsets, min(sizes), max(sizes)))
    return checks, rows


if __name__ == "__main__":
    counts = [(fun.__name__, fun()) for fun in
              (interpolation, shifted_cutoff, subtraction, paired_roots, exponent_tests,
               occupancy_weights)]
    total, summary = gaussian_shells()
    counts.append(("gaussian_shells", total))
    for name, checks in counts:
        print(name, checks)
    print("n, t, six-mode bound, guaranteed six-particle multisets, fifth-index min/max")
    for row in summary:
        print(row)
    print("total", sum(k for _, k in counts))
