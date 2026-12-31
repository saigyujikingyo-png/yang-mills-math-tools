"""Finite arithmetic checks for Amplify.md. No external packages or data."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, prod


def check_basis():
    count = 0
    for p in range(1, 24):
        for b in range(-p, p + 1):
            if gcd(p, b) != 1:
                continue
            bp = pow(b, -1, p)
            v = (1 - b * bp) // p
            assert -b * bp - v * p == -1
            for t, x, y, z in [
                (F(2, 5), F(7, 3), F(1), F(1)),
                (F(11, 9), F(2, 7), F(13, 3), F(5, 6)),
                (F(1, 2), F(33), F(1), F(1)),
            ]:
                e = (t, x * b / p)
                g = (0, x)
                # Change basis, then swap the two physical axes.
                left = tuple(bp * a + v * d for a, d in zip(e, g))[::-1]
                right = tuple(p * a - b * d for a, d in zip(e, g))[::-1]
                assert left == (x / p, bp * t) and right == (0, p * t)
                assert left[0] * right[1] == x * t
                assert left[1] / right[1] == F(bp, p)
                r = t * y / (x * z)
                r2 = left[0] * z / (right[1] * y)
                assert r2 * r * p**2 == 1
                assert t * x / (y * z) == left[0] * right[1] / (y * z)
                # Squared norm in each unit-area lattice, without square roots.
                for n, j in [(1, 0), (0, 1), (-2, 3)]:
                    a, d = bp * n + p * j, v * n - b * j
                    lhs = (a * r) ** 2 + (d + F(b, p) * a) ** 2
                    rhs = (n * r2) ** 2 + (j + F(bp, p) * n) ** 2
                    assert lhs / r == rhs / r2
                count += 1
    return count


def level(b, d, plus, minus):
    return b*b + d*d + 2*(sum(plus) + sum(minus)), b*d + sum(plus) - sum(minus)


def check_power():
    count = 0
    states = [(), (1,), (1, 1), (2,), (1, 3)]
    for k in (1, 2, 3, 6):
        images = set()
        for b, d, pos, neg, sign in product(range(-2, 3), range(-2, 3), states, states, (-1, 1)):
            n, p = level(b, d, pos, neg)
            image = k*b, d, tuple(k*j for j in pos), tuple(k*j for j in neg)
            assert (image, sign) not in images
            images.add((image, sign))
            m, q = level(*image)
            assert q == k*p and m <= k*k*n
            assert level(-b, d, neg, pos) == (n, -p)
            assert (0, q, sign*q) == tuple(k*i for i in (0, p, sign*p))
            count += 1
        for x, y, z in product(range(-2, 3), repeat=3):
            norm = F(x*x, 9) + F(4*y*y, 25) + z*z
            for mass in (F(3, 4), F(18)):
                assert mass**2 + k*k*norm <= k*k*(mass**2 + norm)
                count += 1
    return count


def check_pressure():
    # Each branch of x*(A(x) - q*x), with an arbitrary monotone x*B_M(x).
    count = 0
    for y, z, delta, q0 in product((1, 2, 5), (1, 3), (0, 1, 3), (0, 1, 4)):
        slope = F(q0, 3) - delta*y*z
        c = F(2, 7)
        q = max(F(0), slope + c/(y*z))
        prev = None
        for x in (F(i, 11) for i in range(1, 120)):
            g = 1/(1+x)
            a = max(0, slope*x + g/x + c*max(x/(y*z), y/(x*z), z/(x*y)))
            val = x*(a - q*x)
            branches = [-q*x*x, (slope+c/(y*z)-q)*x*x + g,
                        (slope-q)*x*x + g + c*y/z, (slope-q)*x*x + g + c*z/y]
            assert val == max(branches) and val >= 0
            assert prev is None or all(old >= new for old, new in zip(prev, branches))
            prev = branches
            count += 1
    return count


def check_grid():
    # In units of 2*pi, take an integer mass M and threshold M+1.
    count = 0
    for m, s in product((2, 5, 9, 14), (3, 8, 21, 48)):
        r2 = 2*m + 1
        a = isqrt(r2)
        pairs = [(j, k) for j in range(-a, a+1) for k in range(-a, a+1)
                 if j*j + k*k <= r2]
        total = 2*sum(1 + 2*isqrt(s*s*(r2-j*j-k*k)) for j, k in pairs)
        distances = Counter()
        for j, k in pairs:
            for l in range(-s*(a+1), s*(a+1) + 1):
                value = s*s*(j*j + k*k) + l*l
                if value <= r2*s*s:
                    distances[value] += 2
        assert sum(distances.values()) == total
        assert distances[0] == 2 and distances[1] == 4
        assert min(d for d in distances if d) == 1
        count += 1
    return count


def elementary(weights, degree):
    values = [F(1)] + [F(0)]*degree
    for a in weights:
        for j in range(degree, 0, -1):
            values[j] += a*values[j-1]
    return values


def check_newton():
    count = 0
    for size, den, n in product(range(1, 10), (2, 7, 19), (1, 2, 4, 7)):
        rest = [F(1, den + j//2) for j in range(size)]
        original = [F(1), F(1)] + rest
        weights = [a**n for a in original]
        full = elementary(weights, 6)
        tail = elementary(weights[2:], 6)
        first = elementary(original, 6)
        moments = [sum(a**k for a in weights) for k in range(1, 7)]
        x, y, z = [v/2 for v in moments[:3]]
        assert 3*full[3] == 4*x**3 - 6*x*y + 2*z
        for degree in range(3, 7):
            d = degree-2
            assert full[degree] == tail[d] + 2*tail[d+1] + tail[d+2]
            assert 0 <= full[degree] <= first[degree]**n
            assert degree*full[degree] == sum(
                (-1)**(i+1)*moments[i-1]*full[degree-i] for i in range(1, degree+1)
            )
            r = sum(weights[2:])
            prob_distinct = prod(range(1, d+1))*tail[d]/r**d
            repeat = sum(a*a for a in weights[2:])/r**2
            assert 1-comb(d, 2)*repeat <= prob_distinct <= 1
            count += 1
    # The constant and linear coefficients of the three near frequencies.
    for a, b, d in product(range(1, 8), repeat=3):
        freq = (3*a, a+b, d)
        coeff = (F(4, 3), -2, F(2, 3))
        assert sum(coeff) == 0
        assert sum(f*c for f, c in zip(freq, coeff)) == 2*a - 2*b + F(2, 3)*d
        count += 1
    return count


def check_joint_seam():
    # Two simultaneous half-turns along the unpaired axes combine to 0 mod 1.
    count = 0
    for s, p, sign in product(range(2, 15), range(-12, 13), (-1, 1)):
        assert (p + sign*p) % 2 == 0
        x = F(1, 2)
        r = x/s
        assert 1/r == 2*s and 1/r > F(s, 2)
        count += 1
    return count


if __name__ == "__main__":
    counts = {f.__name__: f() for f in (check_basis, check_power, check_pressure,
                                        check_grid, check_newton, check_joint_seam)}
    print(counts)
    print("total", sum(counts.values()))
