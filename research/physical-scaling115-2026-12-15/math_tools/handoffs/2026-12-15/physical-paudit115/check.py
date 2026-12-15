"""Independent finite checks for the fixed positive window and pressure audit.

All numerical tests use integers or fractions. Only README files are read.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import comb, factorial
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
SOURCES = {
    "pressure115": "ebfee354eedde85ac8621c2c1b22d7befac08cae75858a12ab63c3cef3bb4e15",
    "shape115": "4a2ae70ac1e7bc9f56cc8faabdf434f7131ea6e11f2b5fec02c384a4b4371c98",
}


def docs():
    body = (HERE / "README.md").read_text(encoding="utf-8")
    assert list(map(int, re.findall(r"\\tag\{PA([0-9]+)\}", body))) == list(range(1, 19))
    assert body.count(r"\[") == body.count(r"\]")
    assert body.count(r"\(") == body.count(r"\)")
    links = set(re.findall(r"\]\(([^)#]+\.md)(?:#[^)]*)?\)", body))
    missing = sorted(p for p in links if not (HERE / p).is_file())
    if missing:
        print("Local reference files missing", missing)
    for key, expected in SOURCES.items():
        file = HERE.parent / ("physical-" + key) / "README.md"
        if file.is_file():
            actual = sha256(file.read_bytes()).hexdigest()
            print(key, "same snapshot" if actual == expected else "changed snapshot", actual)
    return len(links)


@lru_cache(None)
def exp_bounds(x):
    """Enclose exp(x) by summing a positive tail and applying reciprocals."""
    x = F(x)
    if x < 0:
        low, high = exp_bounds(-x)
        return 1 / high, 1 / low
    n = 28
    assert 0 <= x <= 9
    partial = sum(x**j / factorial(j) for j in range(n + 1))
    tail = x**(n+1) / factorial(n+1) / (1 - x / (n+2))
    return partial, partial + tail


def relative_count():
    n = 0
    for eps, lam in product([F(1, 64), F(1, 8), F(1, 2), F(1)],
                            [F(k, 16) for k in range(-128, 65)]):
        if lam >= -eps:
            lo, hi = exp_bounds(-lam)
            assert 1 - lam <= lo <= hi <= 1 - lam + lam**2 * exp_bounds(eps)[0] / 2
        else:
            assert abs(1 - lam) <= (eps**-2 + eps**-1) * lam**2
        n += 1
    # The centered two-level example uses H roots with lambda = +/-1/sqrt(H).
    # Coefficient of 1/H in log cosh(t/sqrt(H)) is t^2/2.
    q = lambda t: F(t*t, 2)
    assert 2*q(1) - q(2) == -1
    assert (32*q(1) - q(32)) / 31 == -16
    assert (q(1) + q(32)) / 2 - q(F(33, 2)) == F(961, 8)
    for d in (2, 4, 8, 32, 64, 256):
        h = d*d
        assert h % 2 == 0 and h*F(1, d)**2 == 1
    return n


def crossing():
    # PA3 uses the enlarged closed starting interval [1,4] after dividing by eps.
    ratios = [F(1, 2), F(2, 3), F(3, 4), F(1), F(4, 3), F(3, 2), F(2)]
    failures = total = 0
    for start, path in product((F(k, 8) for k in range(8, 33)), product(ratios, repeat=3)):
        e = [start]
        for r in path:
            e.append(r*e[-1])
        if e[3] > F(1, 2):
            continue
        total += 1
        assert all(F(1, 2**j) <= val <= F(2)**(2-j) for j, val in enumerate(e))
        assert any(e[j+1] < e[j] for j in range(3))
        # PA4 with C*eps <= 1/16 would require the opposite.
        if all(0 <= e[j]-e[j+1]/2 <= e[j]**2/16 for j in range(3)):
            failures += 1
    assert total > 0 and failures == 0
    assert 2 * F(3, 2)**3 > 1
    # Same two-sided ladder, two distinct choices of the shift of the indices.
    for k in range(-20, 21):
        energy = F(2)**k
        assert energy - F(2)**(k+1)/2 == 0
        assert energy - F(2)**(k-1)/2 == 3*energy/4
    return total


K = 40


def primitive(w):
    # t = w/(1+w), integral of t^7 (1-t)^(K-1)
    t = w / (1+w)
    return sum((-1)**j * comb(K-1, j) * t**(8+j) / (8+j) for j in range(K))


def rational_windows():
    assert K > 2*10 + 10
    low = F(1, 4)**7 * F(1, 2)**(8+K)
    n = 0
    for u in (F(i, 128) for i in range(32, 129)):
        assert primitive(F(1)) - primitive(u) >= low * (1-u)
        assert 0 <= (u**(-K)-1)/K <= F(4**K, K)
        n += 1
    for v in (F(2)**k for k in range(-20, 21)):
        deriv = v**7 / (1+v)**(8+K)
        assert deriv <= min(v, v**(-K-1))
        t = v/(1+v)
        assert deriv == t**7 * (1-t)**(K-1) / (1+v)**2
        n += 1
    for h, cosine in product((F(k, 16) for k in range(-8, 9)),
                             (F(k, 16) for k in range(-16, 17))):
        factor = (1 - h*h) / (1 - 2*h*cosine + h*h)**2
        assert F(4, 27) <= factor <= 16
        n += 1
    # Constant cancellation in Y6, and the exact coefficient of the PA9 tail.
    for j in range(1, 35):
        assert sum((-1)**k * comb(2*j, k) for k in range(2*j+1)) == 0
        assert sum(F(4)**(-k) for k in range(j)) == F(4, 3)*(1-F(4)**(-j))
    return n


def inner_window():
    tested = 0
    for x, r, correction in product((F(9, 8), F(3, 2), F(5), F(11)),
                                     (F(5, 4), F(2), F(7), F(18)),
                                     (F(1, 4), F(3), F(9))):
        R = (r*x-1) / (x-1)
        M = 4*R*correction
        assert R >= r and R <= r*x/(x-1)
        for energy in (M, M+1, M*M + M):
            image_min = energy/R-correction
            assert image_min >= (1/R - correction/M)*energy > 0
            assert image_min >= M/R-correction
            assert energy*R+correction <= 2*R*energy
            tested += 1
        # A merely quadratic inverse power fails after multiplying by R^2.
        assert R**2 / (r*x)**2 >= 1/x**2
    return tested


def kernel_scaled(d):
    # K_2(d log 2) times (log 2)^2.
    assert d and d % 8 == 0
    return (F(2)**(8*d) - 9*F(2)**d + 8*F(2)**(d//8)) / (F(441, 8)*d*d)


def octave_differences():
    cases = 0
    for r in (F(7, 6), F(2), F(3), F(4), F(5), F(15), F(33), F(300)):
        k = 1
        while 8**k < 2*r:
            k += 1
        for t in (1/(2*r), 1/r, F(1), r, 2*r):
            assert F(8)**(-k) * t <= 1 and F(8)**k * t >= 1
        for width in range(1, 21):
            j0, end = -width-5, -5
            steps, edges = Counter(), Counter()
            for j in range(j0, end):
                steps[j-k] += 1
                steps[j+k+1] -= 1
            for a in range(-k, k+1):
                edges[j0+a] += 1
                edges[end+a] -= 1
            assert steps == edges
            cases += 1
    for x, xp in ((-64, -64), (-64, -128), (-128, -64)):
        short = kernel_scaled(x) - kernel_scaled(8*x)
        wide = kernel_scaled(xp//8) - kernel_scaled(64*xp)
        assert 0 < short <= wide
    # Dropping the sign correction would give a strictly negative RHS here.
    assert kernel_scaled(8) - kernel_scaled(512) < 0
    assert F(3, 8)+F(1, 16)-1 == -F(9, 16) < -F(1, 3)
    return cases


def wide_boxes():
    cases = 0
    for M, Q, alpha, s in product((1, 3, 16, 61), (F(1, 8), 1, 4, 49, 4096),
                                  (1, 3, 7), (F(1, 2), F(3), F(100), F(10000))):
        B = max(1, Q)
        m = 1
        while 4*m*m <= M*M*B:
            m *= 2
        assert M*M*B < 4*m*m <= 4*M*M*B
        assert F(Q, m*m) <= F(4, M*M)
        # Lengths in units of L. Halve alternate spatial edges, double time.
        U, V, W = s*alpha/(m*m), F(m), F(m)
        bound = M**4 * Q * B**2 / s
        while True:
            if V < W:
                V, W = W, V
            assert U*V*W == s*alpha
            assert Q*V**2/U <= bound
            if U > W:
                assert max(U, V, W) <= s*alpha
            if V == W == 1:
                break
            assert V >= 2 and V <= 2*W
            U, V = 2*U, V/2
        assert U == s*alpha
        cases += 1
    return cases


def complex_product(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c


def reciprocal(x):
    a, b = x
    d = a*a + b*b
    return a/d, -b/d


def sector():
    cases = 0
    assert 16/(1-F(3, 8)) == F(128, 5)
    for a, b in product(range(1, 16), repeat=2):
        if b > a:
            continue
        x, y = F(a), F(b)
        z2 = complex_product((x, y), (x, y))
        z4 = complex_product(z2, z2)
        assert z4[1] >= 0
        # sqrt(2) Re(exp(-i*pi/4) z^2) >= |z|^2 and the inverse counterpart
        assert sum(z2) >= x*x+y*y
        zi2 = reciprocal(z2)
        assert zi2[0] - zi2[1] >= 1/(x*x+y*y)
        if x == y:
            assert z2[0] == 0 and z2[1] == x*x + y*y
        else:
            assert -reciprocal((1+z4[0], z4[1]))[1] > 0
        cases += 1
    for x, y in product(range(-10, 11), range(1, 7)):
        w = (F(x), F(-y))
        assert reciprocal(w)[1] == F(y, x*x+y*y) > 0
        # i * i^j / (i w)^(j+1) = w^(-j-1) for each endpoint moment
        i = (F(0), F(1))
        term = expected = (F(1), F(0))
        for _ in range(11):
            term = complex_product(complex_product(i, term), reciprocal(complex_product(i, w)))
            expected = complex_product(expected, reciprocal(w))
            assert term == expected
        cases += 1
    # Product of the real quadratic factors, and the arctangent coefficient.
    # Let B = sqrt(2), A = u^2+1, then (A-Bu)(A+Bu) = u^4+1.
    for u in (F(j, 8) for j in range(65)):
        assert (u*u+1)**2 - 2*u*u == u**4+1
        assert u*(2*u)/2 == u*u
    return cases


def earlier_pressure():
    n = 0
    for k, bound, delta in product(range(6), (1, 3, 10), (F(1, 16), F(1, 3), F(1))):
        shift = k+1
        while bound * F(4)**(k-shift) >= delta/2:
            shift += 1
        eta = delta / (6*(1+4**(shift+k)))
        for d in range(-k, k+1):
            assert bound*F(4)**(-shift-d) + 3*(1+4**(shift+d))*eta < delta
            n += 1
    return n


def square_product(points):
    """Coefficients in ascending order of product (z-y_i)^2."""
    coeffs = [F(1)]
    for y in points:
        for _ in range(2):
            more = [F(0)] * (1 + len(coeffs))
            for i, c in enumerate(coeffs):
                more[i] -= y*c
                more[i+1] += c
            coeffs = more
    return coeffs


def finite_rank():
    count = 0
    for d in (1, 2, 3, 19, 125):
        m = 65536*(2*d)**3 + 1
        assert sum((m-1)*m**k for k in range(3)) == m**3 - 1
        assert m > 65536*(2*d)**3
        # Taking b_n <= 1/(2m^3) suffices since exp(1/2)<2.
        assert exp_bounds(F(1, 2))[1] < 2
    for r in range(1, 11):
        for j in range(17):
            h = r+1
            dj = lambda k: (16*2**k + 6*k+96)*h
            assert 2*dj(j) - 3*(29+2*j)*h == dj(j+1) + 3*h
            assert dj(j) >= 16*h*2**j
        points = (F(1, 2), F(3, 4), F(1), F(5, 4), F(2))
        rows = [[x]*r for x in points]
        rows += [[points[(i+k) % len(points)] for i in range(r)] for k in range(5)]
        values = [sorted(row, reverse=True) for row in rows]
        tests = []
        for a in values:
            powers = [sum(x**(2*r+ell) for x in a) for ell in range(2*r+1)]
            coeffs = square_product(a)
            assert len(coeffs) == 2*r+1
            assert sum(map(abs, coeffs)) <= 3**(2*r)
            for ell in range(2*r+1):
                t = 2 + F(ell, r)
                assert 2 <= t <= 4 and r*t == 2*r+ell
            tests.append((a, powers, coeffs))
        for (xs, power_x, _), (ys, power_y, p) in product(tests, repeat=2):
            errors = [a-b for a, b in zip(power_x, power_y)]
            tested = sum(c*d for c, d in zip(p, errors))
            direct = sum(x**(2*r) * product_squared(x, ys) for x in xs)
            gap = max(xs[0]-ys[0], ys[-1]-xs[-1], F(0))
            assert F(1, 2)**(2*r) * gap**(2*r) <= tested == direct
            assert tested <= 3**(2*r) * max(map(abs, errors))
            count += 1
    for j in range(1, 30):
        assert sum(F(16)**(-k) for k in range(1, j+1)) == (1-F(16)**(-j))/15
        assert sum(F(32)**(-k) for k in range(j)) == F(32, 31)*(1-F(32)**(-j))
    # PA17. The three times t=2,3,4 eliminate the constant and linear terms.
    for n in range(-32, 33):
        z = F(n, 512)
        lo, hi = exp_bounds(z)
        sq = [x**4-2*x**3+x**2 for x in (lo, hi)]
        assert sq == [x**2*(x-1)**2 for x in (lo, hi)]
        assert lo >= F(1, 2)
        assert exp_bounds(-F(1, 4))[1]*z**2 <= min(sq)
        assert max(sq) <= exp_bounds(F(1, 4))[0]*z**2
    assert exp_bounds(F(1, 2))[1]/4 < F(1, 2)
    assert F(1, 2)**3 / 4 == F(1, 32)
    # Moving the fixed readout (4,8,32) up by two unit changes.
    assert tuple(x//4 for x in (4, 8, 32)) == (1, 2, 8)
    assert F(4*8*32, 16**2) == 4
    assert F(1, 2)*2 == 1 and F(1, 2)*4 == 2
    return count


def product_squared(x, ys):
    value = F(1)
    for y in ys:
        value *= (x-y)**2
    return value


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for fn in (docs, relative_count, crossing, rational_windows, inner_window,
               octave_differences, wide_boxes, sector, earlier_pressure, finite_rank):
        print(fn.__name__, fn())
    print("PASS. Finite identities only. No Wilson input or limiting claim is certified.")


if __name__ == "__main__":
    main()
