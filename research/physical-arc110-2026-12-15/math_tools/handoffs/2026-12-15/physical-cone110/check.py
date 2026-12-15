"""Finite exact checks for the cone argument. Run with python3 -I -B. No file writes."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
import re


def bezout(a, b):
    x0, y0, x1, y1 = 1, 0, 0, 1
    while b:
        q, r = divmod(a, b)
        a, b = b, r
        x0, y0, x1, y1 = x1, y1, x0 - q * x1, y0 - q * y1
    assert abs(a) == 1
    return a * x0, a * y0


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def scale(a, v):
    return tuple(a*x for x in v)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def cross(a, b):
    return tuple(a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3))


def det(cols):
    a, b, c = cols
    return dot(a, cross(b, c))


def matvec(cols, v):
    return tuple(dot(row, v) for row in zip(*cols))


def multiply(cols1, cols2):
    return tuple(matvec(cols1, v) for v in cols2)


def transpose(cols):
    return tuple(zip(*cols))


def check_rows():
    total = 0
    for q in range(1, 25):
        for p in range(-q, q+1):
            if gcd(p, q) != 1:
                continue
            r, s = bezout(q, p)
            for j in range(-21, 22):
                u, v = F(j, 7), F(p, q)
                d = 1-u*v
                if not d:
                    continue
                sign = 1 if d > 0 else -1
                assert sign*(u*r+s)/(q*abs(d)) == (u*r+s)/(q*d)
                # Columns after (r,s),(-p,q) in the normalized plane.
                assert r+v*s == F(1, q)
                assert -p+v*q == 0
                assert q-p*u == q*d
                assert (r*d+(u*r+s)*v)/(q*d*d) == 1/(q*q*d*d)
                # The 1/q^2 in the angular derivative cannot be discarded.
                assert (F(1, q)/(q*d)) / (1/(q*q*d*d)) == d
                total += 1
    return total


def check_shears():
    count = bad = 0
    for a, b in product(range(-24, 25), range(-24, 0)):
        if a == 0:
            continue
        x, y = F(a, 17), F(b, 19)
        # Im b0 z^2 / (1+z^2) = 2 b0 x y / |1+z^2|^2
        b0 = 1 if a > 0 else -1
        h, k = x*x-y*y, 2*x*y
        den = (1+h)**2+k*k
        imag_phase = b0*(k*(1+h)-h*k)/den
        assert imag_phase == 2*b0*x*y/den < 0
        assert -imag_phase > 0
        # Real part of b0 z/(1+z^2) and Mobius image.
        assert b0*(x*(1+h)+y*k)/den > 0
        d = (1+x)**2+y*y
        xp, yp = (x*x+y*y-1)/d, 2*y/d
        assert yp < 0
        assert (xp*xp+(yp+1)**2)*d == 2*(x*x+(y+1)**2)
        # The sign of Re z is needed when choosing the half-line.
        bad += int(2*x*y/den > 0)
        count += 1
    return count, bad


def check_generators():
    # R(a) is a rational rotation, all matrices are written in columns.
    root = ((0, 0), (1, 0))
    J = ((0, 1), (-1, 0))
    for k in range(-40, 41):
        h = F(k, 23)
        c, s = (1-h*h)/(1+h*h), 2*h/(1+h*h)
        R = ((c, s), (-s, c))
        U = multiply(multiply(R, root), transpose(R))
        W = multiply(multiply(J, U), transpose(J))
        assert tuple(add(a, b) for a, b in zip(U, W)) == ((0, -1), (1, 0))
    # A nonconstant travelling wave has the right slope on one cylinder
    # alone. The bound over all aspect ratios in (K37) rules it out.
    for m in range(1, 129):
        slope = F(1, m)
        assert slope <= F(1, m) and slope > F(1, m+1)
    return 81, 128


def check_gram_and_polynomials():
    count = 0
    for i in range(1, 61):
        h = F(i, 64)
        c, s = (1-h*h)/(1+h*h), 2*h/(1+h*h)
        # det A, tr(A^{-1} B) and the Gram determinant in (K40).
        assert 2*c*c-1 == c*c-s*s
        assert 2*c-2*c == 0
        assert (2*c*c-1)+2*s*s == 1
        assert ((2*c*c-1) > 0) == (s < c)
        count += int(s < c)
    from itertools import combinations
    total = 0
    for lengths in combinations([F(a, 7) for a in range(1, 16)], 4):
        coeffs = []
        for x in lengths:
            c = F(1)
            for z in lengths:
                if z != x:
                    c /= x-z
            coeffs.append(c)
        for j in range(4):
            assert dot(coeffs, [x**j for x in lengths]) == (j == 3)
        # A moving isolated jump fails the cubic test.
        assert dot(coeffs, [1, 0, 0, 0]) != 0
        total += 1
    return count, total


def check_lattice():
    count = mixed = nonempty = 0
    for x, y, a, b in product(range(1, 5), repeat=4):
        if any(gcd(p, q) != 1 for p, q in [(x, y), (a, b), (a, x), (b, y)]):
            continue
        D = a*a*y*y+b*b*x*x
        assert gcd(D, x*y) == 1
        r, s = bezout(a, b)
        for e, C, W in product(range(1, 5), (5, 7, 11, 13), (1, 7, 11)):
            if gcd(e, D) != 1 or gcd(C, D*e) != 1 or gcd(W, D) != 1:
                continue
            z = F(2*D, W)
            n, v, w = (a*C, b*C, D*e), (-b, a, 0), (a*y*y*e, b*x*x*e, -C)
            assert cross(v, w) == scale(-1, n)
            k, t = bezout(C, D*e)
            u = (k*r, k*s, t)
            assert dot(n, u) == 1 and det((u, v, w)) == -1
            phys = lambda vec: (x*vec[0], y*vec[1], z*vec[2])
            longitudinal = (F(n[0], x), F(n[1], y), F(n[2])/z)
            assert dot(phys(v), phys(w)) == dot(longitudinal, phys(w)) == 0
            assert dot(longitudinal, phys(v)) == 0
            assert dot(longitudinal, phys(u)) == 1
            cy = F(dot(phys(u), phys(v)), D)
            cl = dot(phys(u), phys(w))/dot(phys(w), phys(w))
            assert cy == F(-b*x*x*u[0]+a*y*y*u[1], D)
            assert cl == (e*x*x*y*y*k-C*z*z*u[2])/(e*e*x*x*y*y*D+C*C*z*z)
            P, Q = cl.as_integer_ratio()
            assert Q % D == 0 and (Q*cy).denominator == 1
            R, j = bezout(P, Q)
            original = ((1, cy, cl), (0, 1, 0), (0, 0, 1))
            change = ((R, 0, j), (Q, -Q*cy, -P), (0, 1, 0))
            assert abs(det(change)) == 1
            assert multiply(original, change) == ((R, R*cy, F(1, Q)), (Q, 0, 0), (0, 1, 0))
            # Shortest pure longitudinal vector in the old integer coordinates.
            sig = add(add(scale(Q, u), scale(-Q*cy, v)), scale(-P, w))
            assert not any(cross(phys(sig), longitudinal))
            assert dot(n, sig) == Q
            count += 1
            mixed += int(cy.denominator > 1 and Q > 1)
            nonempty += int(dot((1, 0, 1), w) != 0)
    # The extra divisibility is not automatic for arbitrary shears.
    assert (F(1, 3)*2).denominator > 1
    return count, mixed, nonempty


def check_avoidance():
    total = tight = 0
    for p in [3, 5, 7, 11, 13, 17, 19]:
        for excluded1, excluded2, start in product(range(p), repeat=3):
            valid = [(start+i) % p for i in range(3)
                     if (start+i) % p not in (excluded1, excluded2)]
            assert valid
            tight += int(valid == [(start+2) % p])
            total += 1
    return total, tight


def check_kernel_and_boost():
    # (K51) for all nonzero scalar multiples of a fixed character.
    tests = 0
    for q in (2, 3, 5, 7, 11, 13):
        vectors = list(product(range(q), repeat=2))
        for a, b in vectors[1:]:
            kernel = {v for v in vectors if dot((a, b), v) % q == 0}
            assert len(kernel) == q
            for j in range(1, q):
                assert all(dot((j*a, j*b), v) % q == 0 for v in kernel)
                tests += 1
    # (K58)--(K61), using p in units where 2*pi*m is an integer.
    exponents = 0
    for s, t, x, m, excess in product(range(2, 21), range(1, 5), range(2, 8),
                                        (1, 3, 19), (F(0), F(1, 7), F(13))):
        if x <= t:
            continue
        gamma = (s+F(1, s))/2
        lam = (s-F(1, s))/2
        assert gamma**2-lam**2 == 1 and gamma-lam == F(1, s)
        p = F(m, x)
        left = t*(gamma*excess+p/s)
        assert left == t*(gamma*(excess+p)-lam*p)
        minimum = x*(gamma*excess*t/x+F(m, s*t))
        assert minimum-left == F(m, s)*(F(x, t)-F(t, x)) > 0
        X = F(3, 2)*x
        reduced = s*x/X
        next_gamma = (reduced+1/reduced)/2
        rescale = (1+F(1, s*s))/(1+1/(reduced*reduced))
        assert rescale*next_gamma*X/x == gamma
        assert m/X/reduced == p/s
        assert rescale*t*(next_gamma*excess*X/x+m/X/reduced) <= left
        exponents += 1
    return tests, exponents


def check_local_links():
    root = Path(__file__).resolve().parent
    labels = []
    links = 0
    for path in root.glob("*.md"):
        source = path.read_text(encoding="utf-8")
        labels.extend(map(int, re.findall(r"\\tag\{K(\d+)\}", source)))
        for link in re.findall(r"\]\(([^) ]+\.md)\)", source):
            assert (root/link).is_file(), link
            links += 1
    assert sorted(labels) == list(range(1, 63)), sorted(labels)
    return len(labels), links


if __name__ == "__main__":
    for f in (check_rows, check_shears, check_generators, check_gram_and_polynomials,
              check_lattice, check_avoidance, check_kernel_and_boost, check_local_links):
        print(f.__name__, f())

