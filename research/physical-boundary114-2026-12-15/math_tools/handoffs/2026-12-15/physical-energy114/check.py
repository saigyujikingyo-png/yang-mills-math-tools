"""Finite checks for physical-energy114. No data files or third-party packages."""

from cmath import exp as cexp
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb, exp, factorial, gcd, pi, sin


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def close(a, b, label, tol=3e-11):
    require(abs(a - b) <= tol * (1 + abs(a) + abs(b)), (label, a, b))


def e(x):
    return cexp(2j * pi * x)


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    sign, p = 1, 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            sign *= -1
            if n % p == 0:
                return 0
        p += 1
    return -sign if n > 1 else sign


def ramanujan(d, m):
    return sum(j * mobius(d // j) for j in divisors(d) if m % j == 0)


def arithmetic():
    count = 0
    for q in [1, 6, 12, 20, 27, 60, 84]:
        ds = divisors(q)
        rho = [sum(F(ramanujan(d, m), d**4) for d in ds) for m in range(q)]
        require(min(rho) > 0 and sum(rho) == q, ("E3", q))
        for k in range(q):
            d = q // gcd(q, k)
            coeff = sum(float(rho[m]) * e(-k * m / q) for m in range(q)) / q
            close(coeff, d**-4, ("E3 DFT", q, k))
            count += 1
        for r in ds:
            for j in range(r):
                target = sum(F(ramanujan(d, j), d**4) for d in divisors(r))
                require(sum(rho[j::r]) * r == target * q, ("E3 projection", q, r, j))
    for p in [2, 3, 5, 7, 11]:
        for v in range(4):
            m = p**v
            left = 1
            for k in range(1, v + 3):
                # At a prime power the divisor sum has only two possible terms.
                c = (p**k if v >= k else 0) - (p**(k-1) if v >= k - 1 else 0)
                left += F(c, p**(4 * k))
            right = (1 - F(1, p**4)) * sum(F(1, p**(3 * j)) for j in range(v + 1))
            require(left == right, ("E3 product", p, m))
    return count


def finite_heat():
    # E2 pays for overlapping positive windows without any disjointness claim.
    starts, weights, length = [0, 2, 3, 6, 10], [7, 5, 8, 9, 6], 5
    square = sum(sum(w for j, w in zip(starts, weights) if j <= h < j + length)**2
                 for h in range(15))
    require(square > length * sum(w*w for w in weights), "E2 overlap")
    # E7 before taking a limit. A thermal row includes all its multiplicities.
    rows = {1: [0.3, 1.5], 2: [1.1, 1.1, 2.4], 4: [0.02, 0.8], 7: [3.2]}
    a, b, theta = 0.037, 0.43 - 0.27j, 0.31
    raw = sum(v * cexp(-b * v - (a + 1j * theta) * (2*pi*m + v))
              for m in rows for v in rows[m])
    factored = sum(e(-m*theta) * exp(-2*pi*a*m) *
                   sum(v * cexp(-(b + a + 1j*theta) * v) for v in rows[m])
                   for m in rows)
    close(raw, factored, "E7 tilted U")
    coeffs = {m: sum(v * cexp(-b*v) for v in rows[m]) for m in rows}
    grid = 47
    samples = [sum(e(-m*j/grid) * exp(-2*pi*a*m) * val for m, val in coeffs.items())
               for j in range(grid)]
    for n in range(-8, 9):
        lhs = 4*pi*a / grid * sum(e(n*j/grid) * abs(v)**2 for j, v in enumerate(samples))
        rhs = exp(-2*pi*a*n) * sum(4*pi*a * exp(-4*pi*a*k)
                                    * coeffs.get(k+n, 0) * val.conjugate()
                                    for k, val in coeffs.items())
        close(lhs, rhs, ("E7 Parseval", n))
    # Kernel at the arithmetic pole is D/(2 B^2 T). The global multiplier is 4 pi.
    close(4*pi * pi * abs(1 / (2*b*b))**2, pi**2 / abs(b)**4, "E7 atom")
    return square


def primitive_rows(bound):
    for c in range(bound + 1):
        for d in range(-bound, bound + 1):
            if gcd(c, d) != 1 or (c == 0 and d < 0):
                continue
            if c == 0:
                yield 1, 0, c, d
            else:
                top = pow(d, -1, c)
                yield top, (top*d - 1) // c, c, d


def transformations():
    total = 0
    for a, b, c, d in primitive_rows(14):
        require(a*d-b*c == 1, "unimodular")
        for x, y, theta in [(F(1, 3), F(5, 4), F(2, 5)),
                            (F(-2, 7), F(2, 3), F(-5, 3)),
                            (F(4, 9), F(7, 11), F(11, 13))]:
            ct, cx = c*theta + d, c*x + d
            if not ct or not cx:
                continue
            norm = cx**2 + (c*y)**2
            xp = ((a*x + b)*cx + a*c*y*y) / norm
            yp = y / norm
            tp = (a*theta + b) / ct
            distance, moved = (theta-x)**2 + y**2, (tp-xp)**2 + yp**2
            require(moved == distance / (norm * ct**2), "cross ratio with z")
            atom = 1 / (theta.denominator**8 * distance**2)
            new_atom = 1 / (tp.denominator**8 * moved**2)
            scale = norm**2 / ct**4
            require(new_atom == scale * atom, "E8 atom transformation")
            require(yp**4 * scale / moved**2 == y**4 / distance**2, "E9 lambda")
            # E10. Sine squared from the planar determinant and from the new height.
            require((cx*y - c*y*(x-theta))**2 / (norm*distance) == yp**2/moved,
                    "E10 angular width")
            require((yp/y)**2 * norm**-2 * scale == norm**-2 / ct**4, "E12 area")
            up = (a*x + b) / cx
            require((tp-up)**4 == (theta-x)**4 / (cx**4 * ct**4), "E12 endpoints")
            total += 1
    return total


def angular_packing():
    heights = [F(1, 8), F(1, 32), F(1, 128)]
    x, y = F(1, 3), F(5, 4)
    tested = 0
    for s in heights:
        for theta in [F(2, 5), F(-17, 7), F(123, 11)]:
            shells = {}
            for a, b, c, d in primitive_rows(32):
                norm = (c*x+d)**2 + (c*y)**2
                if not s <= y/norm <= 2*s or c*theta+d == 0:
                    continue
                dist2 = ((theta-x)**2 + y*y) / (norm*(c*theta+d)**2)
                h = s
                while 4*h*h <= dist2:
                    h *= 2
                require(h*h <= dist2 < 4*h*h, "E10 shell assignment")
                shells.setdefault(h, []).append((c, d, norm))
            for h, vectors in shells.items():
                require(len(vectors) <= 16*(1+1/h), "E10 packing")
                for (c, d, norm), (f, g, norm2) in combinations(vectors, 2):
                    require((c*g-d*f)**2 * y*y >= s*s*norm*norm2, "E10 separation")
                    tested += 1
    return tested


def rational_intervals():
    tested, max_overlap = 0, 0
    for q0 in [9, 24, 48]:
        for length in [16, 37, 256]:
            intervals, inverse = [], []
            for q in range(q0, 2*q0):
                for p in range(1, q):
                    if gcd(p, q) != 1:
                        continue
                    r = F(p, q)
                    a = (-pow(p, -1, q)) % q
                    b = (-1-a*p) // q
                    require(-a*p - b*q == 1, "E14 matrix")
                    left, right = r + F(1, length*q*q), r + F(2, length*q*q)
                    intervals.append((left, right))
                    inverse.append(F(a, q))
                    theta = (left + right) / 2
                    for x in [theta + F(1, 2), theta - F(2), theta + F(4)]:
                        tx = (a*x+b) / (q*x-p)
                        tt = (a*theta+b) / (q*theta-p)
                        require(abs(tx - F(a, q)) <= F(4, q0*q0), "E14 image width")
                        require(length/2 < F(a, q)-tt < length, "E14 translated angle")
                        scale = ((q*x-p)*(q*theta-p))**-4
                        require(scale >= F(length, 2*(4+1))**4, "E14 density scale")
                        require(abs(tx-tt) < length+1, "E14 high-frequency range")
                    tested += 1
            intervals.sort()
            inverse.sort()
            require(all(end < nxt for (_, end), (nxt, _) in zip(intervals, intervals[1:])),
                    "E14 disjoint")
            require(all(q-p >= F(1, 4*q0**2) for p, q in zip(inverse, inverse[1:])),
                    "E14 inverse gaps")
            lo = 0
            for hi, endpoint in enumerate(inverse):
                while endpoint - inverse[lo] > F(8, q0**2):
                    lo += 1
                max_overlap = max(max_overlap, hi - lo + 1)
            require(max_overlap <= 33, "E14 finite overlap at delta=1/2")
            covered = sum(end-start for start, end in intervals)
            require(covered > F(1, 20*length), "E14 coverage")
    return tested, max_overlap


def windows():
    # E10. Integral against the triangular test computed via pair differences.
    points = [F(1, 4), F(3, 8), F(7, 4), F(7, 4), F(9, 2), F(6)]
    weights = [float(v) * exp(-0.3 * float(v)) for v in points]

    def triangular(t0):
        total = 0j
        for i, x in enumerate(points):
            for j, y in enumerate(points):
                diff = float(x-y)
                coeff = 1 if not diff else (sin(diff/2) / (diff/2))**2
                total += weights[i] * weights[j] * cexp(-1j*t0*diff) * coeff
        close(total.imag, 0, "E10 real positive quadratic form")
        return total.real

    zero = triangular(0)
    for t0 in [-93.2, -2.1, 0.75, 2, 13.1]:
        require(-1e-12 <= triangular(t0) <= zero + 1e-12, "E10 positive kernel")
    # E15. Inverse Fourier transform of the squared interval multiplier.
    coeff = [F(2), F(-5), F(3), F(1), F(7), F(-3)]
    for h in [F(1, 2), F(3, 2), F(6), F(13)]:
        edges = sorted({v for v in points} | {v-h for v in points})
        real = F(0)
        for left, right in zip(edges, edges[1:]):
            z = (left + right) / 2
            val = sum(c for v, c in zip(points, coeff) if z < v <= z+h)
            real += (right-left) * val**2
        spectral = sum(a*b*max(F(0), h-abs(v-w))
                       for v, a in zip(points, coeff) for w, b in zip(points, coeff))
        require(real == spectral, "E15 Parseval")
    for y in [F(1, 16), F(2, 3), F(1)]:
        def gamma_moment(power):
            return 4*y**3 * factorial(power) / (2*y)**(power+1)

        require(gamma_moment(2) == 1 and gamma_moment(1) == y, "E17 probabilities")
    close((4/(2*pi))*4, 8/pi, "E13 E15 coefficient")
    rho, h = F(7, 9), F(2, 3)
    close(e(float(3-rho*h)), e(float(-rho*h)), "E18 integer")
    require(abs(1-e(float(-rho*h))) > 1, "E18 continuous negative control")


def square_bins():
    # E21. Retain integer bins in U and split by the integer part of V.
    tests = 0
    for b in [0.05, 0.7, 3.1]:
        for scale in [1.75, 15, 120]:
            for j in range(12):
                bins, owners, upper = Counter(), {}, 0.0
                for m in range(1, 46):
                    p = 2*pi*m
                    vs = [j + ((m+k*k) % 101 + 0.5)/101 for k in range(8)]
                    for v in vs:
                        index = int(p+v)
                        require(owners.setdefault(index, m) == m, "E21 disjoint U bins")
                        bins[index] += v*exp(-b*v - index/scale)
                    upper += (exp(-b*j - 2*(p-1)/scale)
                              * sum(v*exp(-b*v/2) for v in vs)**2)
                require(sum(mass**2 for mass in bins.values()) <= upper, "E21 bound")
                tests += 1
    return tests


def phases_and_cover():
    for p in [11, 13, 17, 29]:
        r = 4
        active = [m for m in range(p) if all((m+j) % p for j in range(1, r))]
        require(F(sum(m % p == 0 for m in active), len(active)) == F(1, p-r+1),
                "E19 conditional activation")
    examples = [[1]*16, [1, 1, 2, 2, 2, 3, 5, 8, 10, 13], [3, 7, 9, 11, 17, 23]]
    for inc in examples:
        counts = Counter({0: 1})
        for v in inc:
            counts += Counter({t+v: n for t, n in counts.items()})
        require(sum(counts.values()) == 2**len(inc), "E19 mass")
        require(max(counts.values()) <= comb(len(inc), len(inc)//2), "E19 antichain")
    eps = F(1, 100)
    require(F(9, 2) > 4 and 24*eps < 1, "E20 covering")
    # A concrete low-dimensional net size times the torus small-ball bound.
    n, dim, radius = 2048, 32, 10
    require((1+2*radius/eps)**dim * (24*eps)**(n//2) < F(1, 2), "E20 finite case")


if __name__ == "__main__":
    print("E2 overlap energy", finite_heat())
    print("E3 arithmetic Fourier coefficients", arithmetic())
    print("E8-E12 exact transformations", transformations())
    print("E10 direction pairs", angular_packing())
    print("E14 intervals and maximum overlap", rational_intervals())
    windows()
    phases_and_cover()
    print("E15-E20 windows, negative control, antichains and covering OK")
    print("E21 finite U-bin tests", square_bins())
