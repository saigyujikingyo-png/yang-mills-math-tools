"""Independent finite checks for the round 114 energy audit. No file I/O."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import factorial, gcd, isqrt, log, pi


def check(test, name):
    if not test:
        raise AssertionError(name)


def recursion():
    """P8 and P9, including the Jacobian and the dyadic contraction."""
    # z = (X theta)^(-2) on the two inverse branches.
    for i in range(257):
        z = F(i, 1024)
        check((1 + z)**2 / (1 - z) <= F(25, 12), "P8 inverse branches")
    inverse_bound = 2 * F(25, 12) * (2 + 14 * 7 * 4) * 38 * 3
    check(inverse_bound < 200000, "P8 integer majorant")
    contraction = F(128 * 200000, 8192**2) * F(8, 7)
    check(contraction < F(1, 2), "P9 homogeneous contraction")
    return inverse_bound, contraction


def arithmetic():
    """C1 by p-adic conditional expectation, then exact autocorrelations."""
    total = 0
    for q in (1, 2, 4, 6, 12, 18, 25, 27, 45, 64, 72, 125, 225, 300):
        divisors = [d for d in range(1, q + 1) if q % d == 0]
        factors = []
        rest = q
        for p in range(2, q + 1):
            power = 1
            while rest % p == 0:
                rest //= p
                power *= p
            if power > 1:
                factors.append((p, power))

        def density(j):
            val = F(1)
            for p, power in factors:
                local, n = F(0), 1
                while n <= power and j % n == 0:
                    local += F(1, n**3)
                    n *= p
                if j % power == 0:
                    # Beyond v_p(q), each extra digit vanishes with chance 1/p.
                    local += F(1, power**3 * (p**4 - 1))
                val *= (1 - F(1, p**4)) * local
            return val

        def harmonic(j, exponent):
            # Sum of all characters of a cyclic group, grouped by exact order.
            values = {}
            for d in divisors:
                values[d] = (d if j % d == 0 else 0) - sum(
                    v for n, v in values.items() if d % n == 0)
            return sum(F(v, d**exponent) for d, v in values.items())

        rho = [density(j) for j in range(q)]
        check(min(rho) > 0 and sum(rho) == q, "E3 conditional means")
        for j in range(q):
            check(rho[j] == harmonic(j, 4), "E3 order-four coefficients")
        for shift in (-13, -1, 0, 2, 7, 15, 32):
            corr = sum(rho[j] * rho[(j + shift) % q] for j in range(q)) / q
            check(corr == harmonic(shift, 8), "E7 squared rational atoms")
        total += q
    return total


def formal_shear():
    """Compare all Laurent coefficients in (theta,t), without quadrature.

    V = 2 pi j, P = 2 pi m.  Omit the common 2 pi in each amplitude.
    r = exp(-2 pi a), s = exp(-2 pi y).  The signed frequency convention
    is e(-n theta - l t).  The last component is the integer multiplicity.
    """
    r, s = F(3, 5), F(4, 7)
    rows = [(1, 0, 7), (1, 3, 2), (2, 1, 1), (2, 4, 3),
            (3, 5, 1), (5, 2, 2), (8, 1, 4)]
    original = defaultdict(F)
    wrong_sign = defaultdict(F)
    thermal = defaultdict(lambda: defaultdict(F))
    for m, j, mult in rows:
        if j == 0:
            continue
        amplitude = mult * j * r**(m + j) * s**j
        # -(m+j) theta + j x, with x = theta - t.
        original[m + j - j, j] += amplitude
        wrong_sign[m + j + j, -j] += amplitude
        thermal[m][j] += mult * j * (r * s)**j

    def square(poly):
        result = defaultdict(F)
        for (m, j), coeff in poly.items():
            for (k, h), other in poly.items():
                result[m - k, j - h] += coeff * other
        return dict(result)

    expected = defaultdict(F)
    for n in range(-max(thermal), max(thermal) + 1):
        for k, right in thermal.items():
            if k + n not in thermal:
                continue
            for j, a in thermal[k + n].items():
                for h, b in right.items():
                    expected[n, j - h] += r**n * r**(2 * k) * a * b
    actual = square(original)
    check(actual == expected, "E7 shear and all signed Fourier coefficients")
    check(square(wrong_sign) != expected, "E7 reflected-temperature control")
    check(actual.get((1, 2), 0) != actual.get((-1, 2), 0), "E7 sign sensitivity")
    check(actual[0, 0] == sum(u * u for u in original.values()), "E7 diagonal")
    return len(expected)


def matrix_rows(bound):
    """One representative per primitive bottom row up to simultaneous sign."""
    yield 1, 0, 0, 1
    for c in range(1, bound + 1):
        for d in range(-bound, bound + 1):
            if gcd(c, d) == 1:
                a = pow(d, -1, c)
                yield a, (a * d - 1) // c, c, d


def densities():
    total = 0
    tests = [(F(2, 11), F(7, 5), F(-3, 13)),
             (F(-1, 3), F(1, 512), F(1, 6)),
             (F(-7, 5), F(11, 4), F(9, 7))]
    for a, b, c, d in matrix_rows(11):
        check(a * d - b * c == 1, "SL2")
        for x, y, theta in tests:
            u, v = c * x + d, c * theta + d
            if not u or not v:
                continue
            norm = u**2 + (c * y)**2
            xp = ((a * x + b) * u + a * c * y**2) / norm
            yp = y / norm
            tp = (a * theta + b) / v
            xp_real = (a * x + b) / u
            check(xp - xp_real == c * y**2 / (u * norm), "E12 boundary error")
            dist2, dist2p = (x - theta)**2 + y**2, (xp - tp)**2 + yp**2
            old_atom = 1 / (theta.denominator**8 * dist2**2)
            new_atom = 1 / (tp.denominator**8 * dist2p**2)
            jacobian = norm**-2
            # Atom per dx dy, then multiplied by y^2, then divided by distance^4.
            check(new_atom * jacobian == old_atom / v**4, "E8 joint measure")
            xi_ratio = yp**2 * new_atom * jacobian / (y**2 * old_atom)
            check(xi_ratio == 1 / (v**4 * norm**2), "E12 joint measure")
            check(xi_ratio == (dist2p / dist2)**2, "E9 invariant measure")
            # |theta-x|^2 dtheta dx has the same endpoint law and cubic tails.
            control = ((tp - xp_real)**2 / (v**2 * u**2)) / (theta - x)**2
            check(control == 1 / (v**4 * u**4), "E12 continuous control")
            total += 1
    return total


def directions():
    """Dyadic shells and exact determinant lower bounds on the sine."""
    x, y = F(2, 11), F(7, 5)
    pairs, shells = 0, 0
    for power in [3, 5, 7, 9]:
        s = F(1, 2**power)
        # |c| <= 1/sqrt(s y), |d| <= sqrt(y/s) + |cx|.
        bound = 3 * (isqrt(2**power) + 1)
        for theta in (F(1, 13), F(-8, 7), F(57, 11)):
            groups = defaultdict(list)
            for _, _, c, d in matrix_rows(bound):
                u, v = c * x + d, c * theta + d
                norm = u**2 + (c * y)**2
                yp = y / norm
                if not v or not s <= yp <= 2 * s:
                    continue
                dist2 = ((x - theta)**2 + y**2) / (norm * v**2)
                h = s
                while 4 * h**2 <= dist2:
                    h *= 2
                sine2 = ((u * y - c * y * (x - theta))**2
                         / (norm * ((x - theta)**2 + y**2)))
                check(sine2 == yp**2 / dist2 <= (2 * s / h)**2, "E10 sine")
                groups[h].append((c, d, norm))
            for h, group in groups.items():
                check(len(group) <= 1 + 7 / h, "E10 shell length")
                for (c, d, u), (e, f, v) in combinations(group, 2):
                    check((c * f - d * e)**2 * y**2 >= s**2 * u * v,
                          "E10 primitive separation")
                    pairs += 1
                shells += 1
    return shells, pairs


def coprime_coverage():
    """Exact circle and interval coverage at finite Q, then display the ratios."""
    results = []
    left, right = F(1, 5), F(3, 7)
    length = 23
    for start in [16, 64, 256, 512]:
        whole, part = F(0), F(0)
        for q in range(start, 2 * start):
            numerators = [p for p in range(1, q) if gcd(p, q) == 1]
            whole += F(len(numerators), q**2)
            # Endpoints in these tests cannot straddle a/b unless p/q = a/b.
            # A direct computation with integer endpoints avoids float rounding.
            inside = 0
            for p in numerators:
                l, r, den = length * p * q + 1, length * p * q + 2, length * q*q
                if l * left.denominator >= den * left.numerator and (
                        r * right.denominator <= den * right.numerator):
                    inside += 1
                else:
                    check(r * left.denominator <= den * left.numerator or
                          l * right.denominator >= den * right.numerator,
                          "E14 endpoint straddling")
            part += F(inside, q**2)
        # An independent divisor inversion gives the same full coverage.
        totients = [0] * (2 * start)
        divisor_sums = [0] * (2 * start)
        for n in range(1, 2 * start):
            totients[n] = n - divisor_sums[n]
            for multiple in range(2 * n, 2 * start, n):
                divisor_sums[multiple] += totients[n]
        check(whole == sum(F(totients[q], q*q) for q in range(start, 2 * start)),
              "E14 full coverage by divisor inversion")
        local = part / (right - left)
        check(F(1, 4) < min(local, whole) <= max(local, whole) < F(1, 2),
              "E14 finite coverage")
        results.append((start, round(float(whole), 8), round(float(local), 8)))
    return results


def rational_images():
    """Check both endpoints of each source interval and the x-overlap bound."""
    start, length = 48, 37
    delta, radius = F(2, 5), F(5, 2)
    translations = []
    for q in range(start, 2 * start):
        for p in range(1, q):
            if gcd(p, q) > 1:
                continue
            a = (-pow(p, -1, q)) % q
            b = (-1 - a * p) // q
            translations.append(F(a, q))
            for factor in (1, 2):
                theta = F(p, q) + F(factor, length * q*q)
                tp = (a * theta + b) / (q * theta - p)
                check(F(a, q) - tp == F(length, factor), "E14 left endpoint")
                for shift in (-radius, -delta, delta, radius):
                    x = theta + shift
                    xp = (a * x + b) / (q * x - p)
                    check(abs(xp - F(a, q)) <= 2 / (delta * start**2),
                          "E14 second image")
                    product = (q * theta - p) * (q * x - p)
                    check(product**-4 >= (length / (2 * (radius + 1)))**4,
                          "E14 amplification")
    translations.sort()
    lo, largest = 0, 0
    for i, val in enumerate(translations):
        if i:
            check(val - translations[i - 1] >= F(1, 4 * start**2), "E14 spacing")
        while val - translations[lo] > 4 / (delta * start**2):
            lo += 1
        largest = max(largest, i - lo + 1)
    check(largest <= 1 + 16 / delta, "E14 overlap")
    return len(translations), largest


def periodic_windows():
    """C10 and C12 on a four-periodic row law with rational heat weights."""
    # Rows are integer counts at v = 1, 2, 3, 4, 5. Uniform row shifts give the law.
    rows = [(1, 0, 4, 0, 0), (0, 2, 1, 2, 0), (3, 2, 0, 0, 1), (1, 0, 0, 1, 2)]
    points = range(1, 6)
    coeff = [2, -3, 1, 4]

    def fourier(values):
        # Unnormalized DFT, real and imaginary components separately.
        a, b, c, d = values
        return [(a+b+c+d, 0), (a-c, d-b), (a-b+c-d, 0), (a-c, b-d)]

    multiplier = [u*u + v*v for u, v in fourier(coeff)]
    strict = 0
    for heat in (F(2, 3), F(5, 9)):
        thermal = {}
        for v in points:
            mean = F(sum(row[v-1] for row in rows), 4)
            thermal[v] = [v * heat**v * (row[v-1] - mean) for row in rows]
        spectrum = {v: fourier(thermal[v]) for v in points}
        for h in (F(1, 2), F(7, 4), F(11, 3), F(8)):
            edges = sorted(set(points) | {v - h for v in points} | {F(0)})
            full, restricted = F(0), F(0)
            for left, right in zip(edges, edges[1:]):
                u = F(left + right, 2)
                for shift in range(4):
                    amp = sum(coeff[m] * thermal[v][(m + shift) % 4]
                              for m in range(4) for v in points if u < v <= u + h)
                    cost = F(right - left, 4) * amp**2
                    full += cost
                    if u > 0:
                        restricted += cost
                    counts = [sum(rows[(m + shift) % 4][v-1]
                                  for v in points if u < v <= u+h) for m in range(4)]
                    # The phase cancellation only needs integer counts.
                    rho = [F(1, 4), F(2, 7), F(4, 5), F(7, 11)]
                    raw = sum(k * (n - r*h) for k, n, r in zip(coeff, counts, rho))
                    phase = -h * sum(k * r for k, r in zip(coeff, rho))
                    check(raw % 1 == phase % 1, "E18 integer window")
                    check(phase % 1 != 0, "E18 continuous control")
            spectral = F(0)
            for v in points:
                for w in points:
                    for j in range(4):
                        a, b = spectrum[v][j]
                        c, d = spectrum[w][j]
                        # The inverse transform of the squared window, divided by 2 pi.
                        overlap = max(0, h - abs(v-w))
                        spectral += F(multiplier[j], 16) * (a*c + b*d) * overlap
            check(restricted <= full == spectral, "E15 uniform shift and window")
            strict += restricted < full
    check(strict and strict < 8, "E15 strict and equal cases")
    return strict


def windows():
    for y in (F(1, 1000), F(4, 7), F(1)):
        def moment(k):
            return 4 * y**3 * factorial(k + 2) / (2 * y)**(k + 3)

        check(moment(0) == 1 and moment(-1) == y, "E15 E17 gamma moments")
    check(F(2**3, factorial(2)) * F(4, 2) == 8, "E15 to E16 in units of 1/pi")
    check(F(2) * F(2**3 - 1, 3) == F(14, 3), "E17 error in units of pi")
    # A sequence with the E11 prelimit upper bounds but divergent inverse moment.
    for j in (10, 100, 1000, 10**5):
        t, mass = F(1, j), F(1, j)
        check(mass / t**2 == j, "E16 incorrect limit order")
        for T in (t / 2, t, 2 * t, F(1), F(2)):
            observed = mass if t <= T else F(0)
            check(observed <= (T**3 + F(1, j) if T <= 1 else T), "E11 controls")
    # Geometric center and radius for a cyclic lift of either coordinate.
    for t in (F(0), F(-123, 13), F(135, 4)):
        for theta in (F(0), F(1, 7), F(5, 6)):
            count = sum(0 <= theta + k - t < 1 for k in range(-40, 41))
            check(count == 1, "E14 simultaneous translations")


def fair_bits():
    support = [-13, 0, 4, 11, 21]
    m0 = 4
    # Deterministic illustration of thinning *after* revealing active primes.
    primes = (37, 79, 163, 331, 673)
    products = {F(1)}
    for idx, p in enumerate(primes):
        check(all(p % d for d in range(2, isqrt(p) + 1)), "prime")
        if idx:
            check(p >= 2 * primes[idx - 1], "E19 thinning")
        forbidden = {(-m) % p for m in support}
        b = next(u for u in range(p) if u not in forbidden)
        hit = {u for u in range((-m0) % p, p**2, p) if (u + m0) % (p**2)}
        miss = {b + p * j for j in range(1, p)}
        check(len(hit) == len(miss) == p - 1 and hit.isdisjoint(miss), "E19 fair bit")
        for u in hit | miss:
            check(all((u + m) % p for m in support if m != m0), "E19 other factors")
            check(((u + m0) % p == 0) == (u in hit), "E19 branch")
        ratio = 1 + F(1, p**3)
        products |= {x * ratio for x in products}
        check(len(products) == 2**(idx + 1), "E19 injective products")
    check(F(1, 7) < F(1, 2), "E19 logarithm tail vs leading increment")
    return len(products)


def cover():
    eps, radius = F(1, 100), 25
    check(4 < F(9, 2), "E20 more than half the coordinates")
    n, dimension = 1024, 24
    probability = (1 + 2 * radius / eps)**dimension * (24 * eps)**(n // 2)
    check(probability < F(1, 2), "E20 finite net bound")
    return n, dimension


if __name__ == "__main__":
    print("P8/P9 bound and contraction", *(str(x) for x in recursion()))
    print("E3/E7 conditional residues", arithmetic())
    print("E7 formal signed frequencies", formal_shear())
    print("E8-E12 joint Jacobian and control", densities())
    print("E10 shells and pairs", directions())
    print("E14 normalized coverage (Q, whole, interval)", coprime_coverage())
    print("E14 limiting reference (display only)", round(6 * log(2) / pi**2, 8))
    print("E14 images and max overlap", rational_images())
    print("E15 strict half-axis restrictions out of 8", periodic_windows())
    windows()
    print("E15-E17 normalizations and wrong-order witness OK")
    print("E19 distinct finite products", fair_bits())
    print("E20 finite cover (n, dimension)", cover())
