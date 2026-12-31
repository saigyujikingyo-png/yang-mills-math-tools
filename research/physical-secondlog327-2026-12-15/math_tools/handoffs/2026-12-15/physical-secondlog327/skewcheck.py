"""Finite exact checks for Skew.md. Run with python3 -IB check.py."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, gcd, prod


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


def scale(c, vector):
    return tuple(c * v for v in vector)


def determinant(columns):
    total = 0
    for perm in permutations(range(len(columns))):
        count = sum(a > b for i, a in enumerate(perm) for b in perm[i + 1:])
        total += (-1) ** count * prod(columns[i][r] for i, r in enumerate(perm))
    return total


def geometry():
    # Coordinates are original time, long direction and two transverse axes.
    r1, r2 = (0, 0, 1, 0), (0, 0, 0, 1)
    count = 0
    for q, k, v in product(range(2, 23), range(-3, 5), ((0, 0), (1, 0), (0, 1))):
        s, u = F(41 + 2 * k, 7), F(q + 1, 3)
        psi = (F(7 * k + 1, 9), F(k - q, 5))
        long = (0, s, *psi)
        time = add((u, 0, 0, 0), scale(F(1, q), long),
                   scale(F(v[0], q), r1), scale(F(v[1], q), r2))
        new_long = add(scale(q, time), scale(-1, long),
                       scale(-v[0], r1), scale(-v[1], r2))
        assert new_long == (q * u, 0, 0, 0)
        assert determinant((time, long, r1, r2)) == s * u
        assert determinant((time, new_long, r1, r2)) == -s * u
        assert time == add((0, s / q, 0, 0), scale(F(1, q), new_long),
                           scale((psi[0] + v[0]) / q, r1),
                           scale((psi[1] + v[1]) / q, r2))
        count += 1
    return count


def generators():
    count = 0
    for q in range(2, 31):
        for k, a, b in product(range(q), repeat=3):
            values = (k, (k + a) % q, (k + b) % q)
            recovered = (values[0], (values[1] - k) % q, (values[2] - k) % q)
            assert recovered == (k, a, b)
            assert any(values) == bool(k or a or b)
            count += 1
    return count


def primitive_angles():
    r1, r2 = (0, 0, 1, 0), (0, 0, 0, 1)
    count = 0
    for q in range(2, 24):
        for p in range(1, q):
            if gcd(p, q) != 1:
                continue
            d = pow(p, -1, q)
            n = (1-p*d)//q
            psi = F(p-3, q+1), F(7, p+1)
            s, u = F(88, 3), F(5, 4)
            long = (0, s, *psi)
            for v in ((1, 5), (p, -q), (-3, 0), (0, 0)):
                time = add((u, 0, 0, 0), scale(F(p, q), long),
                           scale(F(v[0], q), r1), scale(F(v[1], q), r2))
                new_time = add(scale(d, time), scale(n, long))
                new_long = add(scale(q, time), scale(-p, long),
                               scale(-v[0], r1), scale(-v[1], r2))
                assert new_long == (q*u, 0, 0, 0)
                assert new_time == (d*u, s/q, (psi[0]+d*v[0])/q, (psi[1]+d*v[1])/q)
                assert determinant((new_time, new_long, r1, r2)) == -s*u
                count += 1
    return count


def orthogonality():
    # A character on the q-grid may be represented by any residue, including
    # large residues that vanish on many of the smaller denominator grids.
    count = 0
    for q in [factorial(i) for i in range(3, 9)]:
        units = {p for p in range(q) if gcd(p, q) == 1}
        for prime in (2, 3, 5, 7):
            power = prime
            while q % (prime*power) == 0:
                shift = q // power
                assert {(p + shift) % q for p in units} == units
                for label in (power//prime, power//prime + power, q-power//prime):
                    assert label % power != 0 and (label*shift) % q != 0
                    count += 1
                power *= prime
    return count


def multiply(left, right):
    out = [F(0)] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i+j] += x * y
    return out


def evaluate(poly, x):
    value = 0
    for coefficient in reversed(poly):
        value = value * x + coefficient
    return value


def weighted_traces():
    # A = exp(delta * aS), v = exp(delta * nu), m = 1/delta.
    # Keep q-root phases as formal slots, so all identities hold exactly.
    # The same character is inserted once at every n, even when q divides n.
    pairs = selectors = 0
    for s in (6, 9, 12):
        m = 2 * s
        a = F(3, 2)
        for q in (2, 3, 5, 8):
            rows = [(a, 0, 2), (a, 1, 3), (a, q-1, 1),
                    (F(7, 5), 0, 1), (F(7, 5), 1, 2), (F(4, 3), q-1, 4),
                    (F(1), 0, 10**150), (F(3, 4), 1, 5)]
            points = [(s * (v / a)**m, (v - 1)**2, j, mult)
                      for v, j, mult in rows]
            traces = []
            for n in range(1, 10):
                slots = [F(0)] * q
                for j in range(q):
                    raw = [sum(mult * v**(m*n+shift)
                               for v, phase, mult in rows if phase == j)
                           for shift in (0, 1, 2)]
                    slots[j] = (s / a**m)**n * (raw[0] - 2 * raw[1] + raw[2])
                    assert slots[j] == sum(w * z**n * mult
                                           for z, w, phase, mult in points if phase == j)
                traces.append(slots)
                pairs += 1
            # Exact analogue of the continuous selector on a finite point set.
            for target, weight in sorted(set((z, w) for z, w, _, _ in points if w)):
                poly = [1 / (target * weight)]
                for z in sorted(set(row[0] for row in points) - {target}):
                    poly = multiply(poly, [-z/(target-z), 1/(target-z)])
                for j in range(q):
                    value = sum(c * traces[k][j] for k, c in enumerate(poly))
                    assert value == sum(mult for z, _, phase, mult in points
                                        if z == target and phase == j)
                selectors += 1
    return pairs, selectors


def moments():
    count = 0
    for s in (36, 55, 72):
        n = s // 2
        for poles in ((), (s,), (s, s, s//2), (s-1, s-1, s-1),
                      (s, 12, F(12) + F(1, s**n))):
            radius = F(1, s**n)
            dots = [F(2), F(1), F(1, 2), F(1, 5)]
            base = list(map(F, poles)) + dots
            moved = [F(p) - (i+1)*radius/4 for i, p in enumerate(poles)] + dots
            poly = [F(1)]
            for pole in poles:
                poly = multiply(poly, [pole*pole, -2*pole, 1])
            norm = sum(map(abs, poly))
            assert norm <= (1+s)**(2*len(poles))
            assert all(evaluate(poly, p) == 0 for p in poles)
            direct = sum(z**n * evaluate(poly, z) for z in moved)
            diffs = [sum(z**(n+k) for z in moved) - sum(z**(n+k) for z in base)
                     for k in range(len(poly))]
            remainder = sum(z**n * evaluate(poly, z) for z in dots)
            assert direct - remainder == sum(c * d for c, d in zip(poly, diffs))
            assert 0 <= direct <= remainder + norm * max(map(abs, diffs))
            assert remainder <= s**(2*len(poles)) * 2**(n-1) * sum(dots)
            # Verify that overlapping intervals count repeated and split poles.
            clusters = []
            for p in sorted(poles):
                lo, hi = p - radius, min(s, p + radius)
                if clusters and lo <= clusters[-1][1]:
                    clusters[-1][1] = max(hi, clusters[-1][1])
                else:
                    clusters.append([lo, hi])
            for lo, hi in clusters:
                assert hi - lo <= 2*len(poles)*radius
                assert sum(lo <= z <= hi for z in base) == sum(lo <= z <= hi for z in moved)
            count += 1
    return count


def endpoint():
    count = 0
    for s, u in product((128, 192, 256, 511), (2, 3, 4, 7, 16)):
        b = 8
        upper = F(b, s)
        lo = F(1, 2**(s//2))
        weights = [upper, F(3, s), F(1, s), F(7, 2*s)]
        assert sum(p**u for p in weights) <= upper**(u-1) * sum(weights)
        assert s**4 * lo**(u-1) <= upper**(u-1)
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("This check requires assertions")
    print("column changes", geometry())
    print("group characters", generators())
    print("primitive column changes", primitive_angles())
    print("unit permutations and phases", orthogonality())
    print("weighted traces and selector tests", *weighted_traces())
    print("moment and cluster tests", moments())
    print("endpoint tests", endpoint())
