"""Finite algebraic controls for ZR1–ZR19. Standard library, read only."""
from __future__ import annotations

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import comb, exp, factorial, log
from pathlib import Path
import re


COUNTS: Counter[str] = Counter()
MAX_ERROR = 0.0


def verify(topic: str, valid: bool, *context: object) -> None:
    if not valid:
        raise AssertionError((topic, *context))
    COUNTS[topic] += 1


def near(topic: str, actual: float, expected: float) -> None:
    global MAX_ERROR
    error = abs(actual - expected) / max(1.0, abs(actual), abs(expected))
    MAX_ERROR = max(MAX_ERROR, error)
    verify(topic, error < 5e-13, actual, expected, error)


def document() -> None:
    source = Path(__file__).with_name("README.md")
    note = source.read_text(encoding="utf-8")
    verify("document", re.findall(r"\\tag\{ZR(\d+)\}", note)
           == [str(v) for v in range(1, 20)])
    verify("document", note.count(r"\tag{ZR2a}") == 1)
    for link in re.findall(r"\]\(([^()\s]+\.md)\)", note):
        verify("document", (source.parent / link).is_file(), link)
    for left, right in ((r"\(", r"\)"), (r"\[", r"\]")):
        verify("document", note.count(left) == note.count(right), left)


def beta(p: int, q: int, s: Q) -> Q:
    return sum((-1)**j * comb(q - 1, j) * s**(p + j) / (p + j)
               for j in range(q))


def primitive_and_corrections() -> None:
    for m in (2, 3, 8, 13, 31, 40):
        infinity = Q(factorial(m - 1) * factorial(m), factorial(2 * m))
        for p, q in ((m, m + 1), (m + 1, m)):
            verify("beta", beta(p, q, Q(1)) == infinity)
        for h in range(1, 19):
            s = Q(h, 19)
            first, second = beta(m, m + 1, s), beta(m + 1, m, s)
            verify("beta", first + beta(m + 1, m, 1 - s) == infinity)
            verify("beta", 4**m * m * (first - second)
                   == (4 * s * (1 - s))**m)
    # F-F(infinity) = -beta(q,p,delta/(1+delta-ell)).
    # Compute Taylor coefficients from this reciprocal formula, then
    # divide by (1-ell)^m and multiply the truncated quotient back.
    for m, delta in product((3, 5, 8, 12), (Q(1, 11), Q(1, 32))):
        for p, q in ((m, m + 1), (m + 1, m)):
            coefficients = [
                -sum((-1)**j * comb(p - 1, j) * delta**(q + j)
                     * comb(q + j + n - 1, n)
                     / ((q + j) * (1 + delta)**(q + j + n))
                     for j in range(p))
                for n in range(m + 1)
            ]
            quotient = [sum(coefficients[n - j] * comb(m + j - 1, j)
                            for j in range(n + 1)) for n in range(m)]
            for n in range(m):
                restored = sum((-1)**j * comb(m, j) * quotient[n - j]
                               for j in range(n + 1))
                verify("Taylor", coefficients[n] == restored, m, n)
            verify("Taylor", coefficients[0]
                   == beta(p, q, 1 / (1 + delta)) - beta(p, q, Q(1)))


def poisson() -> None:
    # Rational parametrization of the upper unit semicircle.
    for j in range(65):
        t = Q(j, 8)
        a, b = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
        verify("Poisson", a*a + b*b == 1)
        for k in range(-20, 21):
            h = Q(k, 40)
            factor = (1 - h*h) / (1 - 2*h*a + h*h)**2
            verify("Poisson", Q(4, 27) <= factor <= 16)
        for i, k in product(range(-3, 4), range(-3, 4)):
            x, y = Q(i, 10), Q(k, 10)
            top, bottom = (a-x)**2 + (b-y)**2, (a-x)**2 + (b+y)**2
            lhs = (1 - x*x - y*y) * (1 / top - 1 / bottom)
            rhs = 4 * (1 - x*x - y*y) * y * b / (top * bottom)
            verify("Poisson", lhs == rhs and abs(rhs) <= 32*b)
    verify("Poisson", 16 / Q(4, 27) == 108)


def backwards() -> None:
    # A nonconstant model for the quadratic step only. It need not
    # satisfy every power estimate or any of the four-axis identities.
    for j in range(1, 32):
        nu = Q(j, 4096)
        energy = lambda r: nu * r**4 / (1 + nu * r**4)
        for l in range(1, 19):
            r = Q(1, 2**l)
            a, b = energy(r), energy(2*r)
            verify("dyadic", 16*a - b == 240*a*a / (1 + 15*a))
            verify("dyadic", 16*a >= b >= 8*a and a <= energy(1) / 8**l)
            verify("dyadic", (1 - 240*a / 16) * (16*a) <= b)
        verify("dyadic", nu / energy(1) <= exp(float(240 * energy(1) / 56)))
    for j in range(1, 21):
        x = 1.0 / j
        # D(x) = exp(-1/x) evades a uniform derivative ratio.
        derivative = lambda t: exp(-1/t) / (t*t)
        near("flat", derivative(2*x) / derivative(x/2), exp(1.5*j) / 16)


def shape(s: tuple[Q, Q, Q]) -> tuple[Q, Q]:
    return s[0] * s[1] * s[2], sorted(s)[1]


DENSITIES = [Q(1, 256), Q(1, 64), Q(1, 8), Q(1, 8), Q(1), Q(3), Q(7)]


def spectrum(s: tuple[Q, Q, Q]) -> tuple[list[Q], list[Q]]:
    volume, middle = shape(s)
    rem = [u / middle for u in (Q(1), Q(3, 2), Q(5))]
    return sorted([volume * u for u in DENSITIES] + rem), rem


def crossing() -> None:
    # Exact ordered and multiset comparisons before and after crossings.
    # The toy remainder 1/S2 has the requisite gap and real multipliers.
    edges = (Q(1, 2), Q(1), Q(3, 2), Q(2), Q(4))
    seen_crossing = False
    for s in product(edges, repeat=3):
        vol, mid = shape(s)
        full, rem = spectrum(s)
        for i, e in enumerate(full):
            low = i < len(DENSITIES) and DENSITIES[i] * vol * mid < 1
            verify("labels", (mid * e < 1) == low)
            if low:
                verify("labels", e == vol * DENSITIES[i])
            elif i < len(DENSITIES):
                seen_crossing |= e != vol * DENSITIES[i]
        for r in (Q(5, 4), Q(2), Q(3)):
            dest, tail = spectrum((r*s[0], s[1], s[2]))
            points = sorted(set(full + [e/r for e in dest]))
            for section in ((full, dest), (rem, tail)):
                verify("labels", all(e/r <= f <= e*r for e, f in zip(*section)))
            for a, b in zip(points, points[1:]):
                v = (a + b) / 2
                all_chords = sum(f/r < v < e for e, f in zip(full, dest))
                rem_chords = sum(f/r < v < e for e, f in zip(rem, tail))
                raw_diff = sum(f < r*v for f in dest) - sum(e < v for e in full)
                verify("coverage", all_chords == rem_chords == raw_diff)
    verify("labels", seen_crossing)


def heat() -> None:
    for t, b in product((0.125, 0.25, 0.5, 1, 2, 4, 8), range(1, 16)):
        w, upper = t, t + b / 7
        f = lambda x: 2 * exp(-x) - exp(-2*x)
        near("heat", f(w) - f(upper),
             2*(exp(-w) - exp(-upper)) - (exp(-2*w) - exp(-2*upper)))
        verify("heat", exp(-w) <= f(w) <= 2 * exp(-w))
        lhs = 0.5 * exp(-2*upper) * (upper**2 - w**2)
        rhs = (exp(-w) - exp(-upper)) - 0.5*(exp(-2*w) - exp(-2*upper))
        verify("heat", lhs <= rhs + 1e-14)
    for c, n in product((0.02, 0.1, 0.5), (1, 2, 5, 10)):
        r = 2
        while log(4) - 2*c*(r-1) > -(n+1)*log(r):
            r *= 2
        # Use the larger rational contraction r^(-n-1).
        value, envelope = Q(1), Q(1)
        for j in range(1, 17):
            x = Q((j * 71) % 11, 9)
            value = value / r**(n+1) + x / r**n
            envelope = max(envelope, x*r**(n*(j-1)))
            verify("envelope", value * r**(n*j) <= 2*envelope)
    for j in range(100):
        # Test the sufficient large threshold with unit prefactor.
        mu = 2.0**(-j)
        t = 512*(1 + log(1/mu))/mu
        verify("envelope", 6*log(t) - mu*t/8 < log(7/16) and mu*t > 48)


def cutoff(v: Q) -> Q:
    if v <= 0:
        return Q(1)
    if v >= 1:
        return Q(0)
    return (1 - v**3)**3


def weight(v: Q) -> Q:
    # Sum exactly up to the cubic-polynomial regime; from that point
    # all three monomials form geometric series with distinct ratios.
    value, factor = Q(0), Q(1, 2)
    while 16*v > 1:
        value += factor * (cutoff(v) - cutoff(16*v))
        v /= 16
        factor /= 2
    for p, coefficient in ((3, 3), (6, -3), (9, 1)):
        value += factor * coefficient * (16**p - 1) * v**p / (1-Q(1, 2*16**p))
    return value


def recursion() -> None:
    for i in range(-128, 129):
        v = Q(i, 128)
        verify("cutoff", 0 <= cutoff(v) <= 1)
        verify("cutoff", 0 <= 1 - cutoff(v) <= 3*max(Q(0), v)**3)
    for i, b in product(range(-8, 10), range(1, 17)):
        v = Q(b) * Q(16)**i
        u = weight(v)
        verify("weight", 2*u == cutoff(v) - cutoff(16*v) + weight(v/16))
        verify("weight", u > 0)
        if v >= 1:
            verify("weight", 2*weight(16*v) == u)
        if v <= Q(1, 32):
            verify("weight", 1 < u/v**3 < 10**4)
    # A single root above the threshold at both successive layers
    # disappears from their two counts, but not from the past filter.
    verify("weight", cutoff(Q(16)) == cutoff(Q(256)) == 0 < weight(Q(16)))
    for exponent in range(-7, 3):
        v = Q(7, 3) * Q(16)**exponent
        old, score = cutoff(v), cutoff(v)
        for n in range(1, 12):
            v *= 16
            raw = cutoff(v)
            previous = score
            score = (raw + previous)/2
            exact = sum(Q(1, 2**(l+1)) * (
                cutoff(v/Q(16)**(l+1)) - cutoff(v/Q(16)**l))
                        for l in range(n))
            verify("recursion", previous - score == exact)
            verify("recursion", score <= previous and raw <= old)
            old = raw
    # The two-sided geometric orbit loses one unit every step.
    for n in (4, 8, 12, 20):
        total = sum(weight(Q(16)**i) for i in range(-n, n+1))
        verify("recursion", 0 < 1 - total <= Q(2, 2**n))


def windows() -> None:
    # Open upper and closed lower endpoint of ZR10, including repeats.
    for k in range(6):
        r = Q(16)**k
        for e1, e2 in product((Q(1, 4), Q(1, 16), Q(1, 2)), repeat=2):
            vals = DENSITIES + [e1, e2/r, e2/r, 1/r, Q(1)]
            cocycle = sum(int(r*v < 1) - int(v < 1) for v in vals)
            verify("windows", cocycle == -sum(1/r <= v < 1 for v in vals))
            first = sum(int(v < e1) - int(v < 1) for v in vals)
            last = sum(int(r*v < e2) - int(r*v < 1) for v in vals)
            direct = sum(v < e1 for v in vals) - sum(r*v < e2 for v in vals)
            verify("windows", first - last - cocycle == direct)
            if e1 >= e2/r:
                verify("windows", direct == sum(e2/r <= v < e1 for v in vals))
            else:
                verify("windows", direct == -sum(e1 <= v < e2/r for v in vals))
    shapes = list(product((Q(1, 2), Q(1), Q(3, 2), Q(2)), repeat=3))
    scales = [v*y for v, y in map(shape, shapes)]
    a, b, e = Q(1, 8), Q(3, 4), Q(1, 5)
    lower, upper = a / max(scales), b / min(scales)
    lag, width = 0, 1
    while upper / 16**lag >= e / 2:
        lag += 1
    while 2*e / 16**width >= lower / 16**lag:
        width += 1
    vals = DENSITIES + [lower, upper, upper, e*16**lag, e*Q(16)**(lag-width)]
    for i in range(-7, 8):
        vv = [v*Q(16)**i for v in vals]
        start = sum(v < e * 16**lag for v in vv)
        end = sum(v < e * Q(16)**(lag-width) for v in vv)
        interior = sum(2*e*Q(16)**(lag-width) <= v < e*16**lag/2 for v in vv)
        verify("budget", start - end >= interior >= sum(lower <= v <= upper for v in vv))
        for scale in scales:
            verify("budget", sum(a <= scale*v <= b for v in vv) <= interior)
    for k, u, v in product(range(1, 9), range(12), range(1, 16)):
        v += u
        n = lambda i: 1 + (i*47 + i*i) % 103
        total = sum(n(i) - n(i+k) for i in range(u, v))
        verify("budget", total == sum(n(u+j)-n(v+j) for j in range(k)))
    for k in (1, 2, 3, 6, 12, 24):
        for d in range(-k, k+1):
            upper_bad = Q(1, 4**(k+d)) + Q(3*(1+4**(k+d)), 16**(2*k))
            if abs(d) <= k//2:
                verify("budget", upper_bad <= Q(1, 2**k) + Q(6, 2**(5*k)))


def annuli() -> None:
    # Distances and cluster sizes are checked with arbitrarily tight pairs.
    bounds = ((Q(1, 4), Q(1, 2)), (Q(2), Q(4)))
    for m, b in product((3, 8, 16, 64), (Q(1, 64), Q(1), Q(97))):
        candidates = [Q(16)**j * b * u for j in range(-2, 3)
                      for u in (Q(1, 4), Q(3, 8), Q(1, 2), Q(1), Q(1),
                                1 + Q(1, 2**m), Q(2), Q(3), Q(4))]
        thresholds = []
        for lo, hi in bounds:
            inside = sorted([b*lo, b*hi] + [nu for nu in candidates if b*lo < nu < b*hi])
            gap, center = max((v-u, (u+v)/2) for u, v in zip(inside, inside[1:]))
            thresholds.append(center)
            verify("annuli", gap >= (hi-lo)*b / (len(inside)-1))
            verify("annuli", min(abs(center-v) for v in candidates) >= gap/2)
        lower, upper = thresholds
        delta = min(abs(v-t) for t in thresholds for v in candidates) / b
        for j in range(1, 12):
            fraction = delta * Q(j, 24)
            for v in candidates:
                shifted = v - min(v/4, fraction*b)
                verify("annuli", (lower < shifted < upper) == (lower < v < upper))
                verify("annuli", all(abs(shifted-u) >= delta*b/2 for u in thresholds))
    for charts in range(1, 65):
        scale = (1+2*108**charts)**3
        n = 1 + scale.bit_length() // 4
        verify("annuli", scale < 2**(4*n))


def four_times() -> None:
    # Heat weights are rational. The three-term polynomial in s models
    # all additive terms killed by the same four-point difference.
    masses = {Q(1, 64): 1, Q(1, 3): 3, Q(1, 2): 2, Q(14, 15): 5, Q(1023, 1024): 4}
    expected = lambda l: sum(k * y**l * (1-y)**3 for y, k in masses.items())
    for l in range(1, 11):
        coeff = [(-1)**a * comb(3, a) for a in range(4)]
        for h in (Q(7), Q(10**4), Q(10**14)):
            s = range(l, l+4)
            values = {j: h + Q(7*j, 4) + Q(5*j*j, 11)
                      + sum(k * y**j for y, k in masses.items()) for j in s}
            difference = sum(a*values[j] for a, j in zip(coeff, s))
            verify("four-times", difference == expected(l) > 0)
            z = values[l] / values[l+1]
            leading = h * z**l * (1-z)**3
            error = sum(abs(a*(z**j-1)*(values[j]-h)) for a, j in zip(coeff, s))
            for root in (Q(1), Q(19, 17), Q(5, 2)):
                normalized = {j: values[j] / root**j for j in s}
                ratio = normalized[l] / normalized[l+1]
                verified = sum(a * ratio**j * normalized[j] for a, j in zip(coeff, s))
                verify("four-times", verified == sum(
                    a*z**j*values[j] for a, j in zip(coeff, s)))
                verify("four-times", abs(verified-difference-leading) <= error)
                if h >= 10**4:
                    verify("four-times", abs(verified-difference) * h < 10**5)
    # Exact Lagrange recovery from the first len(masses) moments.
    for node, count in masses.items():
        polynomial = [Q(1)]
        for other in masses:
            if node == other:
                continue
            extended = [Q(0)] * (len(polynomial)+1)
            for i, coefficient in enumerate(polynomial):
                extended[i] -= other*coefficient/(node-other)
                extended[i+1] += coefficient/(node-other)
            polynomial = extended
        mass = sum(q * expected(i+1) for i, q in enumerate(polynomial))
        verify("recovery", mass/(node*(1-node)**3) == count)
    for k, t in product(range(12), (Q(1, 7), Q(1), Q(6, 5))):
        time, side = 16**k*t, Q(1, 2**k)
        verify("recovery", time * side**4 == t)
    # The single statistic can genuinely diverge without the pressure
    # correction when h grows faster than a^(-3).
    for j in (2, 8, 32, 128):
        relative = Q(j, j+1)
        platform = j**4
        moments = [1 + platform * relative**s for s in range(1, 5)]
        raw = sum(a*u for a, u in zip((1, -3, 3, -1), moments))
        verify("reverse", raw == platform*relative*(1-relative)**3 >= Q(j, 6))


def separation() -> None:
    verify("threshold", Q(32, 41) < Q(25, 32))
    verify("threshold", min(Q(3, 4)*Q(7, 32)**3, Q(15, 16)**3/81) > Q(1, 128))
    for j in range(-100, 101):
        for t in (Q(1, 4), Q(1, 3), Q(1), Q(4), Q(7)):
            value = t * Q(2)**j
            k = 0
            while value > 4:
                k += 1
                value /= 16
            while value < Q(1, 4):
                k -= 1
                value *= 16
            verify("threshold", Q(1, 4) <= value <= 4)
            verify("threshold", value * Q(16)**k == t * Q(2)**j)
            y = exp(-float(value))
            verify("threshold", y * (1-y)**3 > Q(1, 128))
    # The first and second branches have the same target when used
    # on a pure plateau with a vanishing top exponent at fixed times.
    for top, size in product((Q(1), Q(1001, 1000)), (2, 17, 1000, 10**7)):
        for t in (1, 2, 4):
            raw = [top**(t*s) + size for s in range(1, 5)]
            moments = [v/top**(t*s) for s, v in enumerate(raw, 1)]
            d = Q(1) if log(float(moments[0])) <= t else moments[0]/moments[1]
            corrected = sum(a*d**s*u for s, (a, u) in
                            enumerate(zip((1, -3, 3, -1), moments), 1))
            verify("threshold", abs(corrected) < Q(1, 100000))


if __name__ == "__main__":
    document()
    primitive_and_corrections()
    poisson()
    backwards()
    crossing()
    heat()
    recursion()
    windows()
    annuli()
    four_times()
    separation()
    print("PASS", sum(COUNTS.values()), "checks")
    print("max scaled floating discrepancy", f"{MAX_ERROR:.3g}")
    for topic, count in sorted(COUNTS.items()):
        print(topic, count)

