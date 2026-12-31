"""L369 finite algebra checks. Run python3 -IB check.py in this directory."""
from cmath import exp, sinh
from collections import Counter
from fractions import Fraction as F
from math import comb, pi, sin
from random import Random

rng = Random(369)
checks = Counter()


def verify(tag, predicate):
    if not predicate:
        raise AssertionError(tag)
    checks[tag] += 1


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def tilted(a):
    return a[0] + a[1], a[1] - a[0]


def axial(a):
    return (a[0] - a[1]) / 2, (a[0] + a[1]) / 2


for j in range(1, 65):
    for n in range(1, 33):
        y, s = F(j, 13), F(2 * j * n, 13)
        a, b = (y, -y), (0, s)
        c, d = tilted(a), tilted(b)
        verify("tilted_periods", c == (0, -2 * y) and d == (s, s))
        verify("same_area", det(c, d) == 2 * det(a, b) == 2 * y * s)
        v, q = 2 * y, 4 * y * n
        u, w = axial((v, v)), axial((0, q))
        verify("reverse_cut", u == (0, v) and w == (-q / 2, q / 2))
        verify("integer_seam", w[1] - n * u[1] == 0 and det(u, w) == q * v / 2)

for n in range(2, 81):
    s = F(13 * n + 1, 7)
    for k in range(-8, 9):
        z = F(k, 32)
        v = s / (n + z)
        y = v / 2
        verify("winding", s / (2 * y) == n + z)
        verify("width", abs(v - s / n) <= 2 * s * abs(z) / n**2)

# Exact recurrence as polynomials in r, with f = r^2(1-r)^2.
c = {(0, 0): 1}
for n in range(1, 81):
    new = Counter()
    for (a, b), weight in c.items():
        if a == 3:
            new[0, b + 1] += weight
            new[3, b] += 2 * weight
            new[2, b] -= weight
        else:
            new[a + 1, b] += weight
    c = new
    coeff = Counter()
    for (a, b), weight in c.items():
        for j in range(2 * b + 1):
            coeff[a + 2 * b + j] += weight * (-1) ** j * comb(2 * b, j)
    verify("formal_identity", {i: v for i, v in coeff.items() if v} == {n: 1})
    verify("cost", sum(abs(v) for v in c.values()) <= 4**n)
    verify("platform", c[0, 0] == 0 and sum(c[a, 0] for a in range(1, 4)) == 1)

# Compare the z coefficients of -D_w / D with mixed spectral sums.
for a in range(4):
    for rep in range(12):
        r = [F(rng.randrange(1, 15), 8) for _ in range(6)] + [F(1)] * (rep + 1)
        f = [t**2 * (1 - t) ** 2 for t in r]
        det0 = [F(1)] + [F(0)] * 9
        neg_deriv = [F(0)] * 10
        for t, h in zip(r, f):
            for j in range(9, -1, -1):
                neg_deriv[j] += det0[j] * h * t**a
                if j:
                    neg_deriv[j] -= h * neg_deriv[j - 1]
                    det0[j] -= h * det0[j - 1]
        series = []
        for j in range(10):
            value = neg_deriv[j] - sum(det0[k] * series[j - k] for k in range(1, j + 1))
            series.append(value)
            verify("mixed_series", value == sum(t**a * h ** (j + 1) for t, h in zip(r, f)))
        for m in range(1, 5):
            for q in range(m + 1):
                b = sum((-1) ** k * comb(2 * m, k)
                        * (sum(t ** (2 * m + a * q + k) for t in r) - 17)
                        for k in range(2 * m + 1))
                verify("mixed_powers", b == sum(h**m * t ** (a * q) for t, h in zip(r, f)))

# Fourier dominance for autocorrelations. A finite positive trigonometric
# polynomial is obtained from |sum c_j exp(2 pi i j theta)|^2.
for rep in range(80):
    data = [rng.randrange(6) for _ in range(27)]
    zero = sum(x * x for x in data)
    delta = F(rng.randrange(1, 9), 32)
    avg = zero
    for b in range(1, len(data)):
        wb = sum(v * w for v, w in zip(data, data[b:]))
        verify("coefficient", 0 <= wb <= zero)
        angle = pi * b * float(delta)
        avg += 2 * wb * (sin(angle) / angle) ** 2
    verify("triangle_float", avg >= zero - 1e-11)

# Verify the one-step convolution factor in (L369.13) over complex points.
# Use finite doubles only in a bounded domain to avoid overflow.
for s in (4, 9, 17, 39, 91):
    for h in (1 / s, 0.25):
        for k in (0, 1, s, s**2, 4 * s**3, -8 * s**3):
            for sign in (-1, 1):
                p = sign * s / 5 - 2j * pi * k / s
                z = p * h / s
                g = sinh(z) / z
                via_ends = (exp(z) - exp(-z)) / (2 * z)
                verify("uniform_float", abs(g - via_ends) <= 1e-10 * max(1, abs(g)))
                fac = min(1, s**2 / (2 * pi * h * abs(k))) if k else 1
                verify("tail_float", abs(g) <= exp(abs(z.real)).real * fac * (1 + 1e-11))
                if abs(k) >= 4 * s**3 and h == 1 / s:
                    verify("cutoff_float", fac <= 1 / (4 * pi))

for m in range(2, 27):
    for M in range(1, 9):
        c1 = 2
        x = F(1, 24 * m * (M + c1 + 6))
        q = F(1, m)
        a_half = F(17, 16 * m)
        lower = (a_half - q / 2) / (8 * x) + q * x
        verify("p3", lower >= F(1, 24 * m * x) + q * x)
        verify("deletion", lower > M + c1 + 5 > (1 - x) * (M + 1) + c1)

for key, value in sorted(checks.items()):
    print(f"{key} {value}")
print("TOTAL", sum(checks.values()), "PASS")
