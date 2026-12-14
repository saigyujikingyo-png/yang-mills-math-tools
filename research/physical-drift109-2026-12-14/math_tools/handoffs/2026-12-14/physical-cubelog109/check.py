"""Finite checks for L1--L10 and the four-axis peak. Standard library only."""

from fractions import Fraction
import math

ELL = math.log(2.0)
D_INF = math.log(25.0 / 9)
Y_INF = math.log(16.0 / 3)


def merged_runs(marked):
    blocks = []
    for index in sorted(marked):
        if blocks and index - blocks[-1][1] <= 3:
            blocks[-1] = (blocks[-1][0], index)
        else:
            blocks.append((index, index))
    return blocks


def check_cover():
    # Independently enumerate every set of marks containing 0,1,2.
    count = 0
    for n in range(1, 19):
        for mask in range(1 << max(0, n - 3)):
            marked = set(range(min(3, n)))
            marked.update(i for i in range(3, n) if (mask >> (i - 3)) & 1)
            runs = merged_runs(marked)
            skipped = set()
            backward = set()
            anchors = set()
            remainder = set()
            for j, (k, end) in enumerate(runs):
                stop = min(end + 3, n)
                hole = set(range(k, stop))
                assert not hole & skipped
                skipped.update(hole)
                lim = n if j + 1 == len(runs) else runs[j + 1][0]
                forward = set(range(stop, lim))
                remainder.update(forward)
                extension = set(range(stop, min(lim + 1, n)))
                if lim < n:
                    assert lim - 1 in extension and lim in extension
                    assert lim - 3 not in marked
                    assert not anchors & {lim - 1, lim}
                    anchors.update((lim - 1, lim))
                assert not backward & extension
                assert all(i >= 3 and i - 2 not in marked for i in extension)
                backward.update(extension)
                if j + 1 == len(runs):
                    last_zone = set(range(max(0, k - 1), stop))
                    assert len(last_zone) <= 6 * len(marked)
                    if k:
                        assert {k - 1, k} <= last_zone
            assert not skipped & remainder
            assert marked <= skipped
            assert skipped | remainder == set(range(n))
            assert len(skipped) <= 5 * len(marked)
            assert remainder <= backward
            count += 1
    return count


def check_contraction():
    trials = 0
    for b in range(75):
        for h in range(25):
            for d in (0, 1, 4, 15):
                C1 = 2
                reserve = 2 * C1
                old = max(0, b - reserve - h)
                new_h = C1 * d + Fraction(h, 2)
                good = C1 * (1 + d) + Fraction(b, 2)
                fresh = max(0, good - reserve - new_h)
                assert fresh <= Fraction(old, 2)
                if fresh > 1:
                    assert (1 + old) >= Fraction(3, 2) * (1 + fresh)
                bad = max(0, 16**3 * b - reserve - new_h)
                assert 1 + bad <= (1 + 16**3 * reserve) * (1 + h) * (1 + old)
                trials += 1
    return trials


def exact_peak():
    for h in (1, 13, 10**5):
        for r in (Fraction(1, 1000), Fraction(1, 3), 1, 4, h, h**2):
            u, v, w = h + 4 * r, h + 3 * r**2, h + 3 * r**3
            assert u * w - v * v == h * r * (3 * (r - 1)**2 + 1) + 3 * r**4
    assert 3 * Fraction(1, 2) * Fraction(1, 4) == Fraction(3, 8)
    area = 3 * (Fraction(1, 4) - Fraction(1, 2) * Fraction(1, 6)**2)
    assert Fraction(3, 32) * area == Fraction(17, 256)
    assert D_INF > Y_INF / 2


def logadd(a, b):
    return max(a, b) + math.log1p(math.exp(-abs(a - b)))


def readings(f, length):
    # Normalized logarithms of the three leading heat sums.  To keep the
    # small difference, form its two positive summands before taking logs.
    a = logadd(length, math.log(4.0) + f)
    b = logadd(length, math.log(3.0) + 2 * f)
    if f < 0:
        log_poly = math.log1p(3 * math.expm1(f)**2)
    else:
        log_poly = 2 * f + math.log(3 * math.expm1(-f)**2 + math.exp(-2 * f))
    delta = logadd(length + f + log_poly, math.log(3.0) + 4 * f)
    logq = 2 * a + delta - 3 * b
    return 2 * a - b, logadd(0.0, logq), logq


def abscissa(f, pressure):
    # u2 = exp(2 z), and -dz/df = 1 / (2 A u2 (2 u2 - 1)).
    u2 = (1 + math.sqrt(1 - 4 * f / pressure)) / 2
    return u2, 1 / (2 * pressure * u2 * (2 * u2 - 1))


def integrate(pressure, length):
    # Integrate by the exact inverse of f, retaining O(1) shoulders.
    lo, hi = -45.0, length + 45
    width = (hi - lo) / 65536
    total, weighted = 0.0, 0.0
    for j in range(65536):
        f = lo + (j + 0.5) * width
        u2, jac = abscissa(f, pressure)
        y, d, _ = readings(f, length)
        total += width * jac * d
        if d >= y / 2:
            old = pressure * (u2 / 4 - u2 * u2 / 16)
            weighted += width * jac * old * d
    # To the left of this region both readings have exponentially small
    # errors from their limiting constants. The right tail costs O(exp(-45)).
    u2, _ = abscissa(hi, pressure)
    left = 2**(-0.5)
    total += D_INF * math.log(u2 / left) / 2
    weighted += D_INF * pressure * ((u2 - left) / 8 - (u2**2 - left**2) / 64)
    return total, weighted


def moment_offset(pressure, length, p):
    # Integrate the peak after subtracting the analytic exponential scale.
    z = 0.0
    for j in range(-2000, 2000):
        f = 0.5 * length + (j + 0.5) / 20
        _, jac = abscissa(f, pressure)
        _, _, logq = readings(f, length)
        z += jac * math.exp(p * (logq - 1.5 * length)) / 20
    return math.log(pressure * z / ELL)


def check_peak():
    data = []
    constant = ELL * D_INF / 4
    for k in (16, 20, 24):
        pressure = float(2**k)
        length = pressure ** (2 / 3)
        total, weighted = integrate(pressure, length)
        coeff = (total - constant) * pressure / length**2
        w_coeff = weighted / length**2
        offset = tuple(moment_offset(pressure, length, p) for p in (0.5, 1.0, 2.0))
        print(f"power={k:2d}  D={coeff:.7f}  marked={w_coeff:.7f}  "
              f"moment offsets={tuple(round(x, 5) for x in offset)}")
        data.append((coeff, w_coeff, offset))
    assert abs(data[-1][0] - 3 / 8) < 0.004
    assert abs(data[-1][1] - 17 / 256) < 0.001
    for p in range(3):
        assert abs(data[-1][2][p] - data[0][2][p]) < 0.06
    total, _ = integrate(2**24, 2**12)
    assert abs(total - constant - 3 / 8) < 0.001
    print(f"bounded block  D={total:.7f}  prediction={constant + 3/8:.7f}")


def check_common_center():
    # The same physical density must be removed on all scales.
    # The examples allow a rank far above every power of the segment length.
    trials = 0
    for power in (5, 13, 77, 331):
        H = 10**power
        ranks = [H + (5 * j + 3) % 11 for j in range(24)]
        centers = [Fraction(0) for _ in ranks]
        centers[-1] = Fraction(-5, 13)
        for j in reversed(range(len(ranks) - 1)):
            centers[j] = centers[j + 1] / 16 + Fraction((7 * j) % 5 - 2, ranks[j])
        homogeneous = [centers[-1] / 16**(len(ranks) - 1 - j)
                       for j in range(len(ranks))]
        for j in range(len(ranks) - 1):
            assert homogeneous[j + 1] == 16 * homogeneous[j]
            assert abs(ranks[j] * (centers[j] - centers[j + 1] / 16)) <= 2
            assert abs(ranks[j] * (centers[j] - homogeneous[j])) <= 3
            trials += 1
        assert abs(ranks[-1] * centers[-1]) > Fraction(H, 4)
    return trials


def check_window_constants():
    # Keep positive margins in the finite-window growth argument.
    eps = Fraction(1, 1000)
    rho = Fraction(19, 20)
    growth = 2 * rho**3
    assert growth == Fraction(6859, 4000)
    assert growth > math.exp(0.5)
    assert math.log(float(growth)) / 6 > eps
    assert 1 / 5 - 2 * float(eps) / math.log(16) > 1 / 6
    assert ELL / 6 > 2 * float(eps) / 5
    assert (Fraction(1, 3) - Fraction(1, 4)) / (1 - Fraction(1, 4)) == Fraction(1, 9)
    assert -Fraction(97, 200) + Fraction(11, 2048) < -rho / 2
    for i in range(80):
        for j in range(80):
            # O3 logarithmic contraction follows by weighted AM-GM,
            # checked here before taking any logarithms.
            a, b = 7 * i, 3 * j
            assert (1 + a * b**8)**9 <= (1 + a**9) * (1 + b**9)**8
    return 6400


if __name__ == "__main__":
    print("block covers", check_cover())
    print("pressure contractions", check_contraction())
    print("common physical density", check_common_center())
    print("window constants and interpolation", check_window_constants())
    exact_peak()
    check_peak()
    print("all finite checks passed")
