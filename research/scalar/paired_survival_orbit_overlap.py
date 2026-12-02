"""Two-block orbit bounds for the paired Wilson survival recursion."""
from fractions import Fraction
from itertools import combinations, product
from math import log, log1p

import numpy as np

from scalar.mixed_odd_replica import arm, z2_wilson


PRECISION = 1 << 48


def translation_orbits(shift):
    seen = set()
    for first in range(len(shift)):
        if first in seen:
            continue
        orbit = []
        index = first
        while index not in seen:
            orbit.append(index)
            seen.add(index)
            index = int(shift[index])
        assert index == first
        yield orbit


def ceil_div(numerator, denominator):
    return -((-numerator) // denominator)


def orbit_bounds(kernel, shift):
    """Bracket every orbit-constant loss by two integer dyadic arrays."""
    assert kernel.dtype == object and np.all(kernel > 0)
    assert np.array_equal(kernel, kernel.T)
    twice = kernel @ kernel
    lower = np.full(kernel.shape, PRECISION // 2, dtype=np.int64)
    upper = lower.copy()
    pointwise = Fraction(1, 2)
    for orbit in translation_orbits(shift):
        for y, w in combinations(orbit, 2):
            a, b = kernel[:, y], kernel[:, w]
            harmonic = 2 * a * b * PRECISION
            denominator = twice[:, y] + twice[:, w]
            lo = (kernel @ (harmonic // (a + b))) // denominator
            hi = ceil_div(kernel @ ceil_div(harmonic, a + b), denominator)
            lower[:, orbit] = np.minimum(lower[:, orbit], np.asarray(lo, dtype=np.int64)[:, None])
            upper[:, orbit] = np.minimum(upper[:, orbit], np.asarray(hi, dtype=np.int64)[:, None])
            for left, right in zip(a, b):
                pointwise = min(pointwise, Fraction(2 * left * right, (left + right) ** 2))
    assert np.all(lower <= upper) and int((upper - lower).max()) <= 2
    assert Fraction(int(lower.min()), PRECISION) > pointwise
    return lower, upper, pointwise


def check_retention(transfer, shift, loss, width, mergers, remaining):
    """Integrate the original eight-label circle and its two-block envelope."""
    block = np.linalg.matrix_power(transfer, width)
    twice = block @ block
    loss_kernel = loss * twice
    envelope = twice - loss_kernel
    initial, signed = (matrix / 8 for matrix in arm(transfer, shift, 1))
    live = initial.copy()
    terminal = 1 + width * mergers
    half = terminal + remaining
    ordinary = np.linalg.matrix_power(transfer, half - 1) @ initial
    weight = np.sum(ordinary ** 2)
    least_mismatch = 0.5
    least_relative_loss = 1.
    for i in range(mergers):
        cut = 1 + (i + 1) * width
        propagated = block @ live
        signed = block @ signed
        deficit = (propagated - signed * signed / propagated) / 2
        np.testing.assert_array_less(loss_kernel @ live, block @ deficit + 1e-14)
        rest = np.linalg.matrix_power(transfer, 2 * (half - cut))
        old_weight = np.sum(propagated * (rest @ propagated))
        mismatch = np.sum(deficit * (rest @ propagated)) / old_weight
        average_bound = np.sum((loss_kernel @ live) * (rest @ live)) / old_weight
        assert mismatch >= average_bound - 1e-13
        assert average_bound >= float(loss.min()) - 1e-13
        live = propagated - deficit
        relative_loss = 1 - np.sum(live * (rest @ live)) / old_weight
        assert relative_loss >= 1.5 * mismatch - 1e-13
        least_mismatch = min(least_mismatch, mismatch)
        least_relative_loss = min(least_relative_loss, relative_loss)
    bound = np.linalg.matrix_power(envelope, mergers // 2) @ initial
    if mergers % 2:
        bound = block @ bound
    midpoint = np.linalg.matrix_power(transfer, remaining)
    actual = np.sum((midpoint @ live) ** 2) / weight
    upper = np.sum((midpoint @ bound) ** 2) / weight
    assert 0 < actual <= upper <= 1 + 1e-13
    return actual, upper, least_mismatch, least_relative_loss


def exact_small_check():
    """Check every elementary witness and mixtures with rational arithmetic."""
    kernel = np.array([[5, 2, 2], [2, 5, 2], [2, 2, 5]], dtype=object)
    twice = kernel @ kernel
    rate = np.empty_like(twice)
    for v in range(3):
        rows = []
        for y, w in combinations(range(3), 2):
            terms = [Fraction(2 * kernel[v, x] * kernel[x, y] * kernel[x, w],
                              kernel[x, y] + kernel[x, w]) for x in range(3)]
            rows.append(sum(terms) / (twice[v, y] + twice[v, w]))
        rate[v, :] = min(rows)
    tests = 0
    for raw in product(range(-2, 3), repeat=3):
        if sum(raw):
            continue
        signed = np.array(raw, dtype=object)
        for extra in product(range(3), repeat=3):
            live = abs(signed) + np.array(extra, dtype=object)
            if not np.any(live):
                continue
            c, d = kernel @ live, kernel @ signed
            discrepancy = np.array([Fraction(i * i - j * j, 2 * i) for i, j in zip(c, d)])
            assert np.all(kernel @ discrepancy >= (twice * rate) @ live)
            tests += 1
    return tests


def spin_cycle_check():
    """Compare the exact affinity with a direct sum over all input/output pairs."""
    theta = Fraction(4, 5)
    same, different = Fraction(4, 5), Fraction(1, 5)
    assert 4 * same * different == theta ** 2
    for length in range(2, 7):
        states = list(product((-1, 1), repeat=length))
        total = Fraction()
        for start in states:
            shifted = start[-1:] + start[:-1]
            for end in states:
                a = sum(x == z for x, z in zip(end, start))
                b = sum(x == z for x, z in zip(end, shifted))
                power = a + b
                # The square root is rational since sqrt(same/different)=2.
                total += different ** length * 2 ** power
        a, b = (1 + theta) / 2, (1 - theta) / 2
        assert total / len(states) == a ** length + b ** length
        assert (a ** length + b ** length) ** 2 <= (a * a + b * b) ** length


def strong_wilson_cut(side, target=Fraction(1, 1000)):
    """First cut certified by the thermal trace at beta=.001, b0=k=1."""
    q = Fraction(7, 20)
    assert 128 * Fraction(68, 25) / 999 < q
    # b>=2 makes both the heat-trace exponent and the displayed square decrease.
    assert 6 * q ** 8 < 1
    for j in range(side // 2 - 1):
        b = j + 2
        x = b * side ** 3 * q ** (8 * b)
        bound = 2 * 4 ** j * x
        if x <= 1 and bound <= target ** 2:
            return j
    raise ValueError("time circle ends before the requested certificate")


def strong_wilson_registration():
    """An explicit positive bare coupling for the four-dimensional comparison."""
    beta = Fraction(1, 10 ** 32)
    radius = Fraction(1, 4096)
    series_ratio = beta / radius
    tail = series_ratio ** 5 / (24 * radius ** 2 * (1 - series_ratio))
    assert tail < beta ** 4 / 2048
    assert 18 * beta < Fraction(1, 2)
    # Maximal single-site oscillation of the two-placement score is 8/V
    # on at most 6V edges. The Dobrushin resolvent norm is at most two.
    assert 2 * 2 ** 2 * 6 * 8 ** 2 == 3072
    return tail / (beta ** 4 / 1024)


def main():
    print("有理三态比较数", exact_small_check())
    spin_cycle_check()
    integers, shifts, _ = z2_wilson()
    transfer = np.asarray(integers, dtype=float)
    transfer /= np.linalg.eigvalsh(transfer)[-1]
    for k in (1, 2, 3):
        kernel = np.linalg.matrix_power(integers, k)
        lo, hi, pointwise = orbit_bounds(kernel, shifts[1, 0])
        print("整数规范格", k, "单片最小", float(pointwise), "中片积分最小区间",
              int(lo.min()) / PRECISION, int(hi.min()) / PRECISION)
        for mergers, remaining in ((5, 0), (8, 2)):
            result = check_retention(transfer, shifts, lo / PRECISION, k, mergers, remaining)
            print("合并次数与余步", mergers, remaining, "真实留存、乘积上界、最小失配、最小条件损失", *result)
    r, b0, k = .8, 1, 1
    for side in (16, 24, 32):
        volume = side ** 3
        log_bound = (log(4) + volume * log1p(r ** (side - 2 * k))
                     + volume / 2 * log1p(-r ** (2 * (b0 + 2 * k)) / 2))
        print("正圆平均线性失重的上界，十进对数", side, log_bound / log(10))
    for side in (16, 64, 256, 4096, 10 ** 6):
        j = strong_wilson_cut(side)
        print("四维强耦合首个保证条件损失至少74.925%的块序号", side, j + 1)
    print("显式四维配准实例首项的相对余量上界", float(strong_wilson_registration()))


if __name__ == "__main__":
    main()
