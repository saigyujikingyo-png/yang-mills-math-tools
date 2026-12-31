"""Finite controls for Test302, using only the Python standard library."""

from fractions import Fraction
from math import comb, exp, log, log1p, sqrt, tanh


def scalar_checks():
    # N=8**n static roots and 4**(n+k) * binom(n,k) roots at -k log 4.
    # At x=1 both groups have total weight N.
    reports = []
    for n in (16, 64, 256, 1024, 4096):
        count = 8**n
        weights = [comb(n, k) << (2 * n) for k in range(n + 1)]
        assert sum(weights) == count
        first = Fraction(sum(k * w for k, w in enumerate(weights)), 2 * count)
        second = Fraction(sum(k * k * w for k, w in enumerate(weights)), 2 * count)
        assert first == Fraction(n, 4)
        assert (3 * n + 1 + 2 * first) == Fraction(7, 6) * 3 * n + 1
        assert 4 * (second - first * first) == Fraction((3 * n) ** 2, 36) + Fraction(n, 2)
        selected = 0
        for k in range(9 * n // 16, 10 * n // 16 + 1):
            copies = weights[k] << (2 * k)
            assert copies == 4 ** (n + k) * comb(n, k)
            if copies >= (1 << (4 * n + n // 16)):
                selected += 1
        if n >= 256:
            assert selected >= n // 16
        # For k just beyond the mean the original probability is polynomial.
        k = n // 2 + int(sqrt(n)) // 2
        assert 2 * count <= n * n * weights[k]
        if n >= 256:
            assert weights[k] << (2 * k) > (1 << (4 * n + int(sqrt(n)) // 2))
        reports.append((n, selected))
    return reports


def tilted_variance(n, s):
    t = 2 * s / (3 * n)
    b = 1 / (1 + exp(-t))
    active = 1 / (1 + exp(-n * (log1p(exp(t)) - log(2))))
    center = 2 * b / 3
    return active * (4 * b * (1 - b) / (9 * n) + (1 - active) * center**2)


def log_window(n, k, s):
    t = 2 * s / (3 * n)
    head = n * (log1p(exp(t)) - log(2))
    return log(comb(n, k)) - n * log(2) + k * t - log1p(exp(head))


def tilt_checks():
    cases = 0
    worst = 0.0
    for n in (64, 256, 1024):
        for s in (sqrt(n), 2 * sqrt(n), n / 4, n / 3):
            variance = tilted_variance(n, s)
            assert variance >= 0.04 / n
            for k in (n // 4, n // 2, 9 * n // 16, 5 * n // 8):
                h = 0.025
                deriv = (log_window(n, k, s - h) + log_window(n, k, s + h)
                         - 2 * log_window(n, k, s)) / (h * h)
                worst = max(worst, abs(deriv + variance))
                cases += 1
    assert worst < 2e-7
    return cases, worst


def collision_checks():
    # At zero the energy gap is eps and the off-diagonal slope is one.
    # The divided difference is exact even when the second weight is tiny.
    cases = 0
    for gap_power in (0.25, 0.5, 1.0, 1.5, 2.0):
        last = 0.0
        for level in range(2, 17):
            t = 2**level
            eps = t ** (-gap_power)
            w = 1 / (1 + exp(-t * eps))
            integral_times_t = tanh(t * eps / 2) / eps
            assert integral_times_t >= t * w / (1 + t * eps)
            assert integral_times_t > last
            last = integral_times_t
            cases += 1
    return cases


if __name__ == "__main__":
    print("scalar pairs (n, count of selected windows):", scalar_checks())
    print("tilt (cases, largest second difference error):", tilt_checks())
    print("two-level divided differences:", collision_checks())
