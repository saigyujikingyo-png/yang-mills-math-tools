"""Time sums for connected SU(2) plaquettes at zero spatial Wilson coupling."""

from fractions import Fraction
from math import ceil, floor, log

from scipy.special import ive

from columns.certificate import bessel


def ratios(beta_t):
    if beta_t <= 0:
        raise ValueError("The temporal coupling must be positive.")
    return ive(2, beta_t) / ive(1, beta_t), ive(3, beta_t) / ive(1, beta_t)


def interval_overlap(first, second):
    left1, right1 = sorted(first)
    left2, right2 = sorted(second)
    return max(0, min(right1, right2) - max(left1, left2))


def shared_variance(fundamental, adjoint, length):
    return (1 + 3 * adjoint**length) / 4 - fundamental**(2 * length)


def adjacent_cumulant(fundamental, adjoint, first, second):
    """Four plaquettes, paired by face. The two distinct faces share one edge."""
    overlap = interval_overlap(first, second)
    if overlap == 0:
        return 0.0
    duration = abs(first[1] - first[0]) + abs(second[1] - second[0])
    return fundamental**(4 * duration - 2 * overlap) * shared_variance(
        fundamental, adjoint, overlap
    ) / 16


def fourth(fundamental, adjoint, d, s, t):
    if d < 0:
        raise ValueError("Time separation must be nonnegative.")
    w0, w1, w2, w3 = sorted((0, d, s, t))
    outer = w1 - w0 + w3 - w2
    middle = w2 - w1
    a, c = fundamental**4, adjoint**4
    same = a**outer * (c**middle - 2 * a**(2 * middle)) / 16
    return same, adjacent_cumulant(fundamental, adjoint, (0, d), (s, t))


def finite_window(beta_t, d, left, right, *, projected=False):
    """Second derivative of log C(d), with insertions on the integer interval."""
    if not left <= 0 <= d <= right:
        raise ValueError("Both probes must be in the window, with d >= 0.")
    A, B = ratios(beta_t)
    a, h, x = A**4, (B / A)**4, A**2
    total = 0.0
    for s in range(left, right + 1):
        for t in range(s, right + 1):
            w0, w1, w2, w3 = sorted((0, d, s, t))
            middle = w2 - w1
            same = a**(w3 - w0 - d) * (h**middle - 2 * a**middle) / 4
            overlap = interval_overlap((0, d), (s, t))
            adjacent = 3 * a**(t - s - overlap) * x**overlap * shared_variance(A, B, overlap)
            total += (1 if s == t else 2) * (same + adjacent)
    if projected:
        for s in range(left, right + 1):
            for t in range(left, right + 1):
                overlap = interval_overlap((0, s), (d, t))
                if overlap:
                    exterior = abs(s) + abs(d - t) - d - overlap
                    total += 6 * a**exterior * x**overlap * shared_variance(A, B, overlap)
    return total


def geom(z):
    return z / (1 - z)


def bulk_log_curvature(beta_t, d, *, projected=False):
    """Infinite-window limit of the finite-volume derivatives, at fixed d."""
    if d < 0:
        raise ValueError("Time separation must be nonnegative.")
    A, B = ratios(beta_t)
    x, y, a, c, h = A**2, A**2 * B, A**4, B**4, (B / A)**4
    H = [0.25 * h**j + 0.75 * x**j + 2.25 * y**j - 3.5 * a**j for j in range(d + 1)]
    inside = (d + 1) * H[0] + 2 * sum((d + 1 - j) * H[j] for j in range(1, d + 1))
    outside_one_side = 0.5 * (1 + a) / (1 - a) * (geom(c) - 2 * geom(a**2))
    u = geom(a)
    local = inside + outside_one_side + 4 * u * sum(H) + 2 * u**2 * H[d]
    if not projected:
        return local

    J = [6 * x**j * shared_variance(A, B, j) for j in range(d + 1)]
    crossing = sum((d + 1 - j) * J[j] for j in range(1, d + 1))
    tails = 1.5 * geom(a * x) + 4.5 * geom(a * y) - 6 * geom(a**2)
    return local + crossing + 2 * u * sum(J) + u**2 * J[d] + 2 * (1 + 2 * u) * tails


def slope_enclosure(beta_t, *, projected=False):
    """Rational interval for the long-time slope of the second log derivative."""
    t = Fraction(beta_t)
    i1, i2, i3 = [bessel(n, t) for n in (1, 2, 3)]

    def quotient(numerator, denominator):
        return numerator[0] / denominator[1], numerator[1] / denominator[0]

    A, B, B_over_A = quotient(i2, i1), quotient(i3, i1), quotient(i3, i2)
    def endpoint(pos, neg):
        h, x, y = B_over_A[pos]**4, A[pos]**2, A[pos]**2 * B[pos]
        a = A[neg]**4
        common = (geom(h) / 2) - Fraction(1, 4)
        if projected:
            return common + 3 * geom(x) + 9 * geom(y) - 13 * geom(a)
        return common + Fraction(3, 2) * geom(x) + Fraction(9, 2) * geom(y) - 7 * geom(a)

    return endpoint(0, 1), endpoint(1, 0)


if __name__ == "__main__":
    print("beta_t,electric_rate,local_susceptibility,channel,S_lower_x1e12,S_upper_x1e12")
    for beta_t in map(Fraction, ("0.25", "1", "2.6", "12", "64")):
        beta = float(beta_t)
        A, _ = ratios(beta)
        a = A**4
        for projected in (False, True):
            lo, hi = slope_enclosure(beta_t, projected=projected)
            label = "cubic_scalar" if projected else "local"
            print(f"{beta_t},{-log(a):.10g},{(1+a)/(4*(1-a)):.10g},{label},"
                  f"{floor(lo*10**12)},{ceil(hi*10**12)}")
