"""Rational enclosures for the threshold susceptibility and local stress controls."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        other = interval(other)
        products = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo > 0
        return self * Interval(1 / other.hi, 1 / other.lo)


def interval(x):
    return x if isinstance(x, Interval) else Interval(F(x), F(x))


def inside(x, lower, upper):
    x = interval(x)
    assert F(lower) < x.lo <= x.hi < F(upper), (float(x.lo), float(x.hi), lower, upper)


@lru_cache(None)
def log_unit(x):
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    partial = 2 * sum(t**k / k for k in range(1, 90, 2))
    tail = 2 * t**91 / (91 * (1 - t*t))
    return Interval(partial, partial + tail)


def logarithm(x):
    x = F(x)
    if x < 1:
        return -logarithm(1 / x)
    power = 0
    while x > 2:
        x /= 2
        power += 1
    return log_unit(x) + power * log_unit(F(2))


def euler_constant():
    # DLMF 5.11.2 and 5.11(ii) give a same-sign first-omitted-term bound.
    n = 512
    harmonic = sum(F(1, k) for k in range(1, n + 1))
    lower = harmonic - logarithm(n) - F(1, 2*n) + F(1, 12*n**2) - F(1, 120*n**4)
    return lower + Interval(F(0), F(1, 252*n**6))


GAMMA = euler_constant()


@lru_cache(None)
def bessel01(x):
    """K0 and -K0' from the convergent DLMF 10.31.2 series."""
    x = F(x)
    assert 0 < x <= 12
    v = x*x/4
    term, harmonic = F(1), F(0)
    sums = [F(0) for _ in range(4)]
    order = 56
    for j in range(order + 1):
        for i, factor in enumerate((1, j, harmonic, j * harmonic)):
            sums[i] += factor * term
        term *= v / (j + 1)**2
        harmonic += F(1, j + 1)
    # All four omitted tails are bounded by sum j^2 term_j. The consecutive
    # ratio of this majorant is v/j^2 < 1/2 from j = order+1 on.
    assert 2*v < (order + 1)**2
    tail = 2 * (order + 1)**2 * term
    i0, di0, h0, dh0 = [Interval(s, s + tail) for s in sums]
    offset = logarithm(x/2) + GAMMA
    k0 = h0 - offset * i0
    k1 = (i0 + 2 * (offset * di0 - dh0)) / x
    assert k0.lo > 0 and k1.lo > 0
    return k0, k1


def shell_ratio(mass, t, later):
    return F(t, later) * bessel01(mass * later)[1] / bessel01(mass * t)[1]


def trace_pairs():
    root_lo, root_hi = F("6.44940488"), F("6.44940489")
    for z, below in [(root_lo, True), (root_hi, False)]:
        k0, k1 = bessel01(z)
        signed = z * k0 - 6 * k1
        assert signed.hi < 0 if below else signed.lo > 0
    print("z_8 in (6.44940488, 6.44940489)")
    # x intervals are certified in ../orbit45/check.py. Monotonicity allows
    # the unfavorable endpoint for each side of the sign transition.
    for lo, hi, n, gate, gain, span in [
        (".15437", ".15438", 42, ".827", ".00214", ("41.776", "41.780")),
        (".22790", ".22791", 28, ".7545", ".00118", ("28.298", "28.300")),
        (".11429", ".11430", 56, ".8679", ".000119", ("56.425", "56.431")),
    ]:
        mass_lo, mass_hi = F(lo), F(hi)
        inside(Interval(root_lo/mass_hi, root_hi/mass_lo), *span)
        uv = F(n, n+1)**8
        threshold = shell_ratio(mass_lo, n, n+1)
        assert threshold.hi < F(gate) < uv
        assert (uv - threshold).lo > F(gain)
        assert F(n-1, n)**8 < shell_ratio(mass_hi, n-1, n).lo
        print(f"{n}h to {n+1}h: UV ratio {float(uv):.9f}, shell upper {float(threshold.hi):.9f}")


def improved_scalar(z):
    """Massive to massless diagonal-shear correlator ratio at z=M t."""
    z = F(z)
    k0, k1 = bessel01(z)
    k2 = k0 + F(2)/z * k1
    k3 = k1 + F(4)/z * k2
    return z**4 * (4*k2*k2 + k1*k3) / 24


def physical_controls():
    k0, k1 = bessel01(F(5))
    inside(1 + k0/k1, "1.9125960", "1.9125962")
    start, mass = 5, F(1, 2)
    reference = improved_scalar(mass*start)
    for t, upper_bounds, heavy_bounds, mixed_bounds in [
        (10, (".00230538", ".00230539"), (".00011597", ".00011598"), (".00225758", ".00225760")),
        (12, (".00023598", ".00023600"), (".00000564", ".00000566"), (".00051576", ".00051578")),
    ]:
        threshold = shell_ratio(F(1), start, t)
        factor = improved_scalar(mass*t)
        power = F(start, t)**8
        heavy = power * factor / reference
        mixed = power * (1 + 6*factor) / (1 + 6*reference)
        for value, bounds in [(threshold, upper_bounds), (heavy, heavy_bounds), (mixed, mixed_bounds)]:
            inside(value, *bounds)
        assert heavy.hi < threshold.lo
        assert mixed.hi < threshold.lo if t == 10 else mixed.lo > threshold.hi
        print(f"t={t}: one-shell upper {float(threshold.hi):.9g}, gapped {float(heavy.hi):.9g}, "
              f"gapless {float(mixed.hi):.9g}")


if __name__ == "__main__":
    trace_pairs()
    physical_controls()
