"""Outward interval checks for real cooling and the successive integer Wilson cubes."""

from decimal import Decimal, getcontext
from fractions import Fraction
import json
from pathlib import Path


getcontext().prec = 50


class Interval:
    """Decimal operations enlarged by one representable number on each side."""

    def __init__(self, low, high=None):
        self.low = Decimal(low)
        self.high = self.low if high is None else Decimal(high)

    @staticmethod
    def outer(low, high):
        return Interval(low.next_minus(), high.next_plus())

    @staticmethod
    def of(value):
        return value if isinstance(value, Interval) else Interval(value)

    def __add__(self, other):
        other = self.of(other)
        return self.outer(self.low + other.low, self.high + other.high)

    __radd__ = __add__

    def __neg__(self):
        return Interval(self.high.copy_negate(), self.low.copy_negate())

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return self.of(other) + (-self)

    def __mul__(self, other):
        other = self.of(other)
        values = [a * b for a in (self.low, self.high) for b in (other.low, other.high)]
        return self.outer(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.of(other)
        assert other.low > 0
        recip = self.outer(Decimal(1) / other.high, Decimal(1) / other.low)
        return self * recip

    def __rtruediv__(self, other):
        return self.of(other) / self

    def ln(self):
        assert self.low > 0
        return self.outer(self.low.ln(), self.high.ln())

    def exp(self):
        return self.outer(self.low.exp(), self.high.exp())

    def sqrt(self):
        assert self.low > 0
        return self.outer(self.low.sqrt(), self.high.sqrt())

    def power(self, exponent):
        return (self.ln() * exponent).exp()


def purity(r):
    return (1 + r * r) / ((1 + r) * (1 + r))


def odds(p):
    s = (2 * p - 1).sqrt()
    return (1 - s) / (1 + s)


def cost(r):
    return ((1 + r) / (1 - r)) * ((1 + r * r) * (1 + r).ln() / r - r * r.ln())


def threshold():
    lo, hi = Interval(".03064221046"), Interval(".03064221048")
    assert (-lo.ln() - 3*cost(lo)).low > 0
    assert (-hi.ln() - 3*cost(hi)).high < 0
    return Interval(purity(hi).low, purity(lo).high)


def spatial(r, b):
    s = 2 * b
    log_moment = (1 + r.power(s)).ln() - s * (1 + r).ln()
    return odds(log_moment.exp())


def advance(upper, n):
    b = Interval(n + 1) / n
    r = Interval(upper)
    for _ in range(3):
        # The map is increasing, and each input needs just the upper endpoint.
        r = Interval(spatial(r, b).high)
    return r.power(b).high


def integer_certificate(start, p, end):
    upper = odds(p).high
    for n in range(start, end):
        upper = advance(upper, n)
    r = Interval(upper)
    rho = r * (Interval(4) / end).exp()
    c = 3 * cost(rho)
    assert rho.high < Decimal("0.125") and c.high < 4
    x = -r.ln()
    seed_mass = (x - c * (1 + Interval(1)/end)) * start / end
    assert seed_mass.low > 0
    return r, seed_mass


def sampled_cooling():
    path = Path(__file__).parent / "mixed_paired_expansion_data" / "sewn.json"
    data = json.loads(path.read_text(), parse_float=Decimal)
    low, high = map(Interval, data["physical_purity_interval"])
    return purity(odds(high).sqrt()), purity(odds(low).power(Interval("1.5")))


def check_spectral_examples():
    # Independent integer weights. Fraction powers 3/2 and 5/2 become exact
    # rationals when all unnormalized probabilities are squared integers.
    for source in ((10, 4), (15, 6, 5, 2), (39, 14, 13, 7, 2, 1)):
        for k in (3, 5, 7):
            p = Fraction(sum(i**4 for i in source), sum(i**2 for i in source)**2)
            p_new = Fraction(sum(i**(2*k) for i in source), sum(i**k for i in source)**2)
            p_box = Interval(p.numerator) / p.denominator
            p_new_box = Interval(p_new.numerator) / p_new.denominator
            rhs = purity(odds(p_box).power(Interval(k) / 2))
            if len(source) == 2:
                assert rhs.low <= p_new_box.high and p_new_box.low <= rhs.high
            else:
                assert rhs.high < p_new_box.low


def show(value):
    return f"[{value.low:.14g}, {value.high:.14g}]"


if __name__ == "__main__":
    check_spectral_examples()
    print("limiting threshold", show(threshold()))
    tests = [(3, ".95127", 256), (6, ".94636", 256), (12, ".94418", 256),
             (3, ".96", 128), (6, ".95", 256)]
    for n, seed, end in tests:
        _, bound = integer_certificate(n, Interval(seed), end)
        print(f"n0={n}, p>={seed}, terminal n={end}: m*a*n0 > {bound.low:.12g}")
    actual = purity(Interval(1) / 6000)
    assert (1 - Interval(5184)/2**24).low >= actual.high
    _, bound = integer_certificate(6, actual, 24)
    print(f"small beta SU(2), n0=6: m*a*n0 > {bound.low:.12g}")
    before, after = sampled_cooling()
    print("p(3) working upper", show(before), "p(9) working lower", show(after))
