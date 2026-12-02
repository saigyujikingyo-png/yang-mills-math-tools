"""Rational enclosures from the full four-dimensional SU(2) tube estimate."""

from decimal import Decimal, localcontext
from fractions import Fraction


def tube_cost(beta, steps, volume):
    """Return rigorous bounds on -log Z_shift/Z for any nonzero spatial shift."""
    assert 0 < beta <= Fraction(1, 10) and steps >= 3
    exponent = 4 * steps
    x = exponent * (beta / 2) ** 2
    assert x < 1
    root = (beta / 4) ** exponent
    # I_1 >= beta/2. For j>=1, I_{j+1}/I_1 <= exp((beta/2)^2)(beta/4)^j.
    # The j=1 term is bounded from below by exp(-(beta/2)^2)*beta/4.
    lowest = 3 * volume * root * (1 - x)
    highest = 3 * volume * root / ((1 - x) * (1 - root))
    # 128 e (e^beta-1) < 512 beta throughout the stated range.
    assert 512 * beta < 1
    remainder = Fraction(steps * volume, 4) * (512 * beta) ** (exponent + 1)
    return max(Fraction(0), lowest - remainder), highest + remainder


def small_volume_ratio(beta, steps, volume):
    lo, hi = tube_cost(beta, steps, volume)
    assert 0 < lo <= hi < 1
    # 1-e^{-x} lies in [x-x²/2,x]. Use monotonicity at the endpoints.
    dlo, dhi = lo - lo * lo / 2, hi
    assert 2 * dlo > dhi
    return (2 * dlo - dhi) / (4 - 3 * dlo), (2 * dhi - dlo) / (4 - 3 * dhi)


def decimal_ratio(x):
    with localcontext() as ctx:
        ctx.prec = 7
        return Decimal(x.numerator) / Decimal(x.denominator)


def main():
    beta = Fraction(1, 10 ** 80)
    at_three = small_volume_ratio(beta, 3, 8 ** 3)
    at_four = small_volume_ratio(beta, 4, 8 ** 3)
    scale = (beta / 4) ** 4
    lo = at_four[0] / (at_three[1] * scale)
    hi = at_four[1] / (at_three[0] * scale)
    assert 1 - Fraction(1, 10 ** 18) < lo <= hi < 1 + Fraction(1, 10 ** 18)
    print("Full SU(2), 8^3, beta=1e-80, [u4/u3/(beta/4)^4]-1 lies in")
    print(f"[{decimal_ratio(lo - 1):.5E}, {decimal_ratio(hi - 1):.5E}] (rounded display, rational assertion ±1e-18)")

    huge_side = 10 ** 512
    costs = [tube_cost(beta, n, huge_side ** 3)[0] for n in (3, 4)]
    assert all(x > 100 for x in costs)
    # u_l = 1-4 R_axis(l)/(1+2 R_axis(l)+R_diag(l)).
    # Both u_l therefore belong to [1-4 exp(-100),1].
    delta = Fraction(4, 2 ** 100)
    lower, upper = 1 - delta, 1 / (1 - delta)
    assert lower > 1 - Fraction(1, 10 ** 29) and upper < 1 + Fraction(1, 10 ** 29)
    print("Same beta, side 1e512, both -log R lower bounds:", *(f"{decimal_ratio(v):.5E}" for v in costs))
    print("The exact ratio u4/u3 lies within 1e-29 of one by the rational bound.")


if __name__ == "__main__":
    main()
