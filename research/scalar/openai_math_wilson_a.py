"""Rational replay of the two positive-window rows for the fixed-source overlap."""

from fractions import Fraction as F
from math import comb


def probability(n, lo, hi, x):
    a, b = x.numerator, x.denominator
    return F(sum(comb(n, i) * a**i * (b-a)**(n-i) for i in range(lo, hi+1)), b**n)


def decimal_enclosure(x, places=8):
    scale = 10**places
    low = (x.numerator * scale) // x.denominator
    high = -((-x.numerator * scale) // x.denominator)
    return [f"{n//scale}.{n%scale:0{places}d}" for n in (low, high)]


def replay():
    degree, first, last, k = 256, 176, 208, 4
    lo, hi = F(5, 8), F(7, 8)
    a, d = F(1, 5), F(9, 10)
    atoms = [(F(1, 4), F(3, 4)), (F(3, 4), F(1, 4))]
    del_first = probability(degree, first, degree, lo)
    del_last = probability(degree, 0, last, hi)
    leakage = max(del_first, del_last)
    coefficients = [comb(degree, t) * sum((-1)**(t-i) * comb(t, i)
                    for i in range(first, min(last, t)+1)) for t in range(degree+1)]

    def moment(t):
        return sum(weight * x**t for x, weight in atoms)

    margins = []
    for shift, target in ((0, a), (2*k, d)):
        shifted_poly = sum(coef * moment(t+shift) for t, coef in enumerate(coefficients))
        from_atoms = sum(weight * x**shift * probability(degree, first, last, x)
                         for x, weight in atoms)
        assert shifted_poly == from_atoms
        margins.append(shifted_poly - (leakage+(1-leakage)*target)*moment(shift))
    epsilon = F(1, 10_000)
    assert (1-epsilon)*min(margins)-epsilon > 0
    ratio = moment(2*k) / moment(k)**2
    r = (hi/lo)**k
    conditional = 4*r/(1+r)**2
    upper = 1/(conditional*a*d)
    assert 1 <= ratio <= upper
    L, U = lo**k, hi**k
    edge_weights = U/(L+U), L/(L+U)
    mean = sum(x*w for x,w in zip((L,U), edge_weights))
    mean_square = sum(x*x*w for x,w in zip((L,U), edge_weights))
    assert mean**2/mean_square == conditional
    for j in range(12):
        s = 2**j
        zero = F(1, (1+s)**6)
        twice = F(1, (1+2*s)**6)
        # Translating every mass by log 2 preserves every overlap, even for a gapless edge.
        assert twice/zero**2 == (twice/2**(2*s))/(zero/2**s)**2
    return {"leakage": decimal_enclosure(leakage),
            "row_margins_per_C_t0": [decimal_enclosure(x) for x in margins],
            "perturbation_weight_checked": str(epsilon),
            "actual_R": str(ratio), "certified_R_upper": str(upper),
            "certified_R_upper_enclosure": decimal_enclosure(upper),
            "kantorovich_equality": str(conditional)}


if __name__ == "__main__":
    import json
    print(json.dumps(replay(), indent=2))
