"""Outward rational bounds for the third equal Wilson block on the matched boxes."""
from fractions import Fraction as F
import json

from .paired_survival_matched_bounds import (
    DATA, decimal, finite_cap, orbit_factor, packed_ratio, power_upper, slope_at_cut,
)


def third_block(side):
    data = json.loads((DATA/f"l{side}.json").read_text(), parse_float=F)
    purity = data["lower_purity_98"]
    alpha = (1-data["axis_seam_lower_995"])/12
    period = F(16, 3)
    cap = min(finite_cap(alpha, purity, period), packed_ratio(alpha, purity)[1])
    e1, e2, e3 = (slope_at_cut(cap, cut) for cut in (F(1), F(5,3), F(7,3)))
    y = (e3*orbit_factor(4*alpha/purity, period, F(7,3)))**2
    positive = power_upper(purity, F(-5,16))
    predecessor = (positive + e1 + 2*e2)/4
    cross = {
        "handoff": F(5,6)*e3**2 + F(25,144)*e3*predecessor,
        "positive_quadratic": e3**2 + e3*predecessor/8,
        "positive_cubic": F(7,5)*e3**2 + e3*((positive+e1)/100+F(49,400)*e2),
    }
    return {name: decimal(F(3,4)-4*(2*x+y), False) for name,x in cross.items()}


def check_polynomials():
    f = lambda x: x**3 - F(7,5)*x*x + F(11,25)*x
    # These are the critical points and boundaries of the whole interval.
    points = [F(0), F(1,5), F(11,15), F(1)]
    assert all(abs(f(x)) <= F(1,25) for x in points)
    assert all(3*x*x-F(14,5)*x+F(11,25) == 0 for x in points[1:3])
    for x in (F(0), F(7,10), F(1)):
        assert abs(x*x-F(7,5)*x+F(49,200)) <= F(49,200)


if __name__ == "__main__":
    check_polynomials()
    for side in (3,6):
        print(side, third_block(side))
