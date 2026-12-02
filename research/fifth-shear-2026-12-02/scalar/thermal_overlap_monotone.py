"""Audit finite-circle overlap bounds using the original ten joint working intervals."""

import json
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from .ir_fifth_chains import ARCHIVE, report


def overlap_floors(rows, period):
    """For C(v)=W(v+1)-2W(v+2)+W(v+3), using lower C(2) and upper C(1)."""
    scale = 10**12
    lower = floor(scale * rows["2"]["interval"][0])
    upper = ceil(scale * rows["1"]["interval"][1])
    if not 0 < lower <= upper:
        raise ValueError("need a positive lower C(2) and a compatible upper C(1)")
    anchor = F(lower, upper)
    bounds = {}
    for s in (1, 2, 4):
        # |N/2-3-2s| <= |N/2-3-s| on precisely this side of the reflection.
        if 3*s <= period-6:
            bounds[s] = anchor**s
    return anchor, bounds


def difference_floor(anchor, s, period):
    """Rational lower endpoint for h=4(a-h)^s on the admissible half-circle."""
    if not 0 < anchor <= 1 or s < 2 or period-6 < 4*s-1:
        raise ValueError("the two kernel differences do not have the required ordering")
    lo, hi = F(0), anchor
    for _ in range(100):
        mid = (lo + hi)/2
        if mid <= 4*(anchor-mid)**s:
            lo = mid
        else:
            hi = mid
    assert 0 < lo <= 4*(anchor-lo)**s and 4*(anchor-hi)**s <= hi
    return lo


if __name__ == "__main__":
    source = Path(ARCHIVE).with_name("fifth-statistics.json")
    record = json.loads(source.read_text(), parse_float=F)
    regenerated = report(ARCHIVE)
    assert record["data_sha256"] == regenerated["data_sha256"]
    for period in (24, 48):
        group = f"circle{period}"
        rows = record["results"][group]["C"]
        direct = regenerated["results"][group]["C"]
        for time, value in rows.items():
            assert [float(v) for v in value["interval"]] == direct[time]["interval"]
        anchor, bounds = overlap_floors(rows, period)
        previous = record["results"][group]["thermal_overlap_lower_with_log_convexity"]
        assert all(bounds[s] > previous[str(s)] for s in bounds)
        print(period, "anchor", anchor, "overlap lower", {s: float(v) for s, v in bounds.items()})
        strengthened = {s: difference_floor(anchor, s, period) for s in (2, 4)}
        assert all(strengthened[s] > bounds[s] for s in strengthened)
        print(period, "difference lower", {s: float(v) for s, v in strengthened.items()})
