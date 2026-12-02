"""Exact cubic-multiplicity checks for the fixed-volume Wilson shear windows."""

import json
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from .ir_fifth_chains import ARCHIVE, interval
from .ward_tent_scale_bridge import A, C, GAMMA, hat, interpolate, sharp_budget


SCREEN = (Path(__file__).resolve().parents[1] / "math_tools/handoffs/2026-12-02"
          / "wilson-window-scale/screen-results.json")
SHORT_PURITY = F(583473, 10**6)
EDGE = F(803729, 10**6)


def doublet_purity(z):
    return (1+2*z**2)/(1+2*z)**2


def distinct_level_caps():
    """Multiplicity and the short working purity jointly count visible E energies."""
    def cap_ok(threshold, count):
        z = threshold**8
        return (1+2*count*z*z) >= SHORT_PURITY*(1+2*count*z)**2
    for q,expected in ((F(1,2),39),(F(13,20),4),(F(7,10),2),(F(3,4),1),(F(81,100),0)):
        assert cap_ok(q,expected) and not cap_ok(q,expected+1)
        print("maximum distinct visible levels above",q,expected)
    second = F(731096,10**6)
    assert not cap_ok(second,2) and second**16 < A < second**15
    borderline = F(73,100)
    assert cap_ok(borderline,2) and borderline**15 > A
    pair = (F(73,100),F(7301,10000))
    z1,z2 = (x**8 for x in pair)
    pure = (1+2*(z1*z1+z2*z2))/(1+2*(z1+z2))**2
    assert pure>SHORT_PURITY and min(pair)**15>A


def upper_windows():
    assert doublet_purity(EDGE**8) < SHORT_PURITY
    assert EDGE**9 < C < EDGE**8 and EDGE**23 < A < EDGE**22
    boundary = F(803, 1000)
    assert doublet_purity(boundary**8) > SHORT_PURITY and A < boundary**22 < C
    screen = json.loads(SCREEN.read_text())
    assert screen["one_sided_comparisons"] == 1481
    moments = {int(r): F(x) for r, x in screen["vacuum_moment_upper"].items()}
    for k in (9, 12, 16, 20, 21, 22, 23):
        limit, order = min((moment*hat(EDGE**k,A)/EDGE**r, r)
                           for r, moment in moments.items() if r <= k)
        print("k", k, "moment", order, "outer window upper (rounded up)",
              ceil(limit*10**12)/10**12)


def doublet_models():
    import numpy as np

    minus = (F(1,1000), F(1,20), F(3,40))
    plus = (F(1,64), F(1,32), F(1,4))
    tail = F(7,10)
    spectator = F(4,5)
    levels = (tail, *minus, *plus)
    def z(n):
        return 1+2*sum(x**n for x in levels)
    def full_z(n):
        return (1+spectator**n)*z(n)
    u8, u24 = (full_z(2*n)/full_z(n)**2 for n in (8,24))
    assert F("0.59146") < u8 < F("0.73570") and F("0.95") < u24 < 1
    print("shared doublets, ordinary purities", float(u8), float(u24))
    dl, du = sharp_budget()
    with np.load(ARCHIVE, allow_pickle=False) as archive:
        for nodes, sign in ((minus,-1),(plus,1)):
            weights = interpolate(nodes, [F(1),F(4,125),F(1,500)], 20)
            g = [w/((1-x)**2*(1+x**20)) for w,x in zip(weights,nodes)]
            fixed = F(1,18000)
            scale = (F(1,50)-fixed)/sum(g)
            g = [scale*w for w in g]+[fixed]
            assert sum(g) == F(1,50)
            xs = (*nodes,tail)
            def w(n,k):
                return sum(v*(x**(k-1)+x**(n-1-k)) for x,v in zip(xs,g))/z(n)
            def circle(n,v):
                return w(n,v+1)-2*w(n,v+2)+w(n,v+3)
            for n in (24,48):
                samples = archive[f"circle{n}"].mean(axis=1)
                for i,v in enumerate((1,2,3,5,9)):
                    low, high = interval(samples[:,17+i],10)["interval"]
                    assert F(ceil(low*10**12),10**12) < circle(n,v) < F(floor(high*10**12),10**12)
            h6 = w(12,6)-F(184528125,111889600832)*w(12,1)
            assert h6 < -F("0.00000991") and w(12,6) < F("0.00002492063")
            vac = [v*(1-x)**2 for x,v in zip(xs,g)]
            total = sum(vac)
            vac = [v/total for v in vac]
            moment1 = sum(v*x for x,v in zip(xs,vac))
            fast = sum(v*x for x,v in zip(xs,vac) if x<F(5,9))/moment1
            band = sum(v for x,v in zip(xs,vac) if A<x<F("0.238925"))
            def row(d):
                return sum(v*(hat(x,C)-d*hat(x,A)) for x,v in zip(xs,vac))
            assert row(GAMMA**-5) < -F("0.002739") and fast > F("0.9341") and band > F("0.04182")
            assert row(dl) < 0 if sign < 0 else row(du) > 0
            print("rotation", sign, "H6", float(h6), "strong", float(row(GAMMA**-5)),
                  "dyadic", float(row(dl)), "band", float(band))


if __name__ == "__main__":
    upper_windows()
    distinct_level_caps()
    doublet_models()
