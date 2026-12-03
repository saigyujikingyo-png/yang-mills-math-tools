"""Exact fourth-moment thresholds using the centered conditional mean."""
from fractions import Fraction as Q
from math import isqrt
import json
from pathlib import Path
from . import shear_bridge_purity as old


RULERS = ((Q(1), Q("0.09017")), (Q(7, 8), Q(3, 64)))
CAPS = {4: ("2.90", "5.52", "3.66", "15.63"),
        6: ("8.34", "46.24", "18.48", "108.71")}


def upper_root(x):
    den = 2**52
    y = x * den**2
    u = Q(isqrt(y.numerator // y.denominator) + 1, den)
    assert u**2 > x
    return u


def slack(t, trace, moment, target):
    cutoff = upper_root(target) + upper_root(t*t/(1+t))
    return max(max(Q(0), lam-cutoff)**2 - c*trace*moment for lam, c in RULERS)


def verify(side):
    n, purity = old.CASES[side][:2]
    general = old.general_caps(side)
    S, target = Q(general["trace_upper"]), Q(general["target"])
    k, k0, kd, kd0 = map(Q, CAPS[side])
    margin = slack(S, S, max(k, 1+S*(k0-1)), target)
    assert margin > 0

    def impossible(x, r):
        return purity*(1+2*x+r)**2 > 1+2*x*x+r*r

    assert purity > Q(5, 9) and impossible(Q(0), Q(1, 2))
    pieces = [(Q(0), Q(1, 4), 0)]
    good = []
    while pieces:
        l, h, depth = pieces.pop()
        if impossible(l, 0):
            continue
        a, b = Q(0), Q(1, 2)
        assert impossible(l, b)
        for _ in range(40):
            mid = (a+b)/2
            if impossible(l, mid):
                b = mid
            else:
                a = mid
        t = old.power_bounds(h, n)[1]
        u = old.power_bounds(b, n)[1]
        gap = slack(t, 2*t+u, max(kd, 1+max(t, u)*(kd0-1)), Q(1, 4))
        if gap > 0:
            good.append(gap)
        else:
            assert depth < 32
            mid = (l+h)/2
            pieces.extend([(l, mid, depth+1), (mid, h, depth+1)])
    return dict(caps=CAPS[side], centered_target=str(target), doublet_target="1/4",
                centered_slack=str(margin), doublet_min_slack=str(min(good)),
                feasible_intervals=len(good))


def main():
    root = Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/joint-field"
    data = old.controls()
    assert data == json.loads((root/"purity-controls.json").read_text())
    assert (11+2*RULERS[0][1])**2 > 125
    assert 3*Q(8, 7)**2 + 12*Q(8, 7)-16 > 0
    # Check the new inequality against exact posterior variances on the old chains.
    def test(pi, p, f):
        S, t, k, v = map(Q, old.exact_chain(pi, p, f, f))
        assert slack(t, S, k, v) <= 0
    for a in [Q(1, 2), Q(1, 4), Q(1, 100)]:
        pi = [a, 1-a]
        for j in range(1, 16):
            r = Q(j, 16)
            test(pi, [[(1-r)*pi[y]+r*(x == y) for y in range(2)] for x in range(2)],
                 [Q(1), Q(-1)])
    for v in data["rare_chains"].values():
        assert slack(*[Q(v[k]) for k in ("mode", "trace", "delayed", "bridge_fraction")]) <= 0
    print(json.dumps({s: verify(s) for s in CAPS}, indent=2))


if __name__ == "__main__":
    main()
