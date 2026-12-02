"""Check the exact short-distance trace moments and the scope of the frozen heat-circle data."""
from fractions import Fraction as F
from pathlib import Path
import sys

from scalar.short_window_wilson import archive

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "math_tools"))
from tool import casimir_coercivity, transfer_chebyshev, transfer_hardy, transfer_strip


def trace_moments(power, order):
    def kernel(k):
        return F(1, (1+k)**power)
    return [kernel(k)-2*kernel(k+1)+kernel(k+2) for k in range(order+1)]


def main():
    print("Forward-cone 32-node certificate", casimir_coercivity())
    d = F(123,200)
    bound = (1-d)**2/(4*d)
    print("Three physical trace translates, pivot floor and two-step cap", d, bound)
    assert bound == F(5929,98400)
    for power in (5, 8):
        print("UV scaling law", power)
        for order in (4, 12, 26):
            result = transfer_hardy(trace_moments(power, order), block_length=2)
            windows = result["windows"]
            closed = [float(F(w["budget_seen"])) for w in windows if w["closed"]]
            edge = result["factor_windows"]
            print("  order", order, "pivot min", float(F(edge["pivot_min_seen"])),
                  "2-step max squared", float(F(edge["block_ratio_squared_max_seen"])),
                  "closed Hardy max", max(closed), "upper defect", float(F(result["defect_upper"])))
    for size, rho, probe in ((3,F(77,200),None), (4,F(51,100),[0,1,-13,36])):
        s = trace_moments(5, 2*size-1)
        s = [v/s[0] for v in s]
        for digits in range(1,15):
            error = F(1,10**digits)
            bounds = [(F(1),F(1))]+[(v-error,v+error) for v in s[1:]]
            strip = transfer_strip(bounds,rho,probe)
            if strip["status"] != "unresolved":
                print("  interval strip", size, "rho", rho, "working decimal radius", digits, strip["status"])
                break
        exact = transfer_strip([(v,v) for v in s],rho,probe)
        if probe:
            print("  integer word mean", exact["transfer_mean_lower"])
            assert F(exact["transfer_mean_lower"]) == F(13053865051075,25585906031784)
    for power in (5,8):
        for n in range(1,31):
            s = trace_moments(power,2*n)
            result = transfer_chebyshev(n,F(3,4),moments=[(v,v) for v in s])
            if result["single_order_excludes_comparison_edge"]:
                print("UV", power, "first square detecting x>3/4", n,
                      "normalized square", float(F(result["normalized_square_interval"][0])))
                break
    # The raw Q1,Q2,Q3 on the eight-step circle are thermal cosh moments.
    # Only all-chain central values are tested. No projection or confidence claim is used.
    for name in ("nt4.csv", "nt6.csv", "nt8.csv", "replication/nt4.csv", "larger-space/nt4.csv"):
        readings, digest = archive(name)
        near, middle, central = map(float, readings.mean(axis=0))
        s0 = (near+central)/2
        assert s0 > 0
        x1, x2 = middle/s0, central/s0
        status = 0 <= x2 <= x1 <= 1 and x1*x1 <= x2
        print(name, len(readings), digest[:12], "s1/s0", round(x1,6), "s2/s0", round(x2,6),
              "variance", round(x2-x1*x1,6), "in moment cone", status)


if __name__ == "__main__":
    main()
