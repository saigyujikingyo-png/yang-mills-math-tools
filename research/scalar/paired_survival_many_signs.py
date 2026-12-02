"""Check sign-preserving cancellation and its consequences for archived Wilson blocks."""
from fractions import Fraction as F
from itertools import product
from math import comb, log
from pathlib import Path
import json

from .paired_survival_joint_coverage import joint_bounds


def envelope(count, bias):
    p = (1 + bias) / 2
    return sum(
        F(abs(2*k-count), count) * comb(count, k) * p**k * (1-p)**(count-k)
        for k in range(count+1)
    )


def keep_first(signs):
    total = sum(signs)
    if signs[0]*total <= 0:
        return F(0)
    return F(abs(total), sum(s == signs[0] for s in signs))


def check_rule():
    for count in (2, 3, 4, 6, 8):
        for plus in range(count+1):
            samples = [s for s in product((-1, 1), repeat=count) if s.count(1) == plus]
            keep = [keep_first(s) for s in samples]
            assert all(0 <= x <= 1 for x in keep)
            mean = F(2*plus-count, count)
            assert sum(keep) / len(samples) == abs(mean)
            assert sum(s[0]*v for s, v in zip(samples, keep)) / len(samples) == mean
        for j in range(21):
            bias = F(j, 20)
            rate = envelope(count, bias)
            base = envelope(count, F(0))
            assert max(base, bias) <= rate <= base + (1-base)*bias
            if count == 4:
                assert rate == (3+6*bias**2-bias**4)/8
    for i, j in product(range(21), repeat=2):
        x, y = F(20+i, 40), F(20+j, 40)
        f = lambda z: z-(1-z)**2/2
        gain = x*y-f(x)*f(y)
        assert gain >= F(7, 36)*(1-x*y)**2
        if i == j == 0:
            assert gain == F(7, 36)*(1-x*y)**2


def transfer_check():
    # Symmetric two-state heat kernel with exact signed eigenvector (+1,-1).
    # Divide live and signed amplitudes by their predicted rate at every step.
    for rho, count in product((F(1, 5), F(2, 5), F(3, 4)), (2, 4, 8, 16)):
        base = envelope(count, F(0))
        scale = float(max(rho, base))
        live, signed = 1., 1.
        for _ in range(500):
            signed *= float(rho)
            next_live = live * float(envelope(count, signed/live))
            last_ratio = next_live/live
            live, signed = next_live/scale, signed/scale
        assert abs(last_ratio-scale) < 2e-10, (rho, count, last_ratio, scale)


def main():
    check_rule()
    transfer_check()
    archived = json.loads(Path(__file__).with_name("paired_survival_matched_bounds.json").read_text())
    for geometry in archived["rows"]:
        eta = float(geometry["packed_group_ratio_upper"])
        print("short-circle mixed-sector energy / Tc >=", -4*log(eta)/3)
    for count in (2, 4, 8, 14, 16):
        print("active signs", count, "rate ceiling / Tc", -2*log(envelope(count, F(0))))
    for side, readings in joint_bounds().items():
        print("spatial side", side, "four-sign terminal loss lower bounds")
        for key, loss in readings.items():
            print(key, loss + 7*loss**2/36)


if __name__ == "__main__":
    main()
