"""Four fixed physical times add back the kinetic remainder of a Wilson wall row."""

from fractions import Fraction as F
import json
from math import comb
from pathlib import Path


def exact_remainder(x, d):
    return 1-x**(2*d)-2*d*x**d*(1-x)


def physical_lower(y, d):
    return (1-y)**2/d + (1-F(1,d*d))*(1-y)**3/3


def time_coefficients(d):
    square = F(1,d)
    cube = (1-square**2)/3
    return tuple((-1)**k*(comb(2,k)*square+comb(3,k)*cube) for k in range(4))


def verify():
    checks = 0
    for d in (1,2,3,4,6,8,16,32,64):
        coeff = time_coefficients(d)
        for j in range(101):
            x = F(j,100)
            y = x**d
            r = exact_remainder(x,d)
            lower = sum(c*y**k for k,c in enumerate(coeff))
            assert lower == physical_lower(y,d)
            assert (1-y)**3/3 <= lower <= r <= 1-y**2
            assert exact_remainder(x,d+1) >= r
            if d == 1:
                assert r == lower
            checks += 1
    return checks


def down(x):
    return (x.numerator*10**12//x.denominator)/10**12


def main():
    folder = Path(__file__).resolve().parents[1]/'math_tools/handoffs/2026-12-03/column-wall-confirm'
    rows = json.loads((folder/'two-arm-report.json').read_text())['wall_screen']
    result = {}
    for side, row in rows.items():
        x = F(row['source_upper'])**2
        start = 1
        while exact_remainder(x,start) <= F(1,4):
            start += 1
        assert start == {'4':3, '6':1}[side]
        result[side] = {
            'passes_from_d': start,
            'remainder_lower_d1_to_4': [down(exact_remainder(x,d)) for d in range(1,5)],
            'four_time_lower_d1_to_4': [down(physical_lower(x**d,d)) for d in range(1,5)],
            'd1_margin_from_time_alone_lower': down(exact_remainder(x,1)-F(1,4)),
        }
    print(json.dumps({'rational_checks':verify(), 'fixed_spacing_boxes':result},indent=2))


if __name__ == '__main__':
    main()
