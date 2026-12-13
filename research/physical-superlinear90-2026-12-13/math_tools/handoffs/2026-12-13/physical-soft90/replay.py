#!/usr/bin/env python3
"""第 90 轮的九项平方根滤子独立重放。仅用整数算术，不导入同目录主脚本。"""
from math import isqrt

B = 10**15
B2 = B*B
A = 10**8
BETA_COEFF = 19399*(B//10000)
EDGE = 106001*(B//100000)
PAIRS = tuple((radius * (B//10), coefficient) for radius, coefficient in (
    (24, 154284), (29, 1259077), (41, 5257715), (71, 14746334),
    (141, 32917523), (321, 63458244), (821, 115259934),
    (2021, 123661657), (12521, 1801478960)
))


def real_floor(n):
    t = min(n, 132*B)
    return 21*(B//10) + (6*t*t)//(4*B+5*t)


def first_lower(s):
    return 4*isqrt(isqrt(BETA_COEFF**3*s//27))-BETA_COEFF-3*(B//10000)


def margin(left, right):
    low = real_floor(left)
    high = real_floor(right)+1
    min_j = first_lower(low)
    x, y = left**2, right**2
    Z_hi = high**2+y
    total = 0
    for radius, weight in PAIRS:
        # D=|R-z|² 的上下端，分开处理 R 位于变化区间内的情形
        D_min = max(low-radius,radius-high,0)**2+x
        D_max = max((high-radius)**2,(low-radius)**2)+y
        # C=S(R-S)-t² 的上端。4S(R-S)=R²-(R-2S)²。
        C_max = (radius**2-max(2*low-radius,radius-2*high,0)**2)//4-x
        if D_min == 0:
            return -B
        num = isqrt(Z_hi*D_max)+1+C_max
        assert num >= 0
        u_hi = isqrt(B2*num//(2*D_min))+1
        total += weight*u_hi
    return min(min_j,low-EDGE+B) - (high//100000+1) - (total//A+1)


def replay():
    # 只核对正文，独立于主程序。每对十进制数字都用整数读取。
    from pathlib import Path
    lines = (Path(__file__).resolve().parent/"SQRT.md").read_text().splitlines()
    table = []
    for line in lines:
        if line.startswith("| ") and line[2].isdigit():
            d,c = line.strip("| ").split(" | ")
            real, frac = c.split(".")
            assert len(frac) <= 8
            table.append((int(d.replace(".",""))*(B//10), int(real+frac.ljust(8,"0"))))
    assert tuple(table) == PAIRS
    assert sum(w*r for r,w in PAIRS) < 30_000*B*A
    assert first_lower(real_floor(132*B)) - 160*B//100000 > B
    assert all(r>2*EDGE for r,w in PAIRS)
    bound = sum(w*isqrt(B2*EDGE//(r-EDGE)) for r,w in PAIRS)//A
    assert bound-EDGE > 86*(B//100000)
    cuts = [(132*B,1_000_000*B),(0,132*B)]
    count, width, worst = 0, 0, B
    while cuts:
        left, right = cuts.pop()
        gap = margin(left,right)
        if gap > 2*(B//10000):
            count += 1
            width += right-left
            worst = min(worst,gap)
            continue
        mid = (left+right)//2
        assert left < mid < right, (left,right,gap)
        cuts.extend([(left,mid),(mid,right)])
    assert width == 1_000_000*B
    print(f"SQRT independent integer replay, {count} direct covering intervals")
    print(f"Minimum scaled margin {worst}/{B}, endpoint gain {(bound-EDGE)}/{B}")


if __name__ == "__main__":
    replay()
