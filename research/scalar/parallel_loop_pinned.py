"""Exact SU(2) parallel-path electric-kernel certificates at beta_t=2.299188."""

from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, prod

if __package__:
    from .one_loop_pinned import bernstein_characters, character_weight
else:
    from one_loop_pinned import bernstein_characters, character_weight


BETA = F(2299188, 10**6)
CUTOFF = 16
GRID = 2**100
DECIMALS = 10**12


@lru_cache(maxsize=None)
def ratio_bounds(j):
    if j == 0:
        return GRID, GRID
    lo, hi = character_weight(BETA, j)
    return floor(GRID * lo / (j + 1)), ceil(GRID * hi / (j + 1))


def fuse(first, second):
    """Integer coefficients of a product of SU(2) character sums."""
    result = [0] * (len(first) + len(second) - 1)
    for i, x in enumerate(first):
        for j, y in enumerate(second):
            for k in range(abs(i - j), i + j + 1, 2):
                result[k] += x * y
    return result


@lru_cache(maxsize=None)
def tail(length, derivative=False):
    j = CUTOFF + 1
    hi = F(ratio_bounds(j)[1], GRID)**length
    factor = (j + 1)**2
    ratio = F((j + 2)**2, (j + 1)**2)
    if derivative:
        factor *= F(j * (j + 2), 3)
        ratio = F((j + 2) * (j + 3), j * (j + 1))
    ratio *= (BETA / (2 * (j + 2)))**length
    assert ratio < 1
    return factor * hi / (1 - ratio)


@lru_cache(maxsize=None)
def size(length):
    finite = sum((j + 1)**2 * F(ratio_bounds(j)[1], GRID)**length
                 for j in range(CUTOFF + 1))
    return finite + tail(length)


def omitted(lengths):
    return sum(tail(length) * prod(size(other) for k, other in enumerate(lengths) if k != i)
               for i, length in enumerate(lengths))


def fused_mass(lengths, parity, upper):
    coefficients = [1]
    for i, length in enumerate(lengths):
        numbers = [(j + 1) * ratio_bounds(j)[int(upper)]**length
                   if i or j % 2 == parity else 0 for j in range(CUTOFF + 1)]
        coefficients = fuse(coefficients, numbers)
    finite = F(coefficients[0], GRID**sum(lengths))
    return finite + omitted(lengths) if upper else finite


@lru_cache(maxsize=None)
def monotonicity_margin(length):
    """Lower bound for beta k_L(u) - 4 k_L'(u), all u in [-1, 1]."""
    n = CUTOFF
    den, bernstein = bernstein_characters(n, n)
    coefficients = [(j + 1) * ratio_bounds(j)[0]**length for j in range(n + 1)]
    values = [F(sum(int(row[j]) * coefficients[j] for j in range(n + 1)),
                den * GRID**length) for row in bernstein]
    errors = BETA * tail(length) + 4 * tail(length, derivative=True)
    for j in range(n + 1):
        lo, hi = ratio_bounds(j)
        uncertainty = F(hi**length - lo**length, GRID**length)
        errors += (j+1)**2 * (BETA + F(4*j*(j+2), 3)) * uncertainty
    lower = []
    for i, value in enumerate(values):
        derivative = F(0)
        if i:
            derivative += i * (value - values[i-1]) / 2
        if i < n:
            derivative += (n-i) * (values[i+1] - value) / 2
        lower.append(BETA * value - 4 * derivative)
    return min(lower) - errors


def certificate(lengths):
    assert lengths[0] == 1 and 1 <= len(lengths) - 1 <= 4
    assert all(monotonicity_margin(length) > 0 for length in lengths[1:])
    even = [fused_mass(lengths, 0, upper) for upper in (False, True)]
    odd = [fused_mass(lengths, 1, upper) for upper in (False, True)]
    q_low, q_high = odd[0]/even[1], odd[1]/even[0]
    steps = 1
    while q_high**steps >= F(1, 2):
        steps += 1

    # In these examples the central length-one arm dominates the other lengths.
    lo, hi = (F(value, GRID) for value in ratio_bounds(1))
    assert lo >= sum(hi**length for length in lengths[1:])
    gain = 8 * sum(lo**(left + right) for i, left in enumerate(lengths[1:])
                   for right in lengths[i+2:])
    # For the total mass the omitted-tail bound is needed only once.
    s_high = even[1] + odd[1] - omitted(lengths) - 1
    gram_upper = (2*s_high - gain) / (2 + gain)
    return q_low, q_high, steps, q_high**steps, gram_upper


if __name__ == "__main__":
    for long_arm in (3, 5, 7):
        print(f"L={long_arm}, beta*k-4*k' >= "
              f"{floor(DECIMALS*monotonicity_margin(long_arm))/DECIMALS:.12f}")
    for arms in ((1,3,3), (1,3,3,5), (1,3,3,7), (1,3,3,3), (1,3,3,3,3)):
        low, high, steps, correlation, gram = certificate(arms)
        print(f"{arms}  q in [{floor(DECIMALS*low)/DECIMALS:.12f}, "
              f"{ceil(DECIMALS*high)/DECIMALS:.12f}]  "
              f"c_{steps}<={ceil(DECIMALS*correlation)/DECIMALS:.12f}  "
              f"Gram<={ceil(DECIMALS*gram)/DECIMALS:.12f}")
