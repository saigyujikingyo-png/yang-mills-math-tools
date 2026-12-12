"""Exact checks for the neutral electric projection and the return depth."""
from fractions import Fraction


def binary_rank(rows):
    basis = {}
    for value in rows:
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = value
                break
            value ^= basis[pivot]
    return len(basis)


def neutral_cycle_dimension(length):
    vertices = length**3
    incidence = [0] * vertices
    winding = [0] * 3
    for start in range(vertices):
        x, tail = divmod(start, length**2)
        y, z = divmod(tail, length)
        for axis in range(3):
            endpoint = [x, y, z]
            bit = 1 << (3 * start + axis)
            if endpoint[axis] == length - 1:
                winding[axis] |= bit
            endpoint[axis] = (endpoint[axis] + 1) % length
            end = (endpoint[0] * length + endpoint[1]) * length + endpoint[2]
            incidence[start] ^= bit
            incidence[end] ^= bit
    assert binary_rank(incidence) == vertices - 1
    return 3 * vertices - binary_rank(incidence + winding)


def odd_chebyshev_coefficient(depth):
    """T_(2m+1)(sqrt(2)) divided by sqrt(2), for m=depth."""
    previous, current = 1, 5
    if depth == 0:
        return previous
    for _ in range(1, depth):
        previous, current = current, 6 * current - previous
    return current


if __name__ == "__main__":
    for length in (4, 6):
        dimension = neutral_cycle_dimension(length)
        assert dimension == 2 * length**3 - 2
        print(f"L={length}  neutral rank >= 2^{dimension}")

    steps = 10**6
    five, six = (odd_chebyshev_coefficient(m) for m in (5, 6))
    assert (five, six) == (5741, 33461)
    assert 2 * six**2 < 2**32 and steps > 32  # the delta^N branch is smaller
    upper = Fraction(steps, 2 * six**2)
    lower = Fraction(steps - 1, 12 * five**2 + steps)
    assert lower > Fraction(252, 100000)
    assert upper < Fraction(447, 1000000)
    print(f"m=5 star lower >= {lower}; m=6 uniform upper <= {upper}")
