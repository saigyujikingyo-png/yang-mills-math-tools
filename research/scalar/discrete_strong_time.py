"""Check the discrete Wilson spectral bounds and the shifted exterior walk."""

from collections import Counter
from fractions import Fraction
from itertools import combinations

from columns.certificate import exp_upper
from scalar.colour import character_ratio


def walk_counts(start, cutoff, steps, ordered):
    """Count nearest-neighbour paths; the first 'ordered' walkers cannot collide."""
    counts = Counter({start: 1})
    for _ in range(steps):
        following = Counter()
        for state, weight in counts.items():
            for index in range(len(state)):
                for change in (-1, 1):
                    new = list(state)
                    new[index] += change
                    if not 0 <= new[index] < cutoff:
                        continue
                    if any(a >= b for a, b in zip(new[:ordered - 1], new[1:ordered])):
                        continue
                    following[tuple(new)] += weight
        counts = following
    return counts


def check_shift(cutoff=6, max_steps=4):
    """Verify the chamber injection coefficient by coefficient in the exponential."""
    for rank in range(1, 4):
        for start in combinations(range(cutoff), rank + 1):
            shifted_start = (*start[:-1], start[-1] - rank)
            for steps in range(max_steps + 1):
                restricted = walk_counts(start, cutoff, steps, rank + 1)
                product = walk_counts(shifted_start, cutoff, steps, rank)
                for end, count in restricted.items():
                    shifted_end = (*end[:-1], end[-1] - rank)
                    if count > product[shifted_end]:
                        raise AssertionError("A killed path escaped the shifted comparison.")


def seam_gap_lower(beta, seam):
    """One minus the spectral-ratio upper bound, rounded down by rational algebra."""
    beta, seam = Fraction(beta), Fraction(seam)
    exponential = exp_upper(8 * beta)
    if beta <= 0 or seam < 0 or 36 * seam * exponential >= 1:
        raise ValueError("The rational cutoff requires 36*s*exp(8*beta) < 1.")
    temporal_ratio = (exponential - 1) / (exponential + 1)
    return 1 - temporal_ratio * (1 + 36 * seam) / (1 - 36 * seam)


def round_down(value, digits):
    scale = 10**digits
    return Fraction((value * scale).__floor__(), scale)


def round_up(value, digits):
    return -round_down(-value, digits)


def main():
    check_shift()
    parameters = [(Fraction(1, 4), Fraction(1, 512), 8),
                  (Fraction(1), Fraction(1, 2**18), 10),
                  (Fraction(13, 5), Fraction(1, 2**36), 15),
                  (Fraction(8), Fraction(1, 2**100), 33)]
    for beta, seam, digits in parameters:
        d1 = character_ratio(1, beta)[1]**4
        d2 = character_ratio(2, beta)[1]**4
        coloured = character_ratio(1, 2 * beta)[1]
        gap = round_down(seam_gap_lower(beta, seam), digits)
        assert 0 < d2 < d1 < coloured < 1 and 0 < gap < 1
        print(f"beta={beta}  seam={seam}  D1<={round_up(d1, 8)}"
              f"  D2<={round_up(d2, 8)}  full<={round_up(coloured, 8)}"
              f"  1-ratio>={gap}")


if __name__ == "__main__":
    main()
