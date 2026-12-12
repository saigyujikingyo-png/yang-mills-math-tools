"""Print integer trial vectors to stdout. This is separate from verification."""
from fractions import Fraction as F
from trials import propose
import sys

SCHEMES = (("ground", 0, 44, "4.116719735"),
           ("scalar", 0, 44, "6.3863582"),
           ("tensor", 2, 48, "6.01449916"))


if __name__ == "__main__":
    for name, spin, cutoff, shift in SCHEMES:
        v = propose(spin, cutoff, F(7,4), F(shift), repetitions=2, precision=100)
        print(name, *(x//10**34 for x in v.values()), sep="\n", flush=True)
        print(name, len(v), file=sys.stderr, flush=True)
