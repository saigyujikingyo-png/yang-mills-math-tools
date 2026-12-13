"""Exact rational coefficients for the same-space-point four-point test.

No observations are read. With --entry I L, print just one rational M[I,L].
With --full, stream the whole upper triangle as CSV to stdout.
"""

import argparse
import csv
from fractions import Fraction as F
from math import comb
import sys


class RationalRow:
    """One-based node indices. Cache the two finite sums once per used index."""

    def __init__(self, n):
        if not isinstance(n, int) or n < 1:
            raise ValueError("n must be a positive integer")
        self.n = n
        N = self.N = n**3
        self.nodes = [None] + [1 + F(i, N) for i in range(1, N + 1)]
        self.damp = {}
        self.P0 = (-1)**N * comb(2*N, N)
        self.inverse = [None, F((-1)**(N-1) * comb(2*N+1, N))]
        self.weight = [None]
        shifted = F(1, comb(3*N+1, N))
        for i in range(1, N+1):
            x = self.nodes[i]
            self.weight.append(self.inverse[i] * shifted / (x*x-1))
            if i < N:
                self.inverse.append(-self.inverse[i] * F((N-i)*(2*N+i+1), i*(N+i+1)))
                shifted *= F((N+i)*(2*N+i+1), i*(3*N+i+1))
        self.plus = {}
        self.minus = {}

    def entry(self, i, l):
        N = self.N
        if not (1 <= i <= N and 1 <= l <= N):
            raise IndexError(f"indices must be between 1 and {N}")
        for idx in (i, l):
            if idx not in self.damp:
                self.damp[idx] = (self.n**2 / (self.n**2 + self.nodes[idx]))**self.n
        if i not in self.plus:
            self.plus[i] = sum(self.weight[h] * F(N, N+h+i) for h in range(1, N+1))
        if l not in self.minus:
            self.minus[l] = sum(self.weight[h] * F(N, N+h-l) for h in range(1, N+1))
        boundary = -self.P0 * self.inverse[i] / self.nodes[i] if l == N else F(0)
        term = 2 * self.inverse[i] * self.inverse[l] * F(N, i+l)
        return self.damp[i] * self.damp[l] * (
            boundary + term * (self.plus[i] - self.minus[l])
        )

    def upper(self):
        for i in range(1, self.N+1):
            for l in range(i, self.N+1):
                yield i, l, self.entry(i, l)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sizes = parser.add_mutually_exclusive_group(required=True)
    sizes.add_argument("--k", type=int, help="dyadic scale index in POINTS")
    sizes.add_argument("--n", type=int, help="interpolation parameter, N=n^3")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--entry", type=int, nargs=2, metavar=("I", "L"))
    output.add_argument("--full", action="store_true", help="write upper triangle to stdout")
    args = parser.parse_args()
    if args.k is not None:
        if args.k < 1:
            parser.error("k must be positive")
        n = args.k * (args.k + 1).bit_length()
    else:
        n = args.n
        if n < 1:
            parser.error("n must be positive")
    N = n**3
    if args.entry:
        if not all(1 <= x <= N for x in args.entry):
            parser.error(f"each one-based index must be in [1,{N}]")
    if not args.full and not args.entry:
        print(f"n={n} N={N} j_max={(n*n).bit_length()-1} upper_entries={N*(N+1)//2}")
        return
    # All large integers printed here are generated internally from the size.
    # Hexadecimal avoids the decimal conversion limit on large exact numerators.
    row = RationalRow(n)
    if args.entry:
        value = row.entry(*args.entry)
        print(f"{value.numerator:#x}/{value.denominator:#x}")
        return
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["i","l","numerator_hex","denominator_hex"])
    for i,l,value in row.upper():
        writer.writerow([i,l,hex(value.numerator),hex(value.denominator)])


if __name__ == "__main__":
    main()

