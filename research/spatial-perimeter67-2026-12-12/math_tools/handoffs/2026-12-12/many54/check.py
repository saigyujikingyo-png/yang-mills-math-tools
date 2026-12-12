"""Offline integer and rational checks for the growing-position Gram bound."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb, factorial, prod
from pathlib import Path


COMMIT = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
SOURCES = {
    "scale": ("YM/Lattice/Scale.lean", 25, 117,
              "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1"),
    "law": ("YM/Wilson/Law.lean", 32, 102,
            "8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c"),
    "price": ("YM/Gauge/MatrixGroup.lean", 108, 119,
              "6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8"),
    "rp": ("YM/Cells/Certificate.lean", 13, 24,
           "9132fa91c1213753c4f77832c8c36b26b9dd8d367f5217bd351c526889355f6e"),
    "move": ("YM/Source/Construction.lean", 70, 108,
             "bb1295924e7ddf502d1b7a04b8eec3d86de3a347eba813e5b0535a88353ae353"),
}


def check_sources(root):
    readme = Path(__file__).with_name("README.md").read_text(encoding="utf-8")
    base = f"https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/{COMMIT}"
    for ref, (path, first, last, checksum) in SOURCES.items():
        assert f"[{ref}]: {base}/{path}#L{first}-L{last}" in readme, ref
        assert f"][{ref}]" in readme
        if root:
            data = (root / path).read_bytes()
            assert sha256(data).hexdigest() == checksum, path
            assert 1 <= first <= last <= len(data.splitlines())
    print(f"source anchors {len(SOURCES)}, SHA-256 files {len(SOURCES) if root else 0}")


def multiply(A, B):
    return tuple(tuple(sum(i*j for i, j in zip(row, col)) for col in zip(*B))
                 for row in A)


def transpose(A):
    return tuple(zip(*A))


def chain(*args):
    result = ((1, 0), (0, 1))
    for M in args:
        result = multiply(result, M)
    return result


def trace(*args):
    result = chain(*args)
    return result[0][0] + result[1][1]


def read(which, a, b, c):
    if which == 0:
        return (-1)**(a+b*c)
    return (a-b)*(-1)**c


def finite_path_checks():
    # The observation acts on two full links and need not be symmetric.
    T = ((3, 1), (1, 2))
    R, w = 12, 2
    p = R // w
    powers = [chain(*([T]*j)) for j in range(R+1)]
    Z = trace(powers[R])
    A = [
        tuple(tuple(sum(T[a][b]*T[b][c]*read(i, a, b, c) for b in range(2))
                    for c in range(2)) for a in range(2))
        for i in range(2)
    ]
    assert p % 2 == 0 and p*w == R and R % 8 != 0
    for B in A:
        assert B != transpose(B)
        assert all(abs(B[i][j]) <= powers[w][i][j] for i, j in product(range(2), repeat=2))
        assert 0 < trace(*([transpose(B), B]*(p//2))) <= Z
    shifts = list(product(range(2), repeat=4))
    multi = Counter()
    ordinary, gram = Counter(), Counter()
    total = 0
    for x in product(range(2), repeat=R):
        weight = prod(T[x[j-1]][x[j]] for j in range(R))
        total += weight

        def sample(which, offset=0, direction=1):
            return read(which, *(x[(offset+direction*j) % R] for j in range(3)))

        for z in shifts:
            multi[z] += weight * prod(sample(j % 2, 3*j+z[j]) for j in range(4))
        for i, j in product(range(2), repeat=2):
            ordinary[i, j] += weight * sample(i)*sample(j)
            for s in (0, 2, 4, 6):
                gram[i, j, s] += weight*sample(i, 0, -1)*sample(j, s)
    assert total == Z
    for z in shifts:
        gaps = tuple(1+z[(j+1) % 4]-z[j] for j in range(4))
        assert min(gaps) >= 0 and sum(gaps)+4*w == R
        assert trace(*(m for j in range(4) for m in (A[j % 2], powers[gaps[j]]))) == multi[z]
    mixed = sum((-1)**sum(z)*multi[z] for z in shifts)
    assert mixed
    for (i, j, s), value in gram.items():
        r = R-2*w-s
        V = [chain(powers[s//2], B, powers[r//2]) for B in A]
        assert value == trace(transpose(A[i]), powers[s], A[j], powers[r])
        assert Q(value, Z) == Q(trace(transpose(V[i]), V[j]), Z)
        if i == j:
            assert 0 <= value <= ordinary[i, i] <= Z
    assert any(gram[i, i, 0] != ordinary[i, i] for i in range(2))
    print(f"paths {2**R}, four-band placements {len(shifts)}, mixed difference {Q(mixed, Z)}")
    print(f"reflection Gram entries {len(gram)}, ordinary Gram entries {len(ordinary)}")


def geometry():
    tested = nondividing = 0
    for R in (1024, 4100, 8196, 16388, 65540, 100000):
        D = 81
        p = R//2
        assert p % 2 == 0 and p*(2*D) == R*D
        for j in range(10):
            k = 2**j
            if 1024*k > R:
                break
            m, n = R//(128*k), R//128
            assert 256*k*m >= R and 256*n >= R and n >= k
            W = 8*m
            intervals = [(0, W)]
            for _ in range(j):
                plane = intervals[-1][1]+W
                assert plane+1 < Q(R, 2)
                intervals += [(2*plane-b, 2*plane-a) for a, b in reversed(intervals)]
            assert len(intervals) == k
            assert intervals[-1][1] == (3*k-2)*W < Q(3*R, 16)
            assert all(a % 8 == b % 8 == 0 and b-a == W for a, b in intervals)
            assert all(b+2*W <= c for (_, b), (c, _) in zip(intervals, intervals[1:]))
            nondividing += (R*D) % (2*k) != 0
            tested += 1
    assert nondividing > 0
    for d in range(8, 2048):
        assert d-2-Q(1, 2)-Q(d, 2) >= Q(3, 2)
        assert factorial(6)*Q(2, 24*d)**6 <= Q(1, 1+d)**6
    print(f"geometry {tested} boxes, including {nondividing} with 2k not dividing L")


def nearest_product(xs):
    return prod(Q(1, (1+8*min(abs(x-y) for j, y in enumerate(xs) if j != i))**2)
                for i, x in enumerate(xs))


def counting():
    cases = 0
    for k in range(1, 5):
        # Every nonzero direction choice covers at least k distinct gaps.
        for bits in product((0, 1), repeat=2*k-2):
            choices = (1,) + bits + (0,)
            gaps = {i-1+b for i, b in enumerate(choices)}
            assert min(gaps) >= 0 and max(gaps) < 2*k-1 and len(gaps) >= k
        for n in range(k, 10):
            count = weighted = 0
            for xs in combinations_with_replacement(range(n), 2*k):
                labels = factorial(2*k)//prod(factorial(j) for j in Counter(xs).values())
                count += labels
                weighted += labels*nearest_product(xs)
            assert count == n**(2*k)
            if n**(2*k) < 10000:
                assert weighted == sum(nearest_product(z) for z in product(range(n), repeat=2*k))
            assert weighted <= factorial(2*k)*8**k*comb(n+k-1, k) <= (32*k*n)**k
            cases += 1
    # A unit diagonal Gram with five equal columns and 95 orthogonal columns.
    n, q = 100, Q(3, 4)
    G = [[int(i == j or max(i, j) < 5) for i in range(n)] for j in range(n)]
    H = Q(sum(map(sum, G)), n*n)
    keep = [i for i in range(n) if Q(sum(G[i]), n) <= (2/q)*H]
    assert len(keep) == n-5 and Q(n-len(keep), n) <= q/2
    assert Q(sum(G[i][i] for i in keep), n) >= q/2
    assert max(Q(sum(G[i][j] for j in keep), len(keep)) for i in keep) <= (4/q)*H
    print(f"nearest-neighbor counts {cases}, retained {len(keep)}/{n} in deletion example")


def permutation_test():
    # Independent signs give a legitimate finite event with the chosen values.
    def diff(sequence, offset):
        return sum((-1)**j * comb(6, j)*sequence[offset+j] for j in range(7))

    rows = ((1, -1, 1, -1, 1, -1, 1, -1),
            (1, -1, -1, 1, 1, -1, 1, 1),
            (-1, 1, -1, -1, 1, -1, 1, 1))

    def word(pos):
        return prod(diff(row, i) for row, i in zip(rows, pos))

    lhs = word((0, 0, 0))*word((1, 1, 1))
    rhs = word((0, 1, 0))*word((1, 0, 1))
    assert lhs == rhs != 0
    n, k = 3, 2
    patterns = {tuple(tuple(sorted(v)) for v in zip(*points))
                for points in product(product(range(n), repeat=3), repeat=k)}
    assert len(patterns) == comb(n+k-1, k)**3 < n**(3*k)
    print(f"permuted products {lhs} before normalization, {len(patterns)} patterns / {n**(3*k)} labels")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path)
    options = parser.parse_args()
    if not __debug__:
        parser.error("assertions are required, omit -O")
    check_sources(options.source_root)
    finite_path_checks()
    geometry()
    counting()
    permutation_test()
