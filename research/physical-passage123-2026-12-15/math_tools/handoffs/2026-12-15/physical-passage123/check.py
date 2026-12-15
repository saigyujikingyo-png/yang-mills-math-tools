"""Three-slot exchange in passage123. All contractions are over the integers."""
from itertools import product
from functools import lru_cache
from pathlib import Path
import runpy

BITS = (0, 1)
TRIPLES = tuple(product(BITS, repeat=3))
WALLS = tuple(product(BITS, repeat=4))
CROSS = tuple(product(BITS, repeat=2))


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(r, c)) for c in cols] for r in a]


def contraction(w):
    ident = [[int(i == j) for j in range(len(w))] for i in range(len(w))]

    @lru_cache(None)
    def power(n):
        if n == 0:
            return ident
        if n == 1:
            return w
        return mm(power(n//2), power(n - n//2))

    def path(states, end, records):
        # Combine all restrictions at the same slice before integrating.
        times = sorted({t for t, x, letter in records})
        prev = 0
        out = ident
        for t in times:
            assert prev <= t < end
            masks = [all(state[x] == b for s, x, b in records if s == t) for state in states]
            out = mm(out, power(t - prev)) if t != prev else out
            out = [[v * ok for v, ok in zip(row, masks)] for row in out]
            prev = t
        return mm(out, power(end-prev))

    def circle(*args):
        a = path(*args)
        return sum(row[i] for i, row in enumerate(a))
    return path, circle


def word(i, cell):
    x, y, z = cell
    return (y, x, z) if i % 2 else (x, y, z)


def check_torus(b):
    # Scale all lengths by 1/4. t=32, x=4. Two walls -7 and 9.
    mag = [b**(sum(s[i] == s[(i+1) % 4] for i in range(4))//2) for s in WALLS]
    W = [[mag[i]*mag[j]*b**sum(u == v for u, v in zip(s, t))
          for j, t in enumerate(WALLS)] for i, s in enumerate(WALLS)]
    path, ordinary = contraction(W)
    # Untwisted oblique closure has independent periods 4 and 64.
    # Contract along v, using tau even or odd alternately.
    slant = [[b**sum(u == v for u in s for v in t) for t in CROSS] for s in CROSS]
    _, clean = contraction(slant)
    assert ordinary(WALLS, 32, ()) > 0 and clean(CROSS, 64, ()) > 0

    def records(i, cell):
        x, y, z = cell
        return [(-4, 0, x), (4, 0, y), ((-4, 8)[i], 2, z)]

    def diagonal(i, cell, loc):
        x, y, z = cell
        return [(56, loc, x), (8, loc, y), ((44, 20)[i], loc, z)]

    def dot(a, b):
        return sum(v * u for r, s in zip(a, b) for v, u in zip(r, s))

    count = misses = 0
    arms = {(i, c): path(WALLS, 16, [(t+7, x, v) for t, x, v in records(i, c)])
            for i in BITS for c in TRIPLES}
    for c in TRIPLES:
        direct, aligned = {}, {}
        for l, k, i, j in product(BITS, repeat=4):
            lc, kc = word(l, c), word(k, c)
            actual = [(t % 32, x, v) for t, x, v in records(i, lc)]
            mirror = [((18 - t) % 32, x, v) for t, x, v in records(j, kc)]
            raw = ordinary(WALLS, 32, actual + mirror)
            assert raw == dot(arms[i, lc], arms[j, kc])
            # Re-derive physical coordinates using t lifted into the two cuts.
            cuts = {0: [], 2: []}
            for t, x, v in actual + mirror:
                tau = (x-t) % 4
                cuts[tau].append(((2*t + tau - (38 if tau else 0)) % 64, tau//2, v))
            assert sorted(cuts[0]) == sorted(diagonal(j, lc, 0))
            assert sorted(cuts[2]) == sorted(diagonal(1-i, word(k+1, c), 1))
            alt = clean(CROSS, 64, cuts[0] + cuts[2])
            direct[l, k, i, j] = raw
            aligned[l, k, i, j] = alt
            misses += (alt != raw)
            count += 1
        def signed(tab):
            return sum((-1)**(i+j) * val for (l, k, i, j), val in tab.items())
        square = signed(direct)
        residual = -signed(aligned)
        assert square >= 0 and residual >= 0
        assert square + residual <= sum(abs(x-aligned[key]) for key, x in direct.items())
        comb = [[sum((-1)**i*arms[i, word(l, c)][x][y] for l, i in CROSS)
                 for y in range(16)] for x in range(16)]
        assert dot(comb, comb) == square
        if b == 1:
            assert square == residual == 0 and misses == 0
    if b > 1:
        assert misses > 0
    return count, misses

def move(s, i):
    # A discrete four-direction observation reading the labelled coordinate i.
    return s[i % 4]


def check_decoy():
    # Independent times conditional on a latent class, arbitrary dependence at equal times.
    # Use nonuniform eight-bit laws with all cells positive.
    n = 0
    rows = list(product(BITS, repeat=8))
    for seed in range(9):
        weight = [(k*seed + 1)**2 % 73 + 1 + seed*(row[0] == row[4])
                  for k, row in enumerate(rows)]
        z = sum(weight)
        for i, j in product(range(4), repeat=2):
            w = {c: 0 for c in CROSS}
            for row, v in zip(rows, weight):
                w[move(row[:4], i), move(row[4:], j)] += v
            A = [sum(w[a, b] for b in BITS) for a in BITS]
            B = [sum(w[a, b] for a in BITS) for b in BITS]
            # D_00 for (i,j) uses coincident coordinates in slot one.
            D = {(a, b, c): (w[a,c]*z - A[a]*B[c])*A[b] for a,b,c in TRIPLES}
            # After swapping the two left slots the decoy is independent.
            for a,c in CROSS:
                assert sum(D[b,a,c] for b in BITS) == 0
                assert sum(D[a,b,c] for b in BITS) == (w[a,c]*z-A[a]*B[c])*z
                n += 1
    return n


def check_quarter():
    n = 0
    for i, j, k, l, r, s in product(range(4), repeat=6):
        # S(Q^l)=T Q^(l-1), ST=Q on a signed oriented coordinate.
        assert (r*(i-k)+s*(l-j) - (r*i-s*j-r*(k+1)+s*(l-1)+r+s)) % 4 == 0
        if (r+s) % 4 == 2:
            assert 1 + (1j)**(r+s) == 0
        else:
            assert ((1j)**(r+s)).real >= 0
        n += 1
    return n


if __name__ == "__main__":
    values = [check_torus(k) for k in (1, 2, 3, 7)]
    assert sum(x for x, _ in values) == 512 and sum(y for _, y in values) == 384
    print("P2-P5 oriented checks", values, check_quarter(), check_decoy())
    for name in ("reflect", "doubled", "degeneracy"):
        print("checking", name)
        runpy.run_path(str(Path(__file__).resolve().parents[1] /
                           ("physical-"+name+"123") / "check.py"), run_name="__main__")
