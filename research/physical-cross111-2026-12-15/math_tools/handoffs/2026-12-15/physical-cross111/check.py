"""Exact finite tests for E2, E4, the entropy input, and F1–F2."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod


def run_erasures():
    # At each site there are independent wall and bridge bits.
    # Given a wall pair the interior reads a nonlinear function of all three inputs.
    cases = 0
    for k in (2, 3, 4, 5):
        n = 1 << (2 * k)
        for mode in range(6):
            values = []
            for j in range(n):
                y = [(j >> i) & 1 for i in range(k)]
                t = [(j >> (i+k)) & 1 for i in range(k)]
                b = [(y[i] & y[(i+1) % k]) ^ t[i] for i in range(k)]
                s = (sum(y), sum(t), sum(b), sum(b) % 2,
                     int(2 * sum(b) >= k), sum(x*z for x, z in zip(y, b)))[mode]
                values.append((y, t, b, s))
            for length in range(0, k):
                for read in range(2):
                    for start in range(k):
                        ends = [(start+i) % k for i in range(length+1)]
                        hist = defaultdict(Counter)
                        for y, t, b, s in values:
                            observed = tuple(y[i] for i in ends) + tuple(
                                (b if read else t)[i] for i in ends[:-1])
                            hist[observed][s] += 1
                        full = Counter(v[-1] for v in values)

                        def var(h):
                            return sum(h.values()) - F(sum(a*a for a in h.values()), sum(h.values()))

                        def entropy_exp(h):
                            c = sum(h.values())
                            return F(c**c, prod(x**x for x in h.values()))

                        theta = F(length+1, k)
                        assert k * sum(var(h) for h in hist.values()) >= (k-length-1)*var(full)
                        assert 2 * sum(sum(h.values()) - max(h.values()) for h in hist.values()) >= (
                            1-theta)*(n-max(full.values()))
                        assert prod(entropy_exp(h) for h in hist.values())**k >= entropy_exp(full)**(
                            k-length-1)
                        cases += 1
    return cases


def flat(q):
    # Enumerate the rooted gradients and the four holonomies of a 2^4 torus.
    # A Python integer stores one F2 bit per directed link and has no width cap.
    assert q == 2
    verts = range(16)
    directions = range(4)

    def link(v, d):
        return 1 << (4*v + d)

    def mask(d, coordinate):
        return sum(link(v,d) for v in verts if (v >> d) & 1 == coordinate)

    faces = [link(v,i) ^ link(v ^ (1 << i), j) ^ link(v ^ (1 << j), i) ^ link(v,j)
             for v in verts for i in directions for j in range(i)]
    hol = [link(0,i) | link(1 << i,i) for i in directions]
    gauges = [sum(link(v,i) + link(v ^ (1 << i),i) for i in directions) for v in verts if v]
    seams = [mask(i, 1) for i in directions]
    for f in gauges + seams:
        assert all((p & f).bit_count() % 2 == 0 for p in faces)
    for i, f in enumerate(seams):
        assert [(p & f).bit_count() % 2 for p in hol] == [int(d == i) for d in directions]

    def rank(rows):
        basis = {}
        for x in rows:
            while x:
                i = x.bit_length()
                if i not in basis:
                    basis[i] = x
                    break
                x ^= basis[i]
        return len(basis)

    axes = 0
    assert rank(faces) == 45
    assert rank(gauges+seams) == 19
    for d in directions:
        # Fixing three transverse holonomies leaves a direct sum on two walls.
        wall = [sum(link(v,i) for v in verts if (v >> d) & 1 == c
                    for i in directions if i != d) for c in range(2)]
        assert [rank([x & m for x in gauges]) for m in wall] == [7, 7]
        assert rank([x & (wall[0] | wall[1]) for x in gauges]) == 14
        for c in range(2):
            delete = mask(d, c)
            assert all((p & delete).bit_count() % 2 == 0 for p in faces)
            assert sum((p & delete).bit_count() % 2 for p in hol) == 1
            for a in directions:
                if d == a:
                    continue
                assert (hol[a] & delete).bit_count() == 0
                axes += 1
    # Materialize all 524288 distinct fields via the binary reflected Gray code.
    links = 0
    codes = gauges+seams
    count = Counter()
    for t in range(1 << 19):
        if t:
            links ^= codes[(t & -t).bit_length()-1]
        count[sum(((links & h).bit_count() & 1) << i for i, h in enumerate(hol))] += 1
    assert count == Counter({i: 32768 for i in verts})
    for i, j in product(directions, repeat=2):
        if i == j:
            continue
        tab = defaultdict(Counter)
        for a, n in count.items():
            tab[a & ~(1 << i)][a & ~(1 << j)] += n
        assert len(tab) == 8 and all(len(r) == 2 and min(r.values()) == 32768 for r in tab.values())
    return axes, sum(count.values())


if __name__ == "__main__":
    print("cyclic tests, entropy checked by integers", run_erasures())
    print("cut comparisons, distinct flat fields", flat(2))
