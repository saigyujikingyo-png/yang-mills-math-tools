"""Exact finite controls for HISTORY.md and the wall audit. No network or writes."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from math import prod
from pathlib import Path


SOURCE = {
    "RG/Patch.lean": "c85cca3ad0fe6c6394a1396f076121f38e254a45b1573126c9560d4c39577e2a",
    "RG/PathActions.lean": "ee960e9ac23b6aa3b1326d7cfe9beb7aa38921f2531401d63d7e920644448805",
    "RG/History.lean": "ab604669cec205cd92020d34e4e672417ab40a0f484621067803548ba7bf81f6",
    "RG/Block.lean": "f6c75b9e072cf30c89a7a5974d62584d37e429cc575f0c2203dea0a6a7a3c341",
    "RG/Masks.lean": "4f2a9b761b1a170ec4527dad7c1cc0062c0385d871c8831c54e684a13ef87a5f",
    "RG/Activities.lean": "211d39efa8b42d83ac10953da13ff83de8a7540b0555938d6beda2e72563c1ce",
    "OPE/Therm/Request.lean": "43416f627f4323b59456e004a0e4585b53f0a259fe6fedc130a296994fb67129",
    "Lattice/Scale.lean": "d395395835175af3aa44016340d78419345d5c92fcda42a1f6be7c8d11efd6b1",
    "Lattice/Support.lean": "19e62f803b78e583503cab5c5074f1b2b883a5ef6e282eedee409b60eecc1cfe",
}


class Table:
    """Integer masses. Entropies are represented as exp(total_mass * entropy)."""

    def __init__(self, names, weights):
        self.names, self.weights = names, weights
        self.mass = sum(weights.values())
        assert all(len(z) == len(names) and m > 0 for z, m in weights.items())

    def pick(self, z, names):
        return tuple(z[self.names.index(i)] for i in names)

    @lru_cache(None)
    def marginal(self, names):
        out = Counter()
        for z, m in self.weights.items():
            out[self.pick(z, names)] += m
        return out

    def cond(self, z, a, c):
        return Q(self.marginal(a+c)[self.pick(z, a+c)], self.marginal(c)[self.pick(z, c)])

    def exp_mean(self, ratio):
        return prod(ratio(z)**m for z, m in self.weights.items())

    def mi(self, a, b, c=""):
        return self.exp_mean(lambda z: self.cond(z, a, b+c) / self.cond(z, a, c))


def test_history():
    weights = {}
    for x, y, c, d, b, e, f in product(range(2), repeat=7):
        r = x ^ y ^ e
        a = r ^ f
        weights[x, y, c, d, r, a, b] = (3-2*e)*(3-2*f)
    p = Table("xycdrab", weights)
    assert p.mass == 512 and len(weights) == 128
    step1 = p.mi("xc", "yd") / p.mi("c", "d")
    step2 = p.mi("ca", "db") / p.mi("a", "b")
    assert step1 == step2 == 1
    gap = p.mi("xa", "yb") / p.mi("a", "b")
    strong = p.mi("x", "ydr", "c") * p.mi("y", "cr", "d")
    assert gap == (Q(5, 4)**5 * Q(3, 4)**3)**(p.mass//8)
    assert strong == (Q(3, 2)**3 * Q(1, 2))**(p.mass//4)
    assert 1 < gap <= p.mi("xca", "ydb") / p.mi("ca", "db") <= strong
    assert p.mi("x", "y") == 1 < p.mi("x", "y", "r")
    assert p.mi("xy", "ab", "cdr") == 1
    print("history: 128 positive states, weak gaps zero, endpoint gap log(2)-h2(3/8)>0")


def test_kl():
    # w is the wall, r is unobserved outside, u,v are cells and s,t their labels.
    weights = {}
    for w, r, u, v in product(range(2), range(2), range(3), range(3)):
        s, t = int(u != 2-w), int(v != 1+w)
        weights[w, r, u, v, s, t] = 1 + w + r + 3*(u == v) + 2*(u == r) + (v == w)
    p = Table("wruvst", weights)

    def refs(z):
        w, _, u, v, s, t = z
        gu = Q([1, 2+w, 3-w][u], 6) if s else Q(1, 3)
        gv = Q([3-w, 1+w, 2][v], 6) if t else Q(1, 3)
        return gu * gv

    full = p.exp_mean(lambda z: p.cond(z, "uv", "wst") / refs(z))
    chain = p.exp_mean(lambda z: p.cond(z, "u", "wst") * p.cond(z, "v", "wstu") / refs(z))
    local = p.exp_mean(lambda z: p.cond(z, "u", "wrvs") * p.cond(z, "v", "wrut") / refs(z))
    assert 1 <= full == chain < local
    assert local / full == p.mi("u", "rv", "wst") * p.mi("v", "r", "wstu")
    for a, s, e in (("u", "s", "wrv"), ("v", "t", "wru")):
        label = p.exp_mean(lambda z: p.cond(z, a, e+s) / p.cond(z, a, e))
        assert label == p.exp_mean(lambda z: 1 / p.cond(z, s, e))
        assert label < p.exp_mean(lambda z: 1 / p.cond(z, s, ""))
    ratio = p.mi("u", "v", "wst") / p.mi("u", "v")
    assert ratio == p.mi("u", "wst", "v") / p.mi("u", "wst")
    assert max(ratio, 1/ratio) <= p.mi("uv", "wst")
    print("wall: 36 positive states, conditional KL chain and binary costs exact")


def step(x, i):
    return x[:i] + (x[i]+1,) + x[i+1:]


def vertices(h):
    return product(*(range(k+1) for k in h))


def edges(h):
    return ((x, i) for x in vertices(h) for i in range(4) if x[i] < h[i])


def curl(x, i, j):
    return (((x, i), 1), ((step(x, i), j), 1), ((step(x, j), i), -1), ((x, j), -1))


def test_box(h):
    # Keep edges normal to the skin. The final 1-edge in each row stays free.
    free = {(x, i) for x, i in edges(h)
            if all(0 < x[j] < h[j] for j in range(4) if j != i)}
    tree = {(x, i) for x, i in free if i == 0 and x[0] < h[0]-1}
    assert len(tree) == prod(k-1 for k in h)
    active = free - tree
    last = 0
    for x, i in active:
        coefs = Counter()
        if i:
            faces = (((a, *x[1:]), 0, i, 1) for a in range(x[0]))
        else:
            last += 1
            faces = (((a, x[1], x[2], s), 0, 3, -1)
                     for a in range(h[0]) for s in range(x[3]))
        for z, u, v, sign in faces:
            for key, weight in curl(z, u, v):
                if key in active:
                    coefs[key] += sign*weight
        assert {k: v for k, v in coefs.items() if v} == {(x, i): 1}
    assert last == prod(k-1 for k in h[1:])
    print(f"box {h}: integer left inverse on {len(active)} coordinates, {last} last edges")


def rank_mod_two(rows):
    pivots = {}
    for row in rows:
        while row:
            col = row.bit_length()-1
            if col not in pivots:
                pivots[col] = row
                break
            row ^= pivots[col]
    return len(pivots)


def test_pin():
    # Two open half-blocks, one color, L=3. Use a connector with unit gradient response.
    h = (5, 2, 2, 2)
    tree = {(x, i) for x, i in edges(h)
            if x[i] % 3 < 2 and not any(x[j] for j in range(i+1, 4))}
    assert len(tree) == prod(k+1 for k in h)-2
    free = {e: n for n, e in enumerate(e for e in edges(h) if e not in tree)}

    def row(word):
        return {free[e]: c for e, c in word if e in free}

    def parity(coeff):
        return sum((v % 2) << k for k, v in coeff.items())

    faces = [row(curl(x, i, j)) for x in vertices(h) for i, j in combinations(range(4), 2)
             if x[i] < h[i] and x[j] < h[j]]
    # A constant jump between blocks gives a real null vector before the prediction.
    jump = {n for (x, i), n in free.items() if i == 0 and x[0] == 2}
    assert len(jump) == 27
    assert all(sum(r.get(k, 0) for k in jump) == 0 for r in faces)
    unpinned = list(map(parity, faces))
    n = len(free)
    assert rank_mod_two(unpinned) == n-1
    # Weight 1/3 for the direct path, 2/3 for the detour in direction 2.
    # Multiply the extra row by 3 before reducing modulo two.
    path = [(((a, 0, 0, 0), 0), 1) for a in range(3)]
    path += [(((a, 1, 0, 0), 0), 2) for a in range(3)]
    path += [(((0, 0, 0, 0), 1), 2), (((3, 0, 0, 0), 1), -2)]
    connector = row(path)
    assert sum(connector.get(k, 0) for k in jump) == 3
    pinned = unpinned + [parity(connector)]
    assert rank_mod_two(pinned) == n
    for mod in (2, 3, 5):
        mask = sum(1 << k for k in range(n) if k % mod)
        assert rank_mod_two(r & mask for r in pinned) == mask.bit_count()
    print(f"pin: 2 blocks, rank {n-1} -> {n}, three column restrictions verified")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ym-root", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Checks require Python without -O.")
    test_history()
    test_kl()
    test_pin()
    for h in ((2, 2, 2, 2), (3, 4, 2, 3), (5, 3, 4, 4)):
        test_box(h)
    if args.ym_root:
        for rel, expected in SOURCE.items():
            assert sha256((args.ym_root / rel).read_bytes()).hexdigest() == expected, rel
        print(f"source hashes: {len(SOURCE)} verified")


if __name__ == "__main__":
    main()
