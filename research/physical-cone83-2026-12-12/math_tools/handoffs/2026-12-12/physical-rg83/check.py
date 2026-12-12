#!/usr/bin/env python3
"""Finite algebra, combinatorics and source checks for the physical RG notes."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import cosh, exp, fsum, log, prod, sqrt
from pathlib import Path
from random import Random
import re


ROOT = Path(__file__).resolve().parent


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def thermal_check():
    # Orthogonal finite-group average, including an orbit of size three.
    orbit = [0, 0, 0, 1, 1, 2]
    p = [[Q(int(i == j), orbit.count(i)) for j in orbit] for i in orbit]
    assert multiply(p, p) == p
    for j in range(1, 6):
        # A positive Gram kernel. Projection is applied on both sides.
        u = [[Q(1 + ((13*i + 5*k + 7*i*i + j*k*k) % 17), j+k+1)
              for k in range(6)] for i in range(6)]
        k = multiply(u, list(zip(*u)))
        t = multiply(multiply(p, k), p)
        assert t == list(map(list, zip(*t)))
        for _ in range(3):
            t = multiply(t, t)
            s = multiply(t, t)
            z, z2 = trace(s), trace(multiply(s, s))
            law = [[x*x/z for x in row] for row in t]
            px = [sum(row) for row in law]
            assert sum(px) == 1
            assert all(px[i] == s[i][i]/z for i in range(len(px)))
            mi = fsum(float(a)*log(a/px[i]/px[j]) for i, row in enumerate(law)
                      for j, a in enumerate(row))
            affinity = fsum(sqrt(a*px[i]*px[j]) for i, row in enumerate(law)
                            for j, a in enumerate(row))
            assert -1e-13 <= log(z*z/z2) <= -4*log(affinity)+1e-12 <= 2*mi+2e-12
    mi = (16*log(32/17)+log(2/17))/17
    assert mi < log(1156/706) < 2*mi
    print("P3   projected trace, 15 positive kernels and a strict factor-one failure")


def information_check():
    states = list(product(range(2), repeat=4))
    rng = Random(912)
    for _ in range(12):
        weights = [rng.randrange(1, 1000) for state in states]
        law = dict(zip(states, (Q(v, sum(weights)) for v in weights)))

        def marginal(indices):
            out = defaultdict(Q)
            for state, v in law.items():
                out[tuple(state[i] for i in indices)] += v
            return out

        def entropy(*indices):
            return -fsum(float(v)*log(v) for v in marginal(indices).values())

        # A,B,C,D occupy slots 0,1,2,3 respectively.
        h = entropy
        lhs = h(0, 2)+h(1, 3)-h(0, 1, 2, 3)
        rhs = h(2)+h(3)-h(2, 3)
        for a, y, c in [(0, (1, 3), 2), (1, (2,), 3)]:
            ac = marginal((a, c))
            yc = marginal(y+(c,))
            pc = marginal((c,))
            joint = marginal((a,)+y+(c,))
            swapped = {key: ac[(key[0], key[-1])]*yc[key[1:]]/pc[(key[-1],)]
                       for key in joint}
            kl = fsum(float(v)*log(v/swapped[key]) for key, v in joint.items())
            tv = sum(abs(v-swapped[key]) for key, v in joint.items())
            ratio = max(abs(log(v/swapped[key])) for key, v in joint.items())
            assert 0 <= kl+1e-13 <= float(tv)*ratio+2e-13
            sign = {key: 1 if v > swapped[key] else -1 for key, v in joint.items()}
            exchange = Q()
            for s, v in joint.items():
                for t, w in joint.items():
                    if s[-1] == t[-1]:
                        g = sign[s]+sign[t]-sign[s[:1]+t[1:]]-sign[t[:1]+s[1:]]
                        exchange += g*v*w/pc[(s[-1],)]/2
            assert exchange == tv
            rhs += kl
        assert abs(lhs-rhs) < 1e-12
        assert h(0)+h(1)-h(0, 1) <= lhs+1e-12
    print("P4   chain rule, conditional KL and exact two-copy TV, 12 laws")


def gas_check():
    # A short label may lose one of two nearly cancelling terms when a long
    # support touches an auxiliary point but leaves the inventory untouched.
    sites = range(5)
    tiny = Q(1, 10**18)
    short = {i: [(frozenset({i, 10+i}), Q(1, 10)),
                 (frozenset({i, 20+i}), -Q(1, 10)+(i+1)*tiny)] for i in sites}
    flags = frozenset(sites)
    spans = [frozenset({0, 1, 12}), frozenset({2, 13, 4}),
             frozenset({1, 3, 24}), frozenset({0, 13})]
    longs = [(s, Q((-1)**i, 10**(60+17*i))) for i, s in enumerate(spans)]
    labels = [(s, a, None) for choices in short.values() for s, a in choices]
    labels += [(s, a, i) for i, (s, a) in enumerate(longs)]
    contributions = defaultdict(Q)

    def count(used, value, longset):
        if flags <= used:
            contributions[longset] += value
            return
        nxt = min(flags-used)
        for support, a, idx in labels:
            if nxt in support and used.isdisjoint(support):
                count(used | support, value*a, longset if idx is None else longset | {idx})

    count(frozenset(), Q(1), frozenset())
    gi = {i: sum(a for s, a in short[i]) for i in sites}
    denominator = prod(gi.values())
    assert contributions[frozenset()] == denominator > 0
    # Exhaustive check of the charge to affected components only.
    for ids, value in contributions.items():
        touched = frozenset().union(*(longs[i][0] for i in ids))
        affected = [i for i in sites if any(touched & s for s, a in short[i])]
        cost = prod(abs(longs[i][1]) for i in ids)
        cost *= prod((1+sum(abs(a) for s, a in short[j]))/gi[j] for j in affected)
        assert abs(value/denominator) <= cost
    assert abs(contributions[frozenset({0})]/denominator) > 10**40*abs(longs[0][1])
    assert abs(sum(contributions.values())/denominator - 1) < Q(1, 10**7)
    print(f"P10  exact signed covers, {len(contributions)} long-label patterns")


def radial_projection(v, side):
    # Exact nearest integer, ties towards +infinity. Use twice-centred integers.
    delta = max(abs(2*t-side) for t in v)
    return tuple(((side+1)*delta + side*(2*t-side))//(2*delta) for t in v)


def skin_path(p, q, side):
    def face(v):
        return next(i for i, t in enumerate(v) if t in (0, side))

    i, j = face(p), face(q)
    assert i != j or p[i] == q[i]
    # Move in face i toward the hinge, then change the i-coordinate in face j.
    path = [p]
    for m in [k for k in range(4) if k != i]+[i]:
        u = list(path[-1])
        while u[m] != q[m]:
            u[m] += 1 if u[m] < q[m] else -1
            path.append(tuple(u))
    return path


def radial_check():
    cases = 0
    for side, k in [(10, 1), (11, 1), (21, 2), (140001, 14000)]:
        def depth(v):
            return min(min(v), side-max(v))

        if k == 1:
            points = product(range(side+1), repeat=4)
        else:
            rng = Random(770+side)
            cut = [0, 1, k-1, k, k+1, side//2, side-k, side-k+1, side-1, side]
            points = (tuple(rng.choice(cut) for i in range(4)) for j in range(3500))
        for v in points:
            if depth(v) > k:
                continue
            p = radial_projection(v, side)
            assert depth(p) == 0
            assert depth(v) or p == v
            for i in range(4):
                w = v[:i]+(v[i]+1,)+v[i+1:]
                if not 0 <= depth(w) <= k:
                    continue
                q = radial_projection(w, side)
                assert max(map(lambda pair: abs(pair[0]-pair[1]), zip(p, q))) <= 4
                path = skin_path(p, q, side)
                assert path[-1] == q and len(path) <= 17
                assert all(depth(point) == 0 for point in path)
                if depth(v) == depth(w) == 0:
                    assert path == [v, w]
                cases += 1
    print(f"P5   rounded skin projection and hinge paths, {cases} edges")


def chessboard_check():
    # A binary periodic Markov field, split at every second lattice station.
    # The reflection-covariant noisy observable sees a three-site patch.
    m = [[3, 2], [2, 5]]

    def cell(marked):
        return [[sum(m[i][k]*m[k][j]*(7+marked*2*(i+j+k+1))
                     for k in range(2)) for j in range(2)] for i in range(2)]

    blocks = [cell(0), cell(1)]
    for n in [4, 6, 8]:
        z = {}
        for word in product([0, 1], repeat=n):
            a = [[1, 0], [0, 1]]
            for i in word:
                a = multiply(a, blocks[i])
            z[word] = trace(a)
        for word, val in z.items():
            c = sum(word)
            assert val**n <= z[(1,)*n]**c*z[(0,)*n]**(n-c)
    print("P15  all 336 occupancy patterns with noisy reflected tests")


def rank(rows):
    work = [[Q(v) for v in row] for row in rows]
    r = 0
    for j in range(len(work[0])):
        pivot = next((i for i in range(r, len(work)) if work[i][j]), None)
        if pivot is None:
            continue
        work[r], work[pivot] = work[pivot], work[r]
        x = work[r][j]
        work[r] = [a/x for a in work[r]]
        for i in range(r+1, len(work)):
            x = work[i][j]
            if x:
                work[i] = [a-x*b for a, b in zip(work[i], work[r])]
        r += 1
    return r


def pin_check():
    # Linear abelian test on a 6-by-6 torus: every pin is an average of root
    # paths, not one retained bond. The gradient identity gives full rank.
    n = 6
    keys = []
    for x, y, axis in product(range(n), range(n), range(2)):
        tree = (axis == 0 and x % 3 < 2 and y % 3 == 0) or (axis == 1 and y % 3 < 2)
        if not tree:
            keys.append((x, y, axis))
    index = {edge: i for i, edge in enumerate(keys)}

    def walk(root, path):
        v, row = list(root), [0]*len(keys)
        for step in path:
            j = abs(step)-1
            if step < 0:
                v[j] = (v[j]-1) % n
            key = (*v, j)
            if key in index:
                row[index[key]] += 1 if step > 0 else -1
            if step > 0:
                v[j] = (v[j]+1) % n
        return row

    curls = [walk(root, [1, 2, -1, -2]) for root in product(range(n), repeat=2)]
    pins = []
    for root in product((0, 3), repeat=2):
        for axis in (1, 2):
            paths = []
            for off in product((-1, 0, 1), repeat=2):
                outward = [i*s for i, s in enumerate(off, start=1) if s]
                path = outward+[axis]*3+[-x for x in reversed(outward)]
                paths.append(walk(root, path))
            pins.append([sum(v) for v in zip(*paths)])
    assert len(keys) == 40 and rank(curls) == 35 and rank(curls+pins) == len(keys)
    print("P20  finite tree gauge rank 35 -> 40 after averaged root pins")


def mixed_check():
    # tridiagonal Hessian 3I - first-neighbour adjacency
    theta = 0.5
    assert 2*(cosh(theta)-1) < 0.5
    det = [1, 3]
    for size in range(2, 81):
        det.append(3*det[-1]-det[-2])
        cov = Q(1, det[size])
        assert cov <= 2*exp(-theta*(size-1))
        # Two-column exchange gives the full alternating mixed difference.
        def log_z(i, j):
            return ((i*i+j*j)*det[size-1]+2*i*j)*cov/2

        assert log_z(1, 1)+log_z(-1, -1)-log_z(1, -1)-log_z(-1, 1) == 4*cov
    print("P22  covariance and swap differences, tridiagonal lengths 2..80")


def margins():
    ra, rg, d, h, degree, nbound, bh = 5, 35, 60, 40, 2, 66, 21
    assert 2*Q(3, 5) > Q(11, 10) > 1
    assert Q(1, 2) < Q(3, 5) < Q(7, 10) < 1
    assert degree+Q(1, 4) < 3
    assert degree+3*4 < 16
    assert 16+3 < bh < rg < h < d
    assert d+degree < nbound
    assert d-11 > 4 and 3 + 2*(ra-11) < 0
    assert ra > 4
    print("scale checks   repair, activity cost, cutoff, collars and covariance")


def source_check(path):
    """Check the original Lean sources only if the caller supplies a checkout."""
    base = path if (path/"Gauge").is_dir() else path/"YM"
    lines = (ROOT/"sources.sha256").read_text().splitlines()
    for line in lines:
        expected, name = line.split(None, 1)
        target = base/name
        assert sha256(target.read_bytes()).hexdigest() == expected, target
    anchors = {
        "Independent/ConstructionRun": {14:"constructionRun", 17:"R2I.Funded",
                                         30:"fundedRun", 31:"choose"},
        "R2I/Campaign/Accepted": {60:"structure Funded", 72:"Poetry R.family.path.levels"},
        "FullVolume/Cross": {46:"makes", 53:"def family"},
        "Source/Construction": {38:"C.path.β N p N", 45:"wilson : C.path.Selected"},
        "OPE/Therm/Request": {13:"track", 14:"strip", 15:"strain", 17:"pedestal",
                              18:"jobs", 26:"structure Poetry"},
        "RG/History": {81:"monitor", 85:"forcedAllowance", 120:"BlockControl",
                       179:"eval", 223:"Transfer", 234:"Selected", 242:"partition_eq"},
        "RG/Block": {49:"likelihood", 68:"noise", 71:"density", 123:"chosen"},
        "RG/Activities": {54:"eligible", 102:"KBound", 114:"admissible", 129:"gas"},
        "RG/Masks": {34:"flags", 108:"UsesFinal.allReads", 164:"supBounds"},
        "RG/PathActions": {161:"metric_zero", 210:"kept", 218:"clipped", 241:"inChannels"},
        "RG/Patch": {109:"usesMin", 114:"score", 159:"bondCost", 182:"Branches"},
    }
    for name, hits in anchors.items():
        raw = (base/(name+".lean")).read_text().splitlines()
        for line, expected in hits.items():
            assert expected in raw[line-1], (name, line)
    print(f"October check  {len(lines)} files, {sum(map(len,anchors.values()))} source anchors")


def document_check():
    tags = []
    for path in ROOT.glob("*.md"):
        text = path.read_text()
        assert text.count(r"\[") == text.count(r"\]"), path.name
        assert text.count(r"\(") == text.count(r"\)"), path.name
        tags.extend(int(i) for i in re.findall(r"\\tag\{P(\d+)\}", text))
        for name in re.findall(r"\]\(([^/().]+\.md)\)", text):
            assert (ROOT/name).is_file(), name
    assert sorted(tags) == list(range(1, 26)), tags
    print("notes           P1..P25 with local links")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--october", type=Path, help="root of the October checkout")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O to keep assertions active.")
    thermal_check()
    information_check()
    gas_check()
    radial_check()
    chessboard_check()
    pin_check()
    mixed_check()
    margins()
    document_check()
    if args.october:
        source_check(args.october)
    print("physical-rg83   OK")


if __name__ == "__main__":
    main()

