"""Exact finite checks for the UV argument. The default run is entirely local."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from math import prod
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
COMMIT = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"


def check_sources(source_root):
    manifest = json.loads((HERE / "sources.json").read_text(encoding="utf-8"))
    document = (HERE / "README.md").read_text(encoding="utf-8")
    assert manifest["commit"] == COMMIT
    refs = manifest["references"]
    labels = set(re.findall(r"\]\[([a-z]+)\]", document))
    assert labels == set(refs) | {"oct"}
    base = manifest["repository"]
    assert f"[oct]: {base}/tree/{COMMIT}" in document
    files = {}
    for label, ref in refs.items():
        name, i, j = ref["file"], ref["first"], ref["last"]
        assert name.startswith("YM/") and ".." not in Path(name).parts
        expected = f"[{label}]: {base}/blob/{COMMIT}/{name}#L{i}-L{j}"
        assert document.count(expected) == 1, label
        assert 1 <= i <= j
        assert re.fullmatch("[a-f0-9]{64}", ref["sha256"])
        if source_root:
            if name not in files:
                files[name] = (source_root / name).read_bytes()
            blob = files[name]
            assert hashlib.sha256(blob).hexdigest() == ref["sha256"], name
            assert j <= len(blob.splitlines()), name
    print(f"references {len(refs)} linked")
    if source_root:
        print(f"October source files {len(files)} full SHA-256 matches")


# Entries are integers. Insertions act on oriented edges and need not be symmetric.
I = ((1, 0), (0, 1))
T = ((3, 1), (1, 3))
OBS = (((1, 4), (-2, 3)), ((-2, 1), (5, 0)), ((1, 1), (1, 1)))


def matmul(X, Y):
    return tuple(tuple(sum(a*b for a, b in zip(row, col)) for col in zip(*Y)) for row in X)


def transpose(X):
    return tuple(zip(*X))


def add(X, Y, scale=1):
    return tuple(tuple(a + scale*b for a, b in zip(row, col)) for row, col in zip(X, Y))


def trace_chain(*args):
    X = I
    for Y in args:
        X = matmul(X, Y)
    return X[0][0] + X[1][1]


def block_data(size, h):
    powers = [I]
    for _ in range(size):
        powers.append(matmul(T, powers[-1]))
    bands = []
    for observable in OBS:
        B = tuple(tuple(a*b for a, b in zip(row, col)) for row, col in zip(T, observable))
        Y = add(matmul(B, powers[h]), matmul(powers[h], B), -1)
        assert trace_chain(Y, powers[size-h-1]) == 0
        bands.append(Y)
    return powers, bands


def gram(powers, A, B, h, i, j):
    # Each band runs from 1 to 2+h before shifting, the left copy is reflected.
    size = len(powers) - 1
    near = 2+i+j
    far = size-2*(2+h)-i-j
    assert near >= 0 and far >= 0
    return trace_chain(transpose(A), powers[near], B, powers[far])


def enumerated_gram():
    size, h = 12, 1
    powers, bands = block_data(size, h)
    raw, total = defaultdict(int), 0
    for x in product(range(2), repeat=size):
        weight = prod(T[x[i-1]][x[i]] for i in range(size))
        total += weight

        def read(k, t, sign):
            def edge(r):
                return OBS[k][x[sign*r]][x[sign*(r+1)]]
            return edge(1+t)-edge(1+t+h)

        for k, l, i, j in product(range(2), repeat=4):
            raw[k, l, i, j] += weight*read(k, i, -1)*read(l, j, 1)
    assert total == trace_chain(powers[size])
    for (k, l, i, j), numerator in raw.items():
        assert gram(powers, bands[k], bands[l], h, i, j) == numerator
    print(f"oriented reflection {len(raw)} entries checked on {2**size} paths")


def convexity():
    # Physical P=12 and a=1/3. Centers of the time differences land at +/-P/4.
    size, h, m = 36, 3, 6
    assert (1+2+h)+2*m == size//2
    assert 2+h+m < size//2
    powers, (A, B, zero) = block_data(size, h)
    assert zero == ((0, 0), (0, 0))
    assert A != transpose(A)
    curves = []
    for V in (A, B, zero, add(A, B), add(A, B, -3)):
        vals = [gram(powers, V, V, h, j, j) for j in range(m+1)]
        for j in range(1, m):
            assert vals[j] == gram(powers, V, V, h, j-1, j+1)
        curves.append(vals)
    # For V=A+iB the two imaginary cross terms cancel exactly.
    for j in range(m+1):
        assert gram(powers, A, B, h, j, j) == gram(powers, B, A, h, j, j)
    curves.append([u+v for u, v in zip(*curves[:2])])
    for vals in curves:
        assert all(v >= 0 for v in vals)
        for j in range(1, m):
            assert vals[j]**2 <= vals[j-1]*vals[j+1]
            assert vals[j]**m <= vals[0]**(m-j)*vals[m]**j
    assert all(x == 0 for x in curves[2])
    # The first oriented observable has only the winding contribution.
    # Convexity does not imply monotonic decay at a finite period.
    assert curves[0][0] > 0
    assert all(y == 4*x for x, y in zip(curves[0], curves[0][1:]))
    assert curves[1][0] > curves[1][-1] > 0
    print(f"reflection log convexity {len(curves)} curves, {m-1} interior points each")


def nested_tiles():
    large, small, count = 81, 3, 4
    side = large*count
    anchors = [(3, 0, 0, 2), (143, 7, 13, 15), (16, 175, 6, 65), (165, 165, 10, 47)]
    assert 6*small*len(anchors) < large and large % small == 0
    for i, a in enumerate(anchors):
        for b in anchors[:i]:
            assert max(min(abs(x-y), side-abs(x-y)) for x, y in zip(a, b)) > large
    origins = []
    for col in zip(*anchors):
        allowed = [s for s in range(large)
                   if all(3*small <= (x-s) % large < large-3*small for x in col)]
        assert len(allowed) >= large-6*small*len(anchors)
        origins.append(allowed[0])
    labels = {tuple(((x-s) % side)//large for x, s in zip(a, origins)) for a in anchors}
    assert len(labels) == len(anchors)
    assert any(len({x % small for x in col}) > 1 for col in zip(*anchors))
    print(f"independent tiling offsets {origins} place {len(labels)} distinct cells")


def conditional_noise():
    # Neighboring edges share vertex tags, so only site-disjoint factors split.
    law = defaultdict(Q)
    for tags in product((-1, 1), repeat=4):
        pred = tuple(1 if x+y > 0 else -1 for x, y in zip(tags, tags[1:]))
        for noise in product((-1, 1), repeat=3):
            prob = Q(prod(3 if z == 1 else 1 for z in noise), 16*4**3)
            law[tuple(x*y for x, y in zip(pred, noise))] += prob
    assert sum(law.values()) == 1

    def mass(**events):
        return sum(v for x, v in law.items() if all(x[int(i)] == y for i, y in events.items()))

    for x, y in product((-1, 1), repeat=2):
        assert mass(**{"0": x, "2": y}) == mass(**{"0": x})*mass(**{"2": y})
    assert mass(**{"0": 1, "1": 1}) != mass(**{"0": 1})*mass(**{"1": 1})
    density = max(law.values()) * 2**3
    assert density <= Q(3, 2)**3
    print(f"conditional kernel total mass 1, maximal Haar density {density}")



def pullback_pairing():
    # At 12 sites, choose independent conditional vertex tags with success
    # probabilities p_i(x) = 1/4 or 3/4. A bond predicts the AND of its tags.
    # Independent final bond signs have mean 1/2. Work in units of 1/256.
    size, totals = 12, defaultdict(int)
    for x in product(range(2), repeat=size):
        weight = prod(T[x[i-1]][x[i]] for i in range(size))
        p = [1+2*bit for bit in x]  # numerator with denominator 4

        def endpoints(i):
            return {i % size, (i+1) % size}

        def probability(edges):
            touched = set().union(*(endpoints(i) for i in edges))
            return prod(p[j] for j in touched)*4**(4-len(touched))

        def projected(i, j):
            # 256 E[V_i V_j | x], with distinct i and j.
            return probability([i, j]) - (probability([i])+probability([j]))//2 + 64

        def separate(i, j):
            # 256 E[V_i | x] E[V_j | x].
            return (probability([i])//16-8)*(probability([j])//16-8)

        totals["overlap"] += weight*(projected(1, 2)-separate(1, 2))
        for s in (0, 2):
            for kind, evaluate in enumerate((projected, separate)):
                value = sum((-1)**(i+j)*evaluate(-2-i, 1+s+j)
                            for i, j in product(range(2), repeat=2))
                totals[s, kind] += weight*value
    assert totals["overlap"] > 0
    for s in (0, 2):
        assert totals[s, 0] == totals[s, 1] > 0
    print("pullback and pushed reflection pairings agree at 0,2 with overlap correction positive")


def matrix_remainder():
    # Four fixed indices, two independently amplified label slots.
    # lambda = j^2 log(3), columnLogs = j log(3), delta = 3^(-j^2).
    bounds = []
    for j in (5, 6, 7, 8):
        v = [3**j, -3**j]
        w = [3**j, 2*3**j]
        coeff = [a*b for a, b in product(v, w)]
        delta = Q(1, 3**(j*j))
        direction = (1, 2, 1, 2)
        defect = sum(coeff[i]*coeff[l]*(delta*int(i == l)-direction[i]*direction[l])
                     for i, l in product(range(4), repeat=2))
        bound = 10*Q(3)**(4*j-j*j)
        assert defect == delta*sum(t*t for t in coeff) == bound
        bounds.append(bound)
    assert all(y < x for x, y in zip(bounds, bounds[1:]))
    print(f"fixed four-coordinate remainder decreases from {bounds[0]} to {bounds[-1]}")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(v, w):
    return tuple(v[i-2]*w[i-1] - v[i-1]*w[i-2] for i in range(3))


def quat(v):
    r = dot(v, v)
    return (Q(1-r, 1+r), tuple(Q(2*t, 1+r) for t in v))


def inv(q):
    return (q[0], tuple(-x for x in q[1]))


def mul(p, q):
    a, v = p
    b, w = q
    return (a*b-dot(v, w), tuple(a*y+b*x+z for x, y, z in zip(v, w, cross(v, w))))


def su2_traces():
    points = [quat(v) for v in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1),
                                (2, 3, 4), (-1, 2, -5))]
    for p, q, r in product(points, repeat=3):
        a, x = p
        b, y = q
        c, z = r
        assert mul(p, inv(p)) == points[0]
        assert 2*a*b == mul(p, q)[0] + mul(p, inv(q))[0]
        triple = a*b*c - c*dot(x, y) - b*dot(x, z) - a*dot(y, z) - dot(cross(x, y), z)
        assert mul(mul(p, q), r)[0] == triple
        assert mul(mul(r, p), inv(r))[0] == a
    assert mul(mul(points[1], points[2]), points[3])[0] == -1
    print(f"SU(2) trace relations {len(points)**3} rational triples")


def tiny_time_shifts():
    # z=x^27 and the four shifts 0,1/27,2/27,3/27 give a Vandermonde basis.
    x = [Q(1, 3), Q(1, 2), Q(2, 3), Q(6, 7)]
    z = [u**27 for u in x]
    c = Q(5, 6)**54
    weights = [1, 1, 1, Q(1, 10**8)]
    scores = [w*(e**2-c)*(1-e)**2 for w, e in zip(weights, z)]
    assert all(sum(y*u**(2*j) for y, u in zip(scores, x)) < 0 for j in range(4))
    for i in range(4):
        def select(t):
            return prod((t-u)/(x[i]-u) for j, u in enumerate(x) if i != j)
        assert [select(t) for t in x] == [int(i == j) for j in range(4)]
        score = sum(y*select(t)**2 for y, t in zip(scores, x))
        assert (score > 0) == (i == 3)
    print("tiny shifts isolate a low mode missed by all four diagonal inequalities")



def compressed_moments():
    # A delayed low-energy word contributes only after several faster words.
    # Shift j is a_2 - a_{2+j} on the exact model scale a_i = 3^-i.
    r, horizon = 3, 15
    D = 3**(r+1)
    shifts = [D//9-D//(3**(j+2)) for j in range(r)]
    assert shifts[0] == 0 and all(u % 2 == 0 for u in shifts)
    fast, slow, c = Q(47, 48), Q(107, 108), Q(1, 8)
    assert fast**(2*D) < c < slow**(2*D)

    def entry(i, s):
        root = fast if i < 12 else slow
        z = root**D
        w = (1-z)**2
        return Q(1, 2**i)*w*root**s/(1+w*(1+z**4))

    def matrix(n, M):
        return [[sum(entry(i, 2*n*D+s+t) for i in range(1, M+1))
                 for t in shifts] for s in shifts]

    def quadratic(A, v):
        return sum(v[i]*v[j]*A[i][j] for i, j in product(range(len(v)), repeat=2))

    M = ((r+1)**4-1).bit_length()  # ceil(4 log2(r+1))
    G = [matrix(n, horizon) for n in (0, 1)]
    H = [matrix(n, M) for n in (0, 1)]
    for n, j, l in product(range(2), range(r), range(r)):
        assert 0 <= G[n][j][l]-H[n][j][l] <= Q(1, 2**M)
    assert G[1][0][0] < c*G[0][0][0]
    detect = [-fast**shifts[1], 1, 0]
    assert quadratic(G[1], detect) > c*quadratic(G[0], detect)
    assert quadratic(H[0], detect) == quadratic(H[1], detect) == 0

    def ratio(pair, u):
        return quadratic(pair[1], u)/(quadratic(pair[0], u)+Q(dot(u, u), len(u)))

    assert ratio(G, detect) > ratio(G, detect[:2])
    for u in product((-1, 0, 1), repeat=r):
        if any(u):
            assert 0 <= ratio(G, u) <= 1
            assert abs(ratio(G, u)-ratio(H, u)) <= Q(2*r*r, 2**M)
    print("compressed weighted moments detect the delayed mode and obey the truncation bound")


def counterexamples():
    # Slow diagonals can miss every fixed-volume limit.
    for p in (4, 8, 16, 32, 64):
        u = lambda n: Q(3)**min(0, n-p)
        assert u(p) == 1 and u(2*p) == 1 and u(1) == Q(1, 3**(p-1))
    # Positive reversible thermal curves lose the fast rate after a tiny admixture.
    eps = Q(1, 10**5)
    for p in (8, 16, 32, 64):
        fast = lambda s: Q(1, 4)**s+Q(1, 4)**(p-s)
        slow = lambda s: Q(1, 2)**s+Q(1, 2)**(p-s)
        assert all(eps*slow(s) <= 2*eps for s in range(p+1))
    assert eps*slow(p//2) > fast(p//2)
    # Independent bounds on two diagonal entries fail on their difference.
    c, lo, hi, eta = Q(1, 4), Q(9, 16), Q(1, 16), Q(1, 10)
    assert eta**2*lo+hi < c*(eta**2+1)
    assert lo*(2*eta)**2 > c*(2*eta)**2
    print("three quantifier and spectral counterexamples verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, help="path to the fixed October Lean source tree")
    args = parser.parse_args()
    check_sources(args.source_root)
    enumerated_gram()
    convexity()
    nested_tiles()
    conditional_noise()
    pullback_pairing()
    matrix_remainder()
    su2_traces()
    tiny_time_shifts()
    compressed_moments()
    counterexamples()
    print("PASS   finite examples only, no infrared estimate proved")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active")
    main()
