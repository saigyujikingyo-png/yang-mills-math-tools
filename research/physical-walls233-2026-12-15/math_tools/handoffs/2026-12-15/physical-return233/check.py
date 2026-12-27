"""RTR233 finite audits. Standard library only. No production samples or downloads."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, prod
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = "leanprover/lean4:v4.32.0"
    env = os.environ.copy()
    if (root / "lean-toolchain").is_file():
        assert (root / "lean-toolchain").read_text().strip() == release
        libraries = sorted((root / ".lake/packages").glob("*/.lake/build/lib/lean"))
        if libraries:
            env["LEAN_PATH"] = os.pathsep.join(map(str, libraries))
    if not env.get("LEAN_PATH"):
        raise RuntimeError("Set VERIFIED_CORE or LEAN_PATH to a prebuilt Mathlib tree.")
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Return233\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Return233\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 43
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)
    print("Lean 4.32.0 未引入额外公理", len(proofs))


def thermal():
    counts = Counter()
    for l in range(32, 500):
        for h in range(1, l//32+1):
            q = 4*(l//(4*h))
            a = q//2
            p = 2*((l+2*h-1)//(2*h))+8
            theta = F(p, 2*p-q)
            assert F(1, 2) <= theta <= 1 and (1-theta)/a+theta/p == F(1, q)
            assert q*h <= l and a*h >= F(l, 4) and F(q, q-1)*(l-h) >= l
            counts["弧长取整"] += 1
    for k in (1, 2, 7, 19, 79):
        for K in (64*k, 1024*k+4, 10**12*k):
            for r, x, y, z in product((1, 3, 4, 5, 16, 20*k, 32*k, K), repeat=4):
                if not r <= x <= y <= z or r == K:
                    continue
                sides = (r, x, y, z)
                B = y*z+F(x*y*z, r**3)
                rows = (r*z+F(r*y*z, x**3),
                        r*x+F(r*x*z, y**3),
                        F(r*x*y, K)+F(r*x*y, z**3))
                for i in range(1, 4):
                    if sides[i] == K:
                        continue
                    t = sides[i]
                    a, b, c = sorted((K,)*i + sides[i+1:])
                    price = (b*c+F(a*b*c, t**3))*F(prod(sides[:i]), K**i)
                    assert price == rows[i-1] <= B
                    counts["放长轴"] += 1
                if r >= 16 and r % 4 == 0:
                    short = 4*(r//16)
                    assert short*8 >= r and y*z+F(x*y*z, short**3) <= 512*B
                    counts["吸收"] += 1
    print("RTR3–10", dict(counts))


def matrix_mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def arc_bounds():
    # Integer, symmetric, positive entries, strictly diagonally dominant.
    counts = Counter()
    for t, perron, lam in (([[4, 2], [2, 7]], [1, 2], 8),
                           ([[11, 2, 3], [2, 14, 6], [3, 6, 19]], [1, 2, 3], 24)):
        n = len(t)
        for i in range(n):
            assert sum(u*v for u, v in zip(t[i], perron)) == perron[i]*lam
            assert 2*t[i][i] > sum(t[i])
            assert all(t[i][j] == t[j][i] > 0 for j in range(n))
        powers = [None, t]
        for _ in range(2, 24):
            powers.append(matrix_mul(powers[-1], t))
        for h in range(1, 4 if n == 2 else 3):
            paths = list(product(range(n), repeat=h+1))
            for length in (2*h, 2*h+1, 2*h+7, 23):
                Z = sum(powers[length][i][i] for i in range(n))
                def mass(path, l):
                    return (prod(t[i][j] for i, j in zip(path, path[1:]))
                            * powers[l-h][path[-1]][path[0]])
                weights = [(mass(path, length), mass(path, 2*h)) for path in paths]
                assert sum(u for u, _ in weights) == Z
                # For longer lists include all cylinders of endpoint pairs,
                # full paths, and mixed events crossing the reflection seam.
                if len(paths) <= 10:
                    events = range(1 << len(paths))
                else:
                    events = {0, (1 << len(paths))-1}
                    events.update(1 << j for j in range(len(paths)))
                    events.update(sum(1 << j for j, path in enumerate(paths)
                                      if path[0] == u and path[-1] == v)
                                  for u, v in product(range(n), repeat=2))
                    events.update(sum(1 << j for j in range(len(paths)) if (j*a)%37 < b)
                                  for a in range(1, 37) for b in range(1, 30, 3))
                for mask in events:
                    p = q = 0
                    for j, (a, b) in enumerate(weights):
                        if mask & (1 << j):
                            p += a
                            q += b
                    assert p*p*lam**(2*h) <= Z*Z*q
                    counts["弧事件"] += 1
    print("RTR13", dict(counts))


def redraw(raw, size, counts):
    """Exact law of an F call from (value, raw weight) -> probability."""
    law = Counter()
    assert sum(raw.values()) == 1
    z = sum(w*p for (_, w), p in raw.items())
    for pool in product(raw.items(), repeat=size):
        prob = prod(p for _, p in pool)
        total = sum(w for (_, w), _ in pool)
        for (x, w), _ in pool:
            mass = prob*w/total
            assert mass*(total/size)/z == prob*w/(size*z)
            law[x, total/size] += mass
            counts["F 入选槽"] += 1
    assert sum(law.values()) == 1
    original = Counter()
    projected = Counter()
    for (x, w), p in raw.items():
        original[x] += w*p
    for (x, j), p in law.items():
        projected[x] += j*p
    assert original == projected
    deficit = sum(p*max(1-j/z, 0) for (_, j), p in law.items())
    assert 2*deficit == sum(p*abs(1-j/z) for (_, j), p in law.items())
    assert sum(p for (_, j), p in law.items() if 2*j < z) <= 2*deficit
    for A in (F(1), F(6, 5), F(2), F(3)):
        tail = sum(p*w/z for (_, w), p in raw.items() if w/z > A)
        assert max(0, deficit-tail)**2 <= A/size
        lower = sum(p*j/z for (_, j), p in law.items() if j/z > 2*A)
        rhs = sum(p*w/z for (_, w), p in raw.items() if w/z > size*A)
        assert lower <= rhs+1/A
        counts["RTR16"] += 1
    return law


def inverse_pool(p0, child, f, size, counts):
    """Q0 and J may be random even after conditioning on the reported segment."""
    base, q = Counter(), Counter()
    for (a, l), p in p0.items():
        base[a] += l*p
    assert sum(base.values()) == 1 and sum(base[a]*f[a] for a in base) == 1
    slot = Counter()
    for a in base:
        assert sum(child[a].values()) == 1
        q[a] = sum(j*p for j, p in child[a].items())
    Z = sum(base[a]*q[a] for a in base)
    for (a, l), p in p0.items():
        for j, u in child[a].items():
            slot[a, l, j] += p*u
    assert sum(p*l*j for (_, l, j), p in slot.items()) == Z
    result, star, ordinary = Counter(), Counter(), Counter()
    for pool in product(slot.items(), repeat=size):
        prob = prod(p for _, p in pool)
        total = sum(l*j for (_, l, j), _ in pool)
        for (a, l, j), _ in pool:
            mass = prob*l*j/total
            L = total/(size*j)
            tilted = mass*L*f[a]
            assert tilted == prob*l*f[a]/size
            rest = (total-l*j)/(size*Z)
            assert L*f[a] == f[a]/(q[a]/Z)*rest*q[a]/j + l*f[a]/size
            result[a, L] += mass
            star[a, j] += tilted
            ordinary[a] += mass
            counts["Q 入选槽"] += 1
    assert sum(ordinary.values()) == sum(star.values()) == 1
    for a in base:
        assert sum(p*l for (x, l), p in result.items() if x == a) == base[a]
        for j, prob in child[a].items():
            assert star[a, j] == base[a]*f[a]*prob
            counts["普通低尾律"] += 1
    return result


def exact_pools():
    counts = Counter()
    binary = range(2)
    p0 = {(0, F(2)): F(1, 4), (1, F(2, 3)): F(3, 4)}
    child, exact = {}, {}
    for a in binary:
        raw = {(i, F((2*a+1)*(2*i+1))): F(1, 2) for i in binary}
        exact[a] = sum(w*p for (_, w), p in raw.items())
        for n in (1, 2, 5, 10):
            law = redraw(raw, n, counts)
            if n == 2:
                child[a] = Counter()
                for (_, j), p in law.items():
                    child[a][j] += p
                assert sum(p/j for j, p in child[a].items()) > 1/exact[a]
    f = [F(7, 4), F(1, 4)]
    for n in (1, 2, 3):
        out = inverse_pool(p0, child, f, n, counts)
        if n == 2:
            q = out
    # A second Q with a random inverse weight conditional on each segment.
    next_child = {0: {F(1): F(1, 3), F(5): F(2, 3)},
                  1: {F(2): F(2, 5), F(9): F(3, 5)}}
    q2 = inverse_pool(q, next_child, [F(4, 3), F(2, 3)], 2, counts)
    assert sum(p for (a, _), p in q2.items() if a == 1) != F(1, 2)

    # New lines a,b and inner child x. The law of the c boundary is genuine.
    sides = list(product(binary, repeat=2))
    table = {(c, a, b, x): F(1+7*(c == a)+3*(b == x)+13*(a == b == x)
                                   +2*(c == x)) for c, a, b, x in product(binary, repeat=4)}
    total = sum(table.values())
    true_a = [sum(t for (_, v, _, _), t in table.items() if v == i)*2/total for i in binary]
    true_b = [sum(t for (_, _, v, _), t in table.items() if v == i)*2/total for i in binary]
    starA, starB = Counter(), Counter()
    for c in binary:
        z = sum(table[c, a, b, x] for a, b in sides for x in binary)/8
        zc = 8*z/total
        result = Counter()
        for a, b in sides:
            raw = {(x, table[c, a, b, x]): F(1, 2) for x in binary}
            inner = redraw(raw, 2, counts)
            z_ab = sum(w*p for (_, w), p in raw.items())
            ratio = z_ab/z/(true_a[a]*true_b[b])
            for (i, l), u in q.items():
                if i != a:
                    continue
                for (j, r), v in q.items():
                    if j != b:
                        continue
                    for (x, J), prob in inner.items():
                        weight = l*r*J
                        assert weight/z == ratio*(l*true_a[a])*(r*true_b[b])*(J/z_ab)
                        mass = u*v*prob*weight
                        result[a, b, x] += mass
                        starA[a, l] += zc*mass/z
                        starB[b, r] += zc*mass/z
                        counts["两段含子积分"] += 1
        assert sum(result.values()) == z
        assert all(result[a, b, x] == table[c, a, b, x]/8 for a, b in sides for x in binary)
    for (i, l), p in q.items():
        assert starA[i, l] == p*l*true_a[i]
        assert starB[i, l] == p*l*true_b[i]
        counts["原边界平均后逆权"] += 2
    print("RTR15–20、24–27", dict(counts))


def face_weights():
    counts = Counter()
    for beta in (F(1, 5), F(1), F(5, 2), F(13, 3)):
        for M in (16, 471, 100000):
            d = max(ceil(12*beta), (8*M-1).bit_length(), 4)-1
            for x in range(13):
                z = x*beta/6
                a = head = F(1)
                for i in range(1, d+1):
                    a *= z/i
                    head += a
                via_random = via_series = head
                for j in range(20):
                    a *= z/(d+1+j)
                    tail = 2**(j+1)*a
                    assert 0 <= tail <= F(1, 2**d * 3**j)
                    assert 1 <= head+tail <= head*(1+F(1, 4*M))
                    via_series += a
                    via_random += F(1, 2**(j+1))*tail
                    assert via_series == via_random
                    counts["正尾"] += 1
    for i in range(17):
        z = F(-i, 16)
        a = head = F(1)
        for j in range(1, 9):
            a *= z/j
            head += a
        for j in range(50):
            a *= z/(9+j)
            assert head+2**(j+1)*a > F(1, 4)
            counts["负参补偿"] += 1
    print("RTR21", dict(counts))


def geometry():
    counts = Counter()
    for side in (3, 4, 5, 7, 8, 9, 12, 16, 23, 32):
        shape = (side, side, 2, 3)
        pins = [(0, False)]
        if side % 4 == 0:
            pins += [(side//4, False), (side//4, True)]
        for pinned, omit in pins:
            for cut in (2, 3):
                owner, boundary = {}, {}

                def mark(family, label):
                    for key in family:
                        assert key not in owner
                        owner[key] = label

                def line(axis, fixed, low, high, first):
                    assert 0 <= low < high <= side
                    pieces = min(high-low, cut)
                    for part in range(pieces):
                        l = low+(high-low)*part//pieces
                        r = low+(high-low)*(part+1)//pieces
                        assert 0 < r-l <= (high-low+cut-1)//cut
                        for i in range(l, r):
                            pos = (i, fixed) if axis == 0 else (fixed, i)
                            yield (*pos, axis)
                            if i != low or first:
                                yield (*pos, 2)
                                yield (*pos, 3)
                        counts["半开段"] += 1

                if pinned:
                    mark(line(0, 0, 0, pinned, not omit), ())
                mark(line(0, 0, pinned, side, True), ())
                mark(line(1, 0, 0, side, omit), ())

                def visit(a, b, c, d, path):
                    # An interior edge cannot be tangential to any side.
                    inside = set()
                    frame = set()
                    for i in range(a, b+1):
                        for j in range(c, d+1):
                            for axis in range(4):
                                if (axis == 0 and i == b) or (axis == 1 and j == d):
                                    continue
                                pos = i % side, j % side, axis
                                edge = ((axis != 0 and i in (a, b)) or
                                        (axis != 1 and j in (c, d)))
                                (frame if edge else inside).add(pos)
                    assert frame <= owner.keys()
                    assert not inside.intersection(owner)
                    boundary[path] = frame
                    h = max(b-a, d-c)
                    assert abs((b-a)-(d-c)) <= 1
                    if h <= cut:
                        mark(inside, path)
                    else:
                        x, y = (a+b)//2, (c+d)//2
                        mark(line(0, y, a, x, False), path)
                        mark(line(0, y, x, b, True), path)
                        mark(line(1, x, c, y, False), path)
                        mark(line(1, x, y, d, False), path)
                        for n, ((a1, b1), (c1, d1)) in enumerate(
                                product(((a, x), (x, b)), ((c, y), (y, d)))):
                            visit(a1, b1, c1, d1, path+(n,))
                    assert inside <= owner.keys()
                    counts["矩形"] += 1

                visit(0, side, 0, side, (0,))
                assert len(owner) == side*side*4
                for pos in product(*(range(n) for n in shape)):
                    def edge(axis, step=-1):
                        u = list(pos)
                        if step != -1:
                            u[step] = (u[step]+1) % shape[step]
                        return (*u[:2], axis)

                    for i, j in combinations(range(4), 2):
                        keys = edge(i), edge(j, i), edge(i, j), edge(j)
                        labels = [owner[key] for key in keys]
                        longest = max(labels, key=len)
                        # Check nesting and that every earlier edge is on
                        # the actual four sides of every intervening child.
                        for key, label in zip(keys, labels):
                            assert label == longest[:len(label)]
                            for l in range(len(label)+1, len(longest)+1):
                                assert key in boundary[longest[:l]]
                                counts["祖先外沿"] += 1
                        counts["四维正面"] += 1
                counts["周期布局"] += 1
    print("§5.2", dict(counts))


def path_prices():
    counts = Counter()
    for b in (64, 128, 256, 1024):
        for power in range(1, 160):
            s = start = 4*((1 << power)+power%7)
            d = turns = 0
            while True:
                m = (s+b-1)//b
                if m <= b:
                    break
                t = 4*m
                assert t*b <= 8*s and (t+b-1)//b < m
                assert (t*b)**2 <= s*s*b
                l = 1
                while t*b**l < s:
                    l += 1
                assert t*b**(l-1) < s <= t*b**l
                d += l
                turns += 1
                s = t
                counts["换圆"] += 1
            assert b**turns <= start**2
            assert b**(d-turns) <= start
            assert 2+4*4*b+8 <= b**2 and 1+4*b <= 2*b*b
            counts["路径"] += 1
    print("RTR23、28", dict(counts))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Use check.py [--lean]")
    for test in (thermal, arc_bounds, exact_pools, face_weights, geometry, path_prices):
        test()
    if "--lean" in sys.argv:
        lean()
