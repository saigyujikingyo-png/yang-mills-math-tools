"""Offline, exact checks for BOV. No Wilson simulation or network requests."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, prod
from pathlib import Path
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / "VerifiedCore"
    release = (core / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libs = sorted((core / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libs:
        raise RuntimeError("Prebuilt Mathlib required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / "Audit.lean"
    proc = subprocess.run(["elan", "run", release, "lean", "-j2",
                           "-DwarningAsError=true", str(path)],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, env=env)
    print(proc.stdout, end="")
    proc.check_returncode()
    results = re.findall(r"'Overlap237\.(\w+)' depends on axioms: \[([^\]]+)\]", proc.stdout)
    results.extend((name, "") for name in re.findall(
        r"'Overlap237\.(\w+)' does not depend on any axioms", proc.stdout))
    assert len(results) == 40
    assert sorted(name for name, _ in results) == sorted(re.findall(
        r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE))
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in results)


def stopping():
    """Uniform 16-bit ring. H forbids adjacent ones. Only three public bits per trial."""
    N = 16
    places = [(6, 5), (3, 2), (9, 2), (14, 2)]
    private, boundary, table = [], [], []
    def bits(r):
        return sum(1 << (i % N) for i in r)
    for c, r in places:
        slots = [i % N for i in range(c-r+1, c+r) if i != c]
        outside = [(c-r) % N, c % N, (c+r) % N]
        private.append(bits(slots))
        boundary.append(bits(outside))
        bonds = [bits((i, i+1)) for i in range(c-r, c+r)]
        z = {}
        for b in product((0, 1), repeat=3):
            s = bits(i for i, v in zip(outside, b) if v)
            good = 0
            for a in product((0, 1), repeat=len(slots)):
                y = s | bits(i for i, v in zip(slots, a) if v)
                good += all(y & e != e for e in bonds)
            z[s] = F(good, 1 << len(slots))
        table.append(z)
    def trace(x):
        def score(i):
            return table[i][x & boundary[i]]
        if score(0) <= F(1, 8):
            chosen = [0]
        else:
            chosen = [i for i in (1, 2) if score(i) <= F(1, 2)]
        if score(3) <= F(1, 2):
            chosen.append(3)
        w = prod((score(i) for i in chosen), start=F(1))
        return tuple(chosen), w
    counts, hcounts = Counter(), Counter()
    for x in range(1 << N):
        s, w = trace(x)
        free = sum(private[i] for i in s)
        key = (s, x & ~free, w)
        counts[key] += 1
        if not (x & ((x >> 1) | ((x & 1) << (N-1)))):
            hcounts[key] += 1
    weighted = F(0)
    for key, size in counts.items():
        s, _, w = key
        assert size == 1 << sum(private[i].bit_count() for i in s)
        assert hcounts[key] == 0 or F(hcounts[key], size) == w
        weighted += hcounts[key] / w
    assert weighted <= 1 << N
    print("stopping", 1 << N, "roots", len(counts), "public fibers",
          "weighted", weighted/(1 << N), "marked", sum(hcounts.values()))
    # Unrestricted hindsight. Both bands also contain an unused private bit.
    vals = [F(0)]*3
    for x, y, unused in product([0, 1], repeat=3):
        a, b = 1-F(x, 2), 1-F(y, 2)
        for i, z in enumerate([a, b, min(a, b)]):
            vals[i] += (1-x*y)/z/8
    assert vals == [1, 1, F(5, 4)]
    print("hindsight", *vals)


def circle(x, y, M):
    return min((x-y) % M, (y-x) % M)


def grid(M, widths, ratios=(F(1),)):
    """Enumerate all shift/retention seeds, with intact or empty nets."""
    assert widths[0] <= F(1, 2)
    assert all(2*b <= a for a, b in zip(widths, widths[1:]))
    assert ratios[0] <= 1 and ratios[-1] > F(1, 2)
    assert all(r > s for r, s in zip(ratios, ratios[1:]))
    assert all((1+2*len(ratios))*sum(l/r for r in widths[:j]) <= 3
               for j, l in enumerate(widths))
    eps = 1/(M*widths[-1])
    assert eps < 1
    nets, denominator = [], 1
    for l in widths:
        n = ceil(1/(6*l))
        assert M % n == 0 and n*l < 1
        d = M//n
        f = 1/(6*l*n)
        assert 0 < f <= 1
        choices = [(f.numerator, tuple(range(b, M, d))) for b in range(d)]
        if f != 1:
            choices.append((d*(f.denominator-f.numerator), ()))
        assert sum(v for v, _ in choices) == d*f.denominator
        for t in range(M):
            assert F(sum(v for v, s in choices if t in s), d*f.denominator) == 1/(6*M*l)
        nets.append(choices)
        denominator *= d*f.denominator
    L = len(widths)
    K = M*L
    # Mask of earlier proposals covering a public layer or intersecting the new band.
    guard, clash = [0]*K, [0]*K
    for y in range(K):
        j, t = divmod(y, M)
        r = M*widths[j]/2
        for x in range(j*M):
            i, a = divmod(x, M)
            R = M*widths[i]/2
            if circle(t, a, M) <= r+R:
                clash[y] |= 1 << x
            public = [a] + [a+v*R*scale for v in (-1, 1) for scale in ratios]
            if min(circle(t, b, M) for b in public) <= r:
                guard[y] |= 1 << x
        assert (guard[y] & ~clash[y]) == 0
    # The outcomes may be arbitrary functions of one root. No law used here.
    patterns = [0, (1 << K)-1, 1 << (K-1), sum(1 << (j*M) for j in range(L))]
    patterns += [sum(1 << (j*M+t) for j in range(L) for t in range(M)
                     if (a*t*t+(j+3)*t+7*j+a) % 23 < a)
                 for a in (1, 3, 5, 8, 11, 13, 17, 22)]
    patterns += [sum(1 << (j*M+t) for t in range(M) for j in range(L)
                     if (t+a) % L == j) for a in range(L)]
    safe = [0]*K
    levels = [[0]*L for _ in patterns]
    actual = [[0]*(L*len(ratios)) for _ in patterns]
    num, total = 0, 0
    for plan in product(*nets):
        w = prod(v for v, _ in plan)
        num += 1
        total += w
        points = [j*M+t for j, (_, ids) in enumerate(plan) for t in ids]
        prior = sum(1 << i for i in points)
        eligible = [i for i in points if not guard[i] & prior]
        for i in eligible:
            safe[i] += w
        for k, root in enumerate(patterns):
            taken, read = 0, 0
            for i in eligible:
                if not clash[i] & taken:
                    assert not guard[i] & read
                    read |= 1 << i
                    if root >> i & 1:
                        taken |= 1 << i
                        levels[k][i//M] += w
                        # In the multi-width check the first hit varies with center and pattern.
                        h = (k+i) % len(ratios)
                        assert all(q > ratios[h] for q in ratios[:h])
                        actual[k][(i//M)*len(ratios)+h] += w
            # Toggling all unqueried answers must reproduce the stopping decision.
            other = root ^ (((1 << K)-1) & ~read)
            replay = 0
            for i in eligible:
                if not clash[i] & replay and other >> i & 1:
                    replay |= 1 << i
            assert replay == taken
    assert total == denominator
    for i, s in enumerate(safe):
        assert F(s, total) >= (1-eps)/(12*M*widths[i//M])
    for root, counts, masses in zip(patterns, levels, actual):
        V = F(sum(any(root >> (j*M+t) & 1 for j in range(L)) for t in range(M)), M)
        avg = sum(n*l for n, l in zip(counts, widths))/total
        assert (1-eps)/(15+2*eps)*V <= avg <= 1
        selected = sum(n*l*r for n, (l, r) in zip(masses, product(widths, ratios)))/total
        assert avg/2 <= selected <= avg
        assert (avg == 0 if V == 0 else avg > 0)
    print("grid", M, "widths per group", len(ratios), "seeds", num,
          "patterns", len(patterns), "pairs", num*len(patterns))


def translates():
    """Check the full shift average without any divisibility assumption on 4k."""
    count = divisible = 0
    for N in (44, 68, 92):
        for M in (23, 28, 35):
            shift = [N*x//M for x in range(M)]
            for seed in range(12):
                bad = [int((t*t+seed*t+6) % 17 <= seed) for t in range(N)]
                assert sum(bad[(x+b) % N] for x in shift for b in range(N)) == M*sum(bad)
                count += 1
                divisible += N % M == 0
    assert (count-divisible, divisible) == (96, 12)
    print("translation averages", count, "nondivisible", count-divisible)


def sharp():
    """Strictly positive binary ring. Check the marked probability and all visible fibers."""
    N = 8
    q = F(2, 5)
    u, v = q.numerator, q.denominator
    def mask(start, stop):
        return sum(1 << j for j in range(start, stop))
    intervals = [(0, 3), (4, 7)]
    count = 0
    for choice in [(1, 0), (0, 1), (1, 1)]:
        bands = [ab for ab, on in zip(intervals, choice) if on]
        free = sum(mask(a, b) for a, b in bands)
        private = sum(mask(a+2, b) for a, b in bands)  # keep the first inner spin public
        tab, mark, hit = Counter(), Counter(), Counter()
        two = 0
        for spins in range(1 << N):
            f = spins ^ ((spins >> 1) | ((spins & 1) << (N-1)))
            signs = ((N-1)**(N-f.bit_count()))
            need = 0
            for a, b in bands:
                if ((spins >> a) ^ (spins >> b)) & 1:
                    local = f & mask(a, b)
                    assert local
                    need |= local & -local
            for x in range(1 << N):
                key = (spins & ~private, x & ~free)
                w = signs*u**x.bit_count()*(v-u)**(N-x.bit_count())
                tab[key] += w
                if x & need == need:
                    hit[key] += w
                if x & f == f:
                    mark[key] += w
                    two += w*(f.bit_count() == 2)
        for key, mass in tab.items():
            s, _ = key
            d = sum(((s >> a) ^ (s >> b)) & 1 for a, b in bands)
            assert F(mark[key], mass) <= F(hit[key], mass) == q**d
            count += 1
        z = 1 + (1-F(2, N))**N
        h = (1-(1+q)/N)**N + (1-(1-q)/N)**N
        assert sum(tab.values()) == z * (N*v)**N
        assert F(sum(mark.values()), sum(tab.values())) == h/z
        assert F(two, sum(mark.values())) == N*(N-1)*(q/N)**2*(1-F(1, N))**(N-2)/h
    # Exhaustive pairs of flips at all dyadic widths in the same field.
    levels, N = 6, 128
    width = [N >> j for j in range(1, levels+1)]
    moments, tails, pairs = F(0), [0]*levels, 0
    for i in range(N):
        for k in range(i):
            hits = [(abs(2*i-(N-1)) < l) != (abs(2*k-(N-1)) < l)
                    for l in width]
            best = max(((1-q)*N/l for l, ok in zip(width, hits) if ok), default=F(0))
            for j, l in enumerate(width):
                tails[j] += best >= (1-q)*N/l
            moments += best
            pairs += 1
    assert moments/pairs >= (1-q)*(levels+1)*N/(2*(N-1))
    assert all(F(b, pairs) >= F(2*l*(N-l), N*(N-1)) for l, b in zip(width, tails))
    print("sharp", count, "public fibers", pairs, "flip pairs", levels, "dyadic bands")


def report_lp():
    """Two outcomes, two reports. Enumerate the primal and dual vertices separately."""
    def vertices(lines):
        for (a,b,c), (d,e,f) in combinations(lines, 2):
            det = a*e-b*d
            if det:
                yield F(c*e-b*f, det), F(a*f-c*d, det)
    def optimum(p, A, B):
        r = 1-p
        sides = [(1,0,0), (0,1,0)]
        top = [(p*a, r*b, 1) for a, b in zip(A, B)]
        primal = max(p*x+r*y for x, y in vertices(sides+[(1,0,1),(0,1,1)]+top)
                     if 0 <= x <= 1 and 0 <= y <= 1
                     and all(a*x+b*y <= c for a, b, c in top))
        ridges = [(*A, 1), (*B, 1)]
        dual = min(x+y+p*max(0, 1-A[0]*x-A[1]*y)+r*max(0, 1-B[0]*x-B[1]*y)
                   for x, y in vertices(sides+[(1,1,1)]+ridges)
                   if x >= 0 and y >= 0 and x+y <= 1)
        assert primal == dual
        return primal
    assert optimum(F(1,2), (1,3), (3,1)) == F(1,2)
    assert optimum(F(1,2), (1,1), (3,3)) == F(2,3)
    for seed in range(96):
        a, b, c, d = [1+F((seed*(i+2)+3*i*i) % 19, 7) for i in range(4)]
        optimum(F(1+seed%11, 12), (a, b), (c, d))
    print("joint LP", 98, "rational vertex comparisons")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("python3 -IB check.py [--lean]")
    stopping()
    grid(48, [F(1, 6), F(1, 12), F(1, 24)])
    grid(36, [F(1, 4), F(1, 8), F(1, 16)])
    grid(36, [F(1, 4), F(1, 16)], [F(1), F(7, 8), F(3, 4), F(5, 8)])
    translates()
    sharp()
    report_lp()
    if "--lean" in sys.argv:
        lean()
    print("BOV exact checks ok")
