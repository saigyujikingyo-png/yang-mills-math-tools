"""EXB 231. Isolated finite audits. Only the Python standard library is used."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod
import os
from pathlib import Path
from random import Random
import re
import subprocess

HERE = Path(__file__).resolve().parent
SEED = 23120261227
RNG = Random(SEED)
COUNT = Counter()
ONE = Q(1)


def lean():
    version = 'leanprover/lean4:v4.32.0'
    env = os.environ.copy()
    paths = list(filter(None, env.get("LEAN_PATH", "").split(os.pathsep)))
    roots = [Path(env["VERIFIED_CORE"])] if env.get("VERIFIED_CORE") else []
    for d in (HERE, Path.cwd()):
        roots.extend(p / 'VerifiedCore' for p in (d, *d.parents))
    for root in roots:
        stamp = root/'lean-toolchain'
        if stamp.is_file() and stamp.read_text().strip() == version:
            dirs = sorted((root/'.lake/packages').glob('*/.lake/build/lib/lean'))
            if any((d/'Mathlib').is_dir() for d in dirs):
                paths = list(map(str, dirs))+paths
                break
    if not any((Path(p)/'Mathlib').is_dir() for p in paths):
        raise RuntimeError("Set VERIFIED_CORE or LEAN_PATH for Mathlib with Lean 4.32.0.")
    env['LEAN_PATH'] = os.pathsep.join(paths)
    code = (HERE/'Audit.lean').read_text()
    names = re.findall(r"^theorem (\w+)", code, re.M)
    assert not re.search(r"\b(?:axiom|admit|unsafe|partial|sorry)\b", code)
    assert len(names) == len(set(names)) > 0
    assert names == re.findall(r'^#print axioms Bars231\.(\w+)$', code, re.M)
    p = subprocess.run(['elan', 'run', version, 'lean', '-j2', '-DwarningAsError=true', 'Audit.lean'],
                       cwd=HERE, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(p.stdout, end='')
    p.check_returncode()
    checked = re.findall(r"'Bars231\.(\w+)' depends on axioms: \[([^\]]+)\]", p.stdout)
    checked += [(n, '') for n in re.findall(r"'Bars231\.(\w+)' does not depend on any axioms", p.stdout)]
    assert sorted(n for n, _ in checked) == sorted(names)
    assert all(not aa or set(aa.split(', ')) <= {'Classical.choice', 'propext', 'Quot.sound'}
               for _, aa in checked)
    print(version, 'checked', len(checked))


def transverse(j):
    return 1 << (3*j)


def private(j):
    return 2 << (3*j)


def edge(j):
    return 4 << (3*j)


def row(s, t):
    return sum(transverse(i)+edge(i) for i in range(s, t))+transverse(t)


def circle(n):
    # Wall = (observed bit, private bit), bond has its own public report.
    # Every transition for a specified bond report is a positive Gram matrix.
    def gram():
        a = [[RNG.randrange(1, 7) for _ in range(4)] for _ in range(4)]
        return [[sum(x*y for x, y in zip(b, c)) for b in a] for c in a]

    mats = [gram(), gram()]
    all4 = range(4)

    @lru_cache(None)
    def mass(mask, val):
        assert not val & ~mask
        cur = [[int(i == j) for j in all4] for i in all4]
        for s in range(n):
            m, v = (mask >> (3*s)) & 7, (val >> (3*s)) & 7
            w = [[sum(M[i][j] for r, M in enumerate(mats) if not m & 4 or v >> 2 == r)
                  for j in all4] if i & m == v & 3 else [0]*4 for i in all4]
            cur = [[sum(r[k]*w[k][j] for k in all4) for j in all4] for r in cur]
        return sum(cur[j][j] for j in all4)

    def at(z):
        def h(mask):
            return mass(mask, z & mask)

        def info(l, r, c):
            assert not (l & r or l & c or r & c)
            return Q(h(l | r | c)*h(c), h(l | c)*h(r | c))

        return h, info

    # Independent trace normalisation, summing all walls first.
    k = [[mats[0][i][j]+mats[1][i][j] for j in all4] for i in all4]
    if n <= 6:
        tr = sum(prod(k[x[i-1]][x[i]] for i in range(n)) for x in product(all4, repeat=n))
        assert tr == mass(0, 0)
    return at


def sides(s, a, b, t):
    m = row(a, b)
    return (private(s) | (row(s, a) ^ transverse(a)),
            private(t) | (row(b, t) ^ transverse(b)), m)


def tile_groups(grid, i, j, left, right, seam):
    a, b = grid[i], grid[j]
    l, u, n, v = 0, 0, 0, 0
    if i:
        l = row(grid[i-1], a) ^ transverse(a)
        u = private(grid[i-1])
    if j+1 < len(grid):
        n = row(b, grid[j+1]) ^ transverse(b)
        v = private(grid[j+1])
    c = row(a, b) | seam | ((l | u) if left else 0) | ((n | v) if right else 0)
    return private(a) if left else l, private(b) if right else n, c


def tiles(info, grid, seam):
    # 0=row contact, 1=wall contact. Work multiplicatively in exp(i).
    out = {}
    for i, j in combinations(range(len(grid)), 2):
        for l, r in product(range(2), repeat=2):
            groups = tile_groups(grid, i, j, l, r, seam)
            out[grid[i], grid[j], l, r] = info(*groups)
    return out


def project(t, grid):
    # Intersect with a smaller chart, then bin at the coarser test endpoints.
    out = Counter()
    for (x, y, l, r), val in t.items():
        ix = next((v for v in grid if x <= v), None)
        iy = next((v for v in reversed(grid) if v <= y), None)
        if ix is not None and iy is not None and ix < iy:
            k = ix, iy, int(l or ix == grid[0]), int(r or iy == grid[-1])
            out[k] = out.get(k, ONE)*val
    return out


def measure(t, s, a, b, u):
    return prod((v for (x, y, l, r), v in t.items()
                 if x <= (s if l else a) and y >= (u if r else b)), start=ONE)


def mixed(q, i, j):
    # First prefix and last suffix have no outer neighbour.
    return q.get((i, j), ONE)*q.get((i-1, j+1), ONE)/(q.get((i-1, j), ONE)*q.get((i, j+1), ONE))


def audit_layout(info, grid, seam, t, opens):
    s, u = grid[0], grid[-1]
    a = [s]+[v for _, v in opens]
    b = [w for w, _ in opens]+[u]
    cols = [private(s)]+[sum(transverse(j) for j in range(w+1, v)) for w, v in opens]+[private(u)]
    common = seam | (row(s, u) ^ sum(cols[1:-1]))
    m = len(cols)
    cuts, target = {}, {}
    for i, j in combinations(range(m), 2):
        z = common | sum(cols[i+1:j])
        cuts[i, j] = info(sum(cols[:i+1]), sum(cols[j:]), z)
        left, right, mid = sides(s, a[i], b[j-1], u)
        target[i, j] = info(left, right, mid | seam)
        assert target[i, j] == measure(t, s, a[i], b[j-1], u)
        # Both cuts reduce to the same last conditional information.
        H, T = cols[i], cols[j]
        c = info(H, T, z | sum(cols[:i]) | sum(cols[j+1:]))
        for L, R, M, score in ((left, right, mid | seam, target[i, j]),
                                (sum(cols[:i+1]), sum(cols[j:]), z, cuts[i, j])):
            assert (M | (L ^ H) | (R ^ T)) == (z | sum(cols[:i]) | sum(cols[j+1:]))
            assert score == info(L ^ H, R, M)*info(H, R ^ T, M | (L ^ H))*c
        COUNT['gap_factorisations'] += 2
    dest = {}
    for (x, y, l, r), val in t.items():
        il = next((i for i, v in enumerate(a) if x <= (s if l else v)), None)
        ir = next((j for j in range(m-1, 0, -1) if y >= (u if r else b[j-1])), None)
        if il is not None and ir is not None and il < ir:
            dest[il, ir] = dest.get((il, ir), ONE)*val
    for i, j in combinations(range(m), 2):
        assert mixed(cuts, i, j) == info(cols[i], cols[j], common | sum(cols[i+1:j]))
        assert mixed(target, i, j) == dest.get((i, j), ONE)
        COUNT['column_projections'] += 1
    assert cuts[0, m-1] == target[0, m-1]


def audit_rectangles(info, grid, seam, t):
    # A rectangle reaching a chart boundary still conditions on the whole
    # trailing row on any wall-labelled side. Do not crop this row away.
    u, v = grid[0], grid[-1]
    for i, j in combinations(grid, 2):
        for lo, hi, l, r in product(range(u, i+1), range(j, v+1), range(2), range(2)):
            c = seam | row(i, j)
            if l:
                left = sum(private(z) for z in range(lo, i+1))
                c |= (row(u, i) ^ transverse(i)) | sum(private(z) for z in range(u, lo))
            else:
                left = row(max(u, lo-1), i) ^ transverse(i)
            if r:
                right = sum(private(z) for z in range(j, hi+1))
                c |= (row(j, v) ^ transverse(j)) | sum(private(z) for z in range(hi+1, v+1))
            else:
                right = row(j, min(v, hi+1)) ^ transverse(j)
            price = prod(t[x, y, l, r] for x in range(lo, i+1) for y in range(j, hi+1))
            assert price == info(left, right, c)
            COUNT['rectangle_CMIs'] += 1


def audit_inversion(info, grid, seam, t):
    u, v = grid[0], grid[-1]

    def G(s, a, b, w):
        l, r, c = sides(s, a, b, w)
        return info(l, r, c | seam)

    ac = {(l, r): {} for l, r in product(range(2), repeat=2)}
    for x, y in combinations(grid, 2):
        a = G(u, x, y, v)*G(u, u, v, v)/(G(u, u, y, v)*G(u, x, v, v))
        b = G(x, x, y, v)/(G(x, x, v, v)*a)
        c = G(u, x, y, y)/(G(u, u, y, y)*a)
        f = G(x, x, y, y)/(a*b*c)
        for lr, z in zip(((0, 0), (1, 0), (0, 1), (1, 1)), (a, b, c, f)):
            ac[lr][x, y] = z
    for i, j, l, r in t:
        assert mixed(ac[l, r], i, j) == t[i, j, l, r]
        COUNT['inverted_cells'] += 1


def finite_circles():
    n = 9
    grid = list(range(n-1))
    seam = private(n-1) | transverse(n-1)
    negative = 0
    for _ in range(3):
        at = circle(n)
        roots = [RNG.randrange(1 << (3*n)) for _ in range(4)]
        for z in roots:
            _, info = at(z)
            t = tiles(info, grid, seam)
            negative += sum(v < 1 for v in t.values())
            audit_rectangles(info, grid, seam, t)
            audit_inversion(info, grid, seam, t)
            for s, a, b, u in product(grid, repeat=4):
                if not s <= a < b <= u:
                    continue
                L, R, M = sides(s, a, b, u)
                g = info(L, R, M | seam)
                assert measure(t, s, a, b, u) == g
                assert g/info(L, R, M) == info(L, seam, M | R)/info(L, seam, M)
                COUNT['four_positions'] += 1
            for size in range(2, len(grid)+1):
                for smaller in combinations(grid, size):
                    direct = tiles(info, smaller, seam)
                    merged = project(t, smaller)
                    assert all(v == merged.get(k, ONE) for k, v in direct.items())
                    COUNT['clipped_cells'] += len(direct)
                    COUNT['subgrids'] += 1
            for holes in ([(1, 3), (4, 6)], [(2, 5)], [(1, 5)]):
                audit_layout(info, grid, seam, t, holes)
        # Direct three-column posterior at the actual slots in independent roots.
        for l, r in product(range(2), repeat=2):
            groups = tile_groups(grid, 2, 4, l, r, seam)
            slots = range(3)
            vals = {}
            for i, j, k in product(slots, repeat=3):
                z = sum(roots[x] & g for x, g in zip((i, j, k), groups))
                vals[i, j, k] = at(z)[0](sum(groups))
            def post(h):
                w = Counter()
                for a, b in product(permutations(slots), repeat=2):
                    w[a[0], b[0]] += prod(h[a[k], b[k], k] for k in slots)
                return Q(w[0, 0]*sum(w.values()), sum(w[0, j] for j in slots)*sum(w[i, 0] for i in slots))
            assert post(vals) == post({(i, j, k): v*(i+9)*(2*j+1)*(k+1) for (i,j,k), v in vals.items()})
            COUNT['posterior_invariance'] += 1
    assert negative > 0
    COUNT['negative_cells'] = negative


def inverse_moment():
    at = circle(5)
    seam = private(4) | transverse(4)
    for l, r in product(range(2), repeat=2):
        groups = tile_groups(range(4), 1, 2, l, r, seam)
        mask = sum(groups)
        bits = [1 << i for i in range(15) if mask & (1 << i)]
        total, inv = 0, Q(0)
        for state in product((0, 1), repeat=len(bits)):
            root = sum(b*c for b, c in zip(bits, state))
            h, info = at(root)
            total += h(mask)
            inv += h(mask)/info(*groups)
        assert total == inv == at(0)[0](0)
        COUNT['moment_configurations'] += 2**len(bits)


def prefix_grid(a):
    n = len(a)
    p = [[0]*(n+1) for _ in range(n+1)]
    for i in range(n):
        for j in range(n):
            p[i+1][j+1] = a[i][j]+p[i+1][j]+p[i][j+1]-p[i][j]
    return p


def rectangles(p, triangular):
    n = len(p)
    for a, b in combinations(range(n), 2):
        for c, d in combinations(range(b if triangular else 0, n), 2):
            yield p[b][d]-p[b][c]-p[a][d]+p[a][c]


def dyadic():
    # All division by two is exact after multiplying by 2^height.
    for n, triangular, _ in product((2, 3, 5, 8, 11, 16, 19, 23), (False, True), range(5)):
        h = (n-1).bit_length()
        scale = 2**h
        src = [[scale*RNG.randint(-6, 15) for _ in range(n)] for _ in range(n)]
        d = max(0, -min(rectangles(prefix_grid(src), triangular)))
        if triangular:
            ext = sum(abs(x) for row0 in src for x in row0)
            for i in range(n):
                for j in range(i+1):
                    src[i][j] = ext
        p = prefix_grid(src)
        assert min(rectangles(p, False)) >= -d
        dest = [[0]*n for _ in range(n)]
        idx = range(n+1)

        def prefix(a, b):
            return [row0[b]-row0[a] for row0 in p]

        def rec(a, b, z, depth):
            assert all(x <= y for x, y in zip(z, z[1:]))
            err = [v-w for v, w in zip(z, prefix(a, b))]
            assert max(err)-min(err) <= (depth+1)*d
            if a+1 == b:
                for i in range(n):
                    dest[i][a] = z[i+1]-z[i]
                return
            m = (a+b)//2
            f, g = prefix(a, m), prefix(m, b)
            y = [z[i]+f[i]-g[i] for i in idx]
            assert all(v % 2 == 0 for v in y)
            u = [max(y[j]//2-max(z[j]-z[i], 0) for j in idx) for i in idx]
            rec(a, m, u, depth+1)
            rec(m, b, [z[i]-u[i] for i in idx], depth+1)
            COUNT['dyadic_nodes'] += 1

        initial = prefix(0, n)
        rec(0, n, [max(initial[:i+1]) for i in idx], 0)
        assert min(min(row0) for row0 in dest) >= 0
        diff = prefix_grid([[dest[i][j]-src[i][j] for j in range(n)] for i in range(n)])
        for gap in rectangles(diff, triangular):
            assert abs(gap) <= 2*(h+1)**2*d
            COUNT['dyadic_rectangles'] += 1


def windows():
    # Noisy additive reports on a window. Sum over all latent coordinates.
    for q, m in ((2, 4), (3, 3), (5, 2)):
        p = Q(4, 5)
        for reports in product(range(q), repeat=m):
            mtx = Counter()
            for x in product(range(q), repeat=m+1):
                w = prod(p*int((x[i+1]-x[i]) % q == reports[i])+(1-p)/q for i in range(m))
                mtx[x[0], x[-1]] += w
            for (x, y), w in mtx.items():
                assert q*w == 1-p**m+q*p**m*int((y-x-sum(reports)) % q == 0)
                COUNT['noisy_endpoint_pairs'] += 1

    # A shorter family of windows gives a relay at a fixed layout and
    # contacts arbitrarily close to both ends of a critical mother.
    for k in (64, 128, 256, 512, 1024, 2048):
        q = k
        p = 1-Q(1, k)
        assert Q(1, 4) <= p**k <= Q(1, 2)
        assert p**k+(1-p**k)/q < Q(1, 2)
        width = int(k**.5)
        d = k-width
        for step in (k//4, k//8, k//16):
            starts = [r for r in range(1, k-d) if r < step and r+d > k-step]
            if step >= width:
                assert len(starts) == width-1
            above = [r for r in range(-d, k+1) if r < 0 and r+d > k]
            assert not above
            COUNT['near_ends'] += 1
        # For the central third as one opened column, a window can start
        # before the mother and end in that hole, or the reverse.
        a, b = k//3, 2*k//3
        assert any(r < 0 < a < r+d < b for r in range(-d, 0))
        assert any(a < r < b < k < r+d for r in range(1, k))
        COUNT['two_relays'] += 1
        # One critical full-length channel per starting point.
        assert all(sum(r <= s and s+m <= r+k for r in range(-k, 2*k+1)) == max(0, k-m+1)
                   for m in (k-1, k, k+1) for s in (0, k//2))
        COUNT['critical_counts'] += 6
        for j in range(1, 9):
            # Discrete integrated shell, including a jump at a fixed length.
            survival = [int(i < k) for i in range(2*k+1)]
            assert sum(survival[i-2*j]-survival[i] for i in range(2*j, 2*k+1)) == 2*j
            COUNT['averaged_shells'] += 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--lean', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run without -O.')
    finite_circles()
    inverse_moment()
    dyadic()
    windows()
    print('seed', SEED)
    for key, val in sorted(COUNT.items()):
        print(key, val)
    if args.lean:
        lean()


if __name__ == '__main__':
    main()
