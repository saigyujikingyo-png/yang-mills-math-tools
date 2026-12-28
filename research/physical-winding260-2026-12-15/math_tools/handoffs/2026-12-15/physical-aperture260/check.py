"""Offline exact calculations for APR. No network, file output, or project builds."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb
import os
from pathlib import Path
from random import Random
import re
import subprocess
import sys

S, Q, M = 11, 121, 120
RHO = F(1, 5)
PIN = F(1, 8)


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    if not libs:
        raise RuntimeError('Mathlib cache required for --lean')
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    job = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                          '-DwarningAsError=true', str(path)],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                         text=True, env=env)
    print(job.stdout, end='')
    job.check_returncode()
    results = re.findall(r"'Aperture260\.(\w+)' depends on axioms: \[([^\]]+)\]", job.stdout)
    results += [(name, '') for name in re.findall(
        r"'Aperture260\.(\w+)' does not depend on any axioms", job.stdout)]
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.M)
    assert len(names) >= 20 and sorted(name for name, _ in results) == sorted(names)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in results)
    print('Lean audited', len(results))


def codewords():
    # F_121 = F_11[i], i^2=-1. The fourth column uses the scalar 2.
    assert 10 not in {(x*x) % S for x in range(S)}
    def negsum(u, v, c):
        return (-u % S - c*(v % S)) % S + S*((-(u//S)-c*(v//S)) % S)
    counts = Counter()
    for u, v in product(range(Q), repeat=2):
        word = (negsum(u, v, 1), negsum(u, v, 2), u, v)
        counts[sum(1 << j for j, x in enumerate(word) if x)] += 1
    for z in range(16):
        assert counts[z] == (1, 0, 0, M, M*(Q-3))[z.bit_count()]
    # Separate exhaustive check of the column permutation and scale averaging.
    q = 5
    cols = ((1, 0), (0, 1), (1, 1), (1, 2))
    hits, tests = [0]*16, 0
    for perm in permutations(cols):
        for scale in product(range(1, q), repeat=4):
            tests += 1
            for mask in range(16):
                v = [scale[j] if mask >> j & 1 else 0 for j in range(4)]
                hits[mask] += all(sum(x*c[b] for x, c in zip(v, perm)) % q == 0
                                  for b in range(2))
    for mask in range(16):
        assert F(hits[mask], tests) == (1, 0, 0, F(1, (q-1)**2),
                                         F(q-3, (q-1)**3))[mask.bit_count()]
    print('MDS codewords', Q**2, 'small field masks', tests*16)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mult(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def tr(a):
    return sum(r[i] for i, r in enumerate(a))


def dist(x, y):
    return (x ^ y).bit_count()


def bra(m, x, y):
    # S^m times the inner product of two phase words in the original metric.
    return S**(m-dist(x, y))


@lru_cache(None)
def row(m, periodic=True, flags=()):
    """Transfer in phase coordinates. Entries are integers divided by den.
    Direction codes 0,1 are input/output, 2,3 incoming/outgoing carry.
    """
    count = 1 << m
    out = [[0]*count for _ in range(count)]
    for z in range(count):
        for initial in ((0, 1) if periodic else (1,)):
            paths = {(initial, 0): 1}
            for i in range(m):
                nxt = Counter()
                for (carry, chunk), number in paths.items():
                    v, c, fac = (z >> i) & 1, carry, number
                    if (i, 0) in flags:
                        v, fac = 0, fac * (1 if v else S)
                    if (i, 2) in flags:
                        c, fac = 0, fac * (1 if c else S)
                    choices = [(v, c, M)] if v == c else [
                        (0, 0, S), (1, 1, S), (0, 1, -1), (1, 0, -1)]
                    for a, b, y in choices:
                        weight = fac*y
                        if (i, 1) in flags:
                            a, weight = 0, weight * (1 if a else S)
                        if (i, 3) in flags:
                            b, weight = 0, weight * (1 if b else S)
                        nxt[b, chunk | (a << i)] += weight
                paths = nxt
            for (final, dest), value in paths.items():
                if not periodic:
                    out[dest][z] += value * (S if final else 1)
                elif final == initial:
                    out[dest][z] += value
    return out, M**m * S**(len(flags) + int(not periodic))


def colmass(a, d, j):
    return F(sum(abs(r[j]) for r in a), d)


def element(a, d, m, i, j):
    return F(sum(bra(m, i, k)*r[j] for k, r in enumerate(a)), d*S**m)


def switches(x, m, periodic=True):
    return sum((x >> j ^ x >> ((j+1) % m)) & 1 for j in range(m-int(not periodic)))


def phase_tests():
    columns = inserts = 0
    for m in range(1, 6):
        for periodic in (True, False):
            b, d = row(m, periodic)
            n = 1 << m
            z = n-1
            gram = [[bra(m, i, j) for j in range(n)] for i in range(n)]
            sym = mult(gram, b)
            assert sym == [list(c) for c in zip(*sym)]
            if m == 2 and periodic:
                assert [F(r[1]-r[2], d) for r in b] == [0, -F(1,M), F(1,M), 0]
            for j in range(n):
                columns += 1
                w = switches(j, m, periodic)
                if periodic and w == 0:
                    err = F(sum(abs(r[j] - d*(i == j)) for i, r in enumerate(b)), d)
                    assert err <= RHO**m
                elif periodic:
                    assert colmass(b, d, j) <= 2 * RHO**(w//2)
                elif j == z:
                    assert [r[j] for r in b] == [0]*(n-1) + [d]
                else:
                    assert colmass(b, d, j) <= RHO**max(1, (w+1)//2)
            for site, leg in product(range(m), range(4)):
                a, e = row(m, periodic, ((site, leg),))
                inserts += 1
                assert max(colmass(a, e, j) for j in range(n)) <= (2 if periodic else 1)
                if not periodic or m >= 2:
                    assert element(a, e, m, z, z) == F(1, Q)
                if periodic:
                    assert abs(element(a, e, m, 0, z)) <= F(2, S**m)
    print('phase columns', columns, 'single insertions', inserts)


def edges(n, m, torus):
    # An edge is counted once even when its two endpoints request the same pin.
    tlegs = (n + int(not torus))*m
    def indices(i, j):
        return (i*m+j, ((i+1) % n if torus else (i+1))*m+j,
                tlegs+i*m+j, tlegs+i*m+(j+1) % m)
    return tlegs + n*m, {(i, j): indices(i, j) for i in range(n) for j in range(m)}


@lru_cache(None)
def support_sum(n, m, torus):
    num, loc = edges(n, m, torus)
    # d=0 and d!=0 are counted directly, without a change of basis.
    table = {}
    weights = (M**3, 0, 0, M, Q-3)
    for word in range(1 << num):
        v = M**word.bit_count()
        for ids in loc.values():
            v *= weights[sum((word >> i) & 1 for i in ids)]
            if not v:
                break
        if v:
            table[word] = v
    return table, M**(3*n*m)


def direct(n, m, torus, flags):
    _, loc = edges(n, m, torus)
    mask = 0
    for i, j, l in flags:
        mask |= 1 << loc[i, j][l]
    tab, d = support_sum(n, m, torus)
    return F(sum(w for word, w in tab.items() if not word & mask), d)


def through_rows(n, m, torus, flags, rotate):
    if rotate:
        n, m = m, n
        flags = [(j, i, l ^ 2) for i, j, l in flags]
    g = eye(1 << m)
    den = 1
    for i in range(n):
        segment = tuple(sorted((j, l) for t, j, l in flags if i == t))
        a, d = row(m, torus or not rotate, segment)
        g = mult(a, g)
        den *= d
    if torus or rotate:
        return F(tr(g), den)
    return element(g, den, m, (1 << m)-1, (1 << m)-1)


def two_slicings():
    tests = repeat = 0
    for n, m, limit in [(2, 2, 2), (2, 3, 1), (3, 2, 1)]:
        for torus in (False, True):
            flags = list(product(range(n), range(m), range(4)))
            for count in range(limit+1):
                for pins in combinations(flags, count):
                    tests += 1
                    native = direct(n, m, torus, pins) / (1 if torus else Q**m)
                    assert native == through_rows(n, m, torus, pins, False)
                    assert native == through_rows(n, m, torus, pins, True)
                    if torus:
                        assert native >= 1
                    else:
                        assert native*Q**count >= 1
                        _, loc = edges(n, m, False)
                        if len({loc[i,j][l] for i,j,l in pins}) < count:
                            repeat += 1
                            assert native*Q**count >= Q
    print('direct support versus two slicings', tests, 'duplicate pin checks', repeat)


def open_strips():
    # Each moment is evaluated as an integer quotient. The two tests in
    # the second strip are on the very same time row, far apart in y.
    tests = 0
    for u, v in product(range(4), repeat=2):
        separated_t = ((1,1,u), (13,2,v))
        a = Q**2*through_rows(24,5,False,separated_t,False)
        assert 0 <= a-1 < F(3,10**5)
        separated_y = ((3,1,u), (3,13,v))
        b = Q**2*through_rows(4,24,False,separated_y,True)
        assert 0 <= b-1 < F(1,10**45)
        tests += 2
    for n,m,rot,flags in [(24,5,False,((1,2,2), (1,1,3))),
                          (4,24,True,((2,3,1), (3,3,0)))]:
        assert Q**2*through_rows(n,m,False,flags,rot) >= Q
        tests += 1
    print('longer open strips, including repeated-edge controls', tests)


def damped(b, m):
    # p=1/8, an outgoing zero test independently on every vertical edge.
    num = 1 << m
    p, d = PIN.numerator, PIN.denominator
    s = S*d
    out = b
    for i in range(m):
        nxt = [[0]*num for _ in range(num)]
        for j in range(num):
            if j >> i & 1:
                nxt[j] = [(d-p)*S*x for x in out[j]]
            else:
                nxt[j] = [s*x + p*y for x, y in zip(out[j], out[j | (1 << i)])]
        out = nxt
    return out, s**m


def heat_trace():
    tests = 0
    for m in (2, 3, 4):
        b, d = row(m)
        hi = 1 << m
        a, f = damped(b, m)
        den = d*f
        base = [r[1:] for r in a[1:]]
        r = max(2*RHO, (1-PIN+PIN/S)**m + RHO**m)
        assert max(colmass(base, den, j) for j in range(hi-1)) <= r
        g, u, v = eye(hi-1), eye(hi), eye(hi)
        for n in range(1, 13):
            g, u, v = mult(base, g), mult(a, u), mult(b, v)
            moment = F(tr(u), den**n)
            reference = F(tr(v), d**n)
            tests += 1
            assert 1 <= moment <= reference
            assert abs(moment - 1 - F(tr(g), den**n)) <= n*RHO**m*(1+RHO**m)**(n-1)
            for h in range(0, m+1, 2):
                low = sum(switches(j, m) <= h for j in range(1, hi))
                assert low <= 2*sum(comb(m, w) for w in range(h+1))
                assert abs(F(tr(g), den**n)) <= n*low*r**n + (hi-1)*(2*RHO**(h//2))**n
    assert reference > F(19,10) and moment < F(101,100)
    print('paired heat traces', tests, 'last unpinned and pinned (rounded)',
          f'{float(reference):.10f}', f'{float(moment):.10f}')


def energy():
    # APR21b works for any 0<c<1. These rational samples test the subdivisions,
    # independently of the transcendence argument used for the determinant.
    total = S**12+3
    tests = 0
    for c in (F(1,3), F(3,4*Q**12)):
        patterns = list(product([0] + [S**j for j in range(4,13)], (1,2)))
        cuts = {F(0), F(total)}
        for w, m in patterns:
            cuts.update((F(w), w+c*m))
        pts = sorted(cuts)
        marks = [((x+y)/2, y-x) for x, y in zip(pts, pts[1:])]
        assert len(marks) <= 30
        for w, m in patterns:
            masses = [F(0)]*3
            for center, length in marks:
                idx = 0 if center < w else 1 if center < w+c*m else 2
                masses[idx] += length
            assert masses == [w, c*m, total-w-c*m]
            for k in (2, 3, 11, 10**4):
                v = F(1, k**20)
                star = sum(z*v**i for i,z in enumerate(masses))
                assert star == (1-v*v)*w + c*m*(v-v*v) + total*v*v
                assert max(c*v, w) <= star <= w + total*v
                tests += 1
    print('fixed energy subdivisions', tests)


def binary_tables():
    # Two hidden paths share the table word. Enumerate the actual ordinary
    # 4-step law, including the off-diagonal contribution of permutations.
    n = 4
    charts = [(-1,0), (-1,1), (0,-1), (1,-1), (0,1), (1,0)]
    def density(word):
        fixed = 0
        for x in range(2):
            y = x
            for a in word:
                y = charts[a][y]
                if y == -1:
                    break
            fixed += int(y == x)
        return fixed**2 * 2**sum(a < 4 for a in word)
    tests = 0
    for u in [F(1,3),F(3,4)]:
        base = [(1-u)/4]*4+[u/2]*2
        marg = [Counter() for _ in range(n+1)]
        allperm = [F(0)]*(n+1)
        for word in product(range(6), repeat=n):
            mass = F(density(word),1)/(1+u**n)
            for a in word:
                mass *= base[a]
            if not mass:
                continue
            for f in range(n+1):
                marg[f][word[:f]] += mass
                if min(word[:f], default=4) >= 4:
                    allperm[f] += mass
        for f in range(n+1):
            assert allperm[f] == (u**f + u**n)/(1+u**n)
            for word, mass in marg[f].items():
                tests += 1
                singles = sum(a < 4 for a in word)
                val = mass*(1+u**n)
                for a in word:
                    val /= base[a]
                if singles:
                    assert val == 2**(singles-int(f != n))
                elif f < n:
                    assert val == 1+u**(n-f)
                else:
                    assert val == 4
        for word, mass in marg[n].items():
            if max(word) >= 4:
                continue
            for j in range(n):
                mass *= marg[1][(word[j],)]/marg[2][(word[j],word[(j+1)%n])]
            assert mass == 1/(1+u**n)
    print('binary ordinary-circle marginal densities', tests)


def rank(rows, cols):
    # Prime-subfield coefficients. The extension to F_121 preserves these ranks.
    pivots = {}
    for rowdata in rows:
        r = list(rowdata)
        for col in range(cols):
            x = r[col] % S
            if x == 0:
                continue
            if col in pivots:
                r = [(a-x*b) % S for a, b in zip(r, pivots[col])]
            else:
                inv = pow(x, -1, S)
                pivots[col] = [(a*inv) % S for a in r]
                break
    return len(pivots)


def planted():
    n, m = 8, 6
    cols, loc = edges(n, m, True)
    rng = Random(260)
    tests = 0
    for _ in range(5):
        by_time = [[] for _ in range(n)]
        for (i, _j), ids in loc.items():
            h = [(1, 0), (0, 1), (1, 1), (1, 2)]
            rng.shuffle(h)
            scales = [rng.randrange(1, S) for _ in ids]
            for l in (0, 1):
                line = [0]*cols
                for c, idx, a in zip(h, ids, scales):
                    line[idx] = c[l]*a % S
                by_time[i].append(line)
        pins = [(0, 0, 1), (3, 2, 3), (6, 4, 0)]
        for i, j, l in pins:
            line = [0]*cols
            line[loc[i, j][l]] = 1
            by_time[i].append(line)
        def loss(t, size):
            z = [r for j in range(size) for r in by_time[(t+j) % n]]
            return len(z)-rank(z, cols)
        for i, j in product(range(n), range(1, n)):
            assert loss(i, j) == 0
            tests += 1
        whole = loss(0, n)
        assert whole == len(pins)
        # Density losses in units log(121). Adjacent predictions and two-slit score.
        assert whole - sum(loss(i,4)-loss(i,2) for i in range(0,n,2)) == len(pins)
        assert whole - loss(1,7) - loss(5,7) + loss(1,3) + loss(5,3) == len(pins)
        by_time[1].append(by_time[0][-1])
        assert loss(0, 2) == 1
    print('planted proper arcs', tests, 'full and two-slit losses', len(pins), 'units log(121)')


if __name__ == '__main__':
    codewords()
    phase_tests()
    two_slicings()
    open_strips()
    heat_trace()
    planted()
    energy()
    binary_tables()
    if '--lean' in sys.argv:
        lean()
