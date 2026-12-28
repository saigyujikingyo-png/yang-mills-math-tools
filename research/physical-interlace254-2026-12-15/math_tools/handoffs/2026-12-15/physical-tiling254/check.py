"""Offline finite checks for TIL. Marginals use integer counts throughout."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import prod
from random import Random
from pathlib import Path
import os
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    core = here.parents[3] / 'VerifiedCore'
    release = (core / 'lean-toolchain').read_text().strip()
    assert release == 'leanprover/lean4:v4.32.0'
    libs = sorted((core / '.lake' / 'packages').glob('*/.lake/build/lib/lean'))
    assert libs, 'cached Mathlib required'
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libs)))
    path = here / 'Audit.lean'
    pr = subprocess.run(['elan', 'run', release, 'lean', '-j2',
                         '-DwarningAsError=true', str(path)],
                        stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                        text=True, env=env)
    print(pr.stdout, end='')
    pr.check_returncode()
    names = re.findall(r'^theorem (\w+)', path.read_text(), flags=re.MULTILINE)
    out = re.findall(r"'Tiling254\.(\w+)' depends on axioms: \[([^\]]+)\]", pr.stdout)
    out += [(i, '') for i in re.findall(
        r"'Tiling254\.(\w+)' does not depend on any axioms", pr.stdout)]
    assert len(names) == 26 and sorted(names) == sorted(i for i, _ in out)
    assert all(not ax or set(ax.split(', ')) <= {'propext', 'Classical.choice', 'Quot.sound'}
               for _, ax in out)


def rectangles():
    """On a correlated law the signed color measure is a pure interaction."""
    checks = 0
    for n in range(1, 5):
        signed = {v: prod((1, 1, -2)[x] for x in v) for v in product(range(3), repeat=n)}
        mass = {v: abs(w) + (v[0]-v[-1])**2 for v, w in signed.items()}
        assert sum(signed.values()) == 0
        total = sum(mass.values())
        for masks in product(range(8), repeat=n):
            delta = recentered = size = 0
            for v, sign in signed.items():
                bits = [(m >> i) & 1 for m, i in zip(masks, v)]
                if all(bits):
                    delta += sign
                    size += mass[v]
                recentered += prod(2*b-1 for b in bits)*sign
            assert 2**n * delta == recentered and abs(recentered) <= total
            for guess in (-1, 1):
                err2 = size - guess*delta
                assert size*2**n <= total + err2*2**n
            checks += 1
    return checks


def signed_hitting():
    # Exhaust all hypergraphs with no empty edge. The rational u are below
    # or equal to 2**(1/d); all sums are evaluated after clearing denominators.
    checked = 0
    for d, (a, b) in enumerate(((2, 1), (239, 169), (5, 4), (19, 16)), 1):
        assert b < a and a**d <= 2*b**d
        n = 4
        edges = [i for i in range(1, 1 << n) if i.bit_count() <= d]
        hist = []
        for marks in range(1 << n):
            missed = sum(1 << j for j, e in enumerate(edges) if not marks & e)
            r = marks.bit_count()
            hist.append((missed, a**(n-r)*(b-a)**r))
        for family in range(1 << len(edges)):
            z = sum(w for unseen, w in hist if not unseen & family)
            assert abs(z) <= b**n
            checked += 1
    return checked


def collision():
    """Optimal errors on all pairs of positions under two empirical distributions."""
    ensembles = []
    n = 3
    for words in combinations_with_replacement(range(2**n), 3):
        tab = [[sum((x >> i & 1) == s for x in words) for s in (0, 1)] for i in range(n)]
        pairs = [Counter((x >> i & 1, x >> j & 1) for x in words)
                 for i in range(n) for j in range(i)]
        ensembles.append((tab, pairs))
    checks = 0
    for (tab, pairs), (alt, others) in product(ensembles, repeat=2):
        joint = sum(sum((a & b).values()) for a, b in zip(pairs, others))
        hits = sum(sum(a*b for a, b in zip(v, w)) for v, w in zip(tab, alt))
        assert hits <= 9 + 3*joint
        for ell in (1, 2):
            common = sum(sum(sorted(map(min, v, w), reverse=True)[:ell])
                         for v, w in zip(tab, alt))
            assert common**2 <= n*ell*hits
            checks += 1
    return checks


def transcript_charges():
    """At a fixed outside input every step not using j is determined."""
    tests = 0
    n = 4
    for seed, width in product(range(15), (1, 2, 3)):
        def group(t):
            code = 1
            for bit in t:
                code = 2*code + bit
            return [(code + seed + i) % n for i in range(1 + (seed + code) % width)]
        def transcript(x):
            t = ()
            for step in range(6):
                t += (int((sum(x[i] for i in group(t)) + step + seed) % 3 == 0),)
            return t
        law = Counter()
        for x in product(range(3), repeat=n):
            weight = 1 + (sum(x)**2 + seed) % 7
            t = transcript(x)
            for j in range(7):
                law[t[:j]] += weight
        charges = {}
        for t in sorted(k for k in law if len(k) == 6):
            p = F(law[t], law[()])
            q = [F(1)]*n
            for j in range(6):
                pr = F(law[t[:j+1]], law[t[:j]])
                for i in group(t[:j]):
                    q[i] *= pr
            assert p**width <= prod(q)
            charges[t] = q
        for pos in range(n):
            for y in product(range(3), repeat=n-1):
                valid = {transcript(y[:pos] + (k,) + y[pos:]) for k in range(3)}
                assert sum(charges[t][pos] for t in valid) <= 1
                tests += 1
    masks = 0
    for count in range(2, 17):
        q = 1 << (count-1).bit_length()
        for a in range(count):
            for c in (0, 1):
                assert sorted(k ^ (c*a) for k in range(q)) == list(range(q))
                for b, k in product(range(a), range(q)):
                    assert (k ^ (c*a)) ^ (k ^ (c*b)) == (a^b)*c
                    masks += 1
    return tests, masks


def scores():
    """Signed compression of a uniform diagonal and support of every private cut."""
    checked = 0
    for n in (2, 3):
        for a in product(range(-2, 3), repeat=n):
            for b in product(range(-2, 3), repeat=n):
                norm = sum(a)*sum(b)
                if norm <= 0:
                    continue
                # TV(P,R) = sum (P-R)_+ since R has signed mass one.
                diff = sum(max(0, int(i == j)*norm - n*a[i]*b[j])
                           for i in range(n) for j in range(n))
                assert n*max(0, n*norm-diff)**2 <= (n*norm)**2
                checked += 1
    for b, t in product(range(1, 8), repeat=2):
        d = b*t*t
        overlap = F(b*t, d)
        assert overlap**2 == F(b, d)
        checked += 1
    cuts = 0
    for n in (3, 4, 5):
        for c in (0, 1):
            words = [u for u in product(range(4), repeat=n) if xor(u) == c]
            for tags in product(range(3), repeat=n):
                if 1 not in tags or 2 not in tags:
                    continue
                count = Counter()
                for u in words:
                    key = tuple(xor(x for x, tag in zip(u, tags) if tag == j)
                                for j in range(3))
                    count[key] += 1
                assert len(set(count.values())) == 1
                assert all(a ^ b ^ z == c for z, a, b in count)
                assert len(count) == (16 if 0 in tags else 4)
                cuts += 1
    return checked, cuts


def xor(seq):
    value = 0
    for item in seq:
        value ^= item
    return value


def arcs(n):
    return [sum(1 << ((i+j) % n) for j in range(n//2+1)) for i in range(n)]


def geometry():
    count = blind = 0
    for n in (4, 8, 12, 16):
        windows = arcs(n)
        for visible in range(2**n):
            count += 1
            if any(visible & a == a for a in windows):
                continue
            blind += 1
            assert all(a & ~visible for a in windows)
            if n > 4:
                continue
            hidden = [i for i in range(n) if not (visible >> i & 1)]
            if len(hidden) < 2:
                continue
            extra = 1 << hidden[0]
            laws = []
            for c in (0, 1):
                valid = [[u for u in range(2**n) if (u & a) == u and u.bit_count()%2 == c]
                         for a in windows]
                law = Counter()
                for z in range(2**n):
                    if z.bit_count()%2 != c:
                        continue
                    for u in product(*valid):
                        law[z & (visible | extra), tuple(x & visible for x in u)] += 1
                laws.append(law)
            assert laws[0] == laws[1]
    return count, blind


def swap_blocks(value, width, m):
    # Exchange the second string in each block with the first of its successor.
    mask = 2**width - 1
    for j in range(1, m):
        a, b = (2*j-1)*width, 2*j*width
        delta = (value >> a ^ value >> b) & mask
        value ^= (delta << a) | (delta << b)
    return value


def shells():
    ops = 0
    for width, m in ((1, 5), (2, 4), (3, 3), (4, 3)):
        q = 2**width
        mask = 2**(2*width*(m-1))
        def height(d):
            return (d.bit_length()+2*width-1)//(2*width)
        tab = Counter()
        for x in range(mask):
            y = swap_blocks(x, width, m)
            assert swap_blocks(y, width, m) == x
            for h in range(q):
                j, k = height(x), height(y ^ h)
                assert abs(j-k) <= 1
                tab[j, k] += 1
                ops += 1
        assert tab[0, 0] == 1
        for j in range(1, m):
            nj = (q*q-1)*q**(2*j-2)
            assert tab[j,j+1]*(q+1) == nj*q*q
            assert (tab[j,j]+tab[j,j-1])*(q+1) == nj*q
            assert tab[j,j-1] == tab[j-1,j]
        for j in range(m-1):
            nj = 1 if j == 0 else (q*q-1)*q**(2*j-2)
            nk = (q*q-1)*q**(2*j)
            assert tab[j,j+1]**2 * (q*q-1) <= q*q*nj*nk
    return ops


def linear_rank(vectors):
    pivots = {}
    for x in vectors:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)


def paths():
    """Fixed-seed tests of flag automorphisms and whole-window couplings."""
    rng = Random(254)
    n, width, m = 8, 10, 7
    windows = arcs(n)
    bits = 2*width*m
    one = 2**n-1
    def low_sum(size, k, target):
        out = [rng.getrandbits(k) for _ in range(size-1)]
        return out+[xor(out)^target]
    def flag():
        result = []
        for j in range(m):
            base = 2*width*j
            for _ in range(100):
                i, l = rng.sample(range(base, base+2*width), 2)
                result.append((i, l))
        for _ in range(250):
            i = rng.randrange(bits)
            j = rng.randrange(i//(2*width)*(2*width), bits)
            if j != i:
                result.append((i, j))
        return result
    def apply(moves, v):
        for i, j in moves:
            v ^= (v >> j & 1) << i
        return v
    def move(x):
        return swap_blocks(x, width, m)
    def inj(z, u):
        return z*one ^ u
    def top(x):
        return x >> (bits-2*width)
    checks = full = 0
    for trial in range(70):
        hidden = {trial % n, (trial + n//2) % n}
        visible = one ^ sum(1 << t for t in hidden)
        target = trial % n
        pos = (trial + n//2) % n
        dart = [min(i for i in hidden if a >> i & 1) for a in windows]
        c = trial % 2
        z = low_sum(n, 1, c)
        zz = [v ^ (i == pos) for i, v in enumerate(z)]
        v = low_sum(n, bits, 0)
        vv = v[:]
        assert z[target] == zz[target] and v[target] == vv[target]
        basis = []
        for t in range(1, m):
            left, right = flag(), flag()
            s, b = low_sum(n, 1, 0), low_sum(n, bits, 0)
            rr = right[::-1]
            u, uu = [0]*n, [0]*n
            for j, a in enumerate(windows):
                choices = low_sum(a.bit_count(), 1, c)
                for i in range(n):
                    if a >> i & 1:
                        digit = choices.pop() << j
                        u[i] ^= digit
                        uu[i] ^= digit
                uu[dart[j]] ^= (1 << j)
            assert all((uu[i]^u[i]) == sum(1 << j for j in range(n) if dart[j] == i)
                       for i in range(n))
            assert xor(u) == c*one and xor(uu) == (1-c)*one
            old = v
            def forward(vec, symbols, records):
                return [apply(rr, move(apply(left, x))^h^inj(y, a))
                        for x, y, h, a in zip(vec, symbols, b, records)]
            v, vv = forward(v, z, u), forward(vv, zz, uu)
            z = [a^b0 for a, b0 in zip(z, s)]
            zz = [a^b0 for a, b0 in zip(zz, s)]
            assert xor(v) == xor(vv) == 0
            for i in range(n):
                rb = move(b[i]) ^ inj(s[i], 0)
                assert apply(left, old[i]) == move(apply(right, v[i])) ^ rb ^ inj(z[i], u[i])
                assert top(v[i]) == top(vv[i])
                assert (v[i] ^ vv[i]).bit_length() <= 2*t*width
                if visible >> i & 1:
                    assert v[i] == vv[i] and z[i] == zz[i] and u[i] == uu[i]
                checks += 1
            basis = [apply(rr, move(apply(left, x))) for x in basis]
            basis.extend(apply(rr, 1 << j) for j in range(n))
            full += linear_rank(basis) == n*t
    assert 70 < full <= (m-1)*70
    return checks, full


if __name__ == '__main__':
    print('rectangle centering', rectangles())
    print('signed hitting', signed_hitting())
    print('collision tables', collision())
    print('adaptive charges and position masks', transcript_charges())
    print('signed ranks and cuts', scores())
    print('time subsets and blind subsets', geometry())
    print('shell transitions', shells())
    print('private steps and injective prefixes', paths())
    if '--lean' in sys.argv:
        lean()
