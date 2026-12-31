"""Finite checks for FX4, FX5, FX8, FX21. Python standard library, no files."""
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import log, prod
from random import Random


def matrix_product(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def two_paths():
    # Enumerate every table. A step is Q / (D*B*8), epsilon=1/8.
    D, B = 3, 2
    perms = list(permutations(range(D)))
    tables = len(perms) ** (2 * B)
    pairs = list(product(range(D), repeat=2))
    points = len(pairs)
    avg = [[[0] * points for _ in pairs] for _ in range(2)]
    for items in product(perms, repeat=2 * B):
        Q = []
        for c in range(2):
            p = [[B] * D for _ in range(D)]
            for perm in items[c * B:(c + 1) * B]:
                for x, y in enumerate(perm):
                    p[x][y] += 7 * D
            assert all(sum(row) == 8 * D * B for row in p)
            Q.append(p)
        for same in [0, 1]:
            for row, (i, j) in enumerate(pairs):
                for col, (k, l) in enumerate(pairs):
                    avg[same][row][col] += Q[0][i][k] * Q[1 - same][j][l]
    den = (D * B * 8) ** 2 * tables
    lam = Fraction(7**2, 8**2 * B)
    uni = Fraction(1, points)
    for same in [0, 1]:
        for a, (i, j) in enumerate(pairs):
            for b, (k, l) in enumerate(pairs):
                peq = Fraction((i == j) == (k == l), D if i == j else D * (D - 1))
                assert Fraction(avg[same][a][b], den) == uni + same * lam * (peq - uni)
    curves = 0
    for n in range(1, 6):
        for flags in product(range(2), repeat=n):
            res = avg[flags[0]]
            for f in flags[1:]:
                res = matrix_product(res, avg[f])
            tr = Fraction(sum(row[i] for i, row in enumerate(res)), den**n)
            assert tr == 1 + prod(flags) * lam**n
            curves += 1
    print(f"FX4 tables={tables} paired_entries={2 * points**2} lambda={lam}")
    print(f"FX5 matching_patterns={curves} lengths=1..5 exact")


def fixed_points():
    # A true two-step cycle and a false one differing in the second step.
    D = 5
    perms = list(permutations(range(D)))
    moments = [0] * 4
    collisions = weight = 0
    # Relabel the second permutation by the inverse of the first.
    # The two composites are independent uniform permutations.
    for a in perms:
        fixed_a = {i for i, j in enumerate(a) if i == j}
        for u in range(4):
            moments[u] += len(fixed_a) ** (u + 1)
        for b in perms:
            common = sum(i == b[i] for i in fixed_a)
            collisions += common
            weight += (common > 0) * len(fixed_a)**2
    count = len(perms)**2
    assert [Fraction(v, len(perms)) for v in moments] == [1, 2, 5, 15]
    assert Fraction(collisions, count) == Fraction(1, D)
    assert Fraction(weight, count)**2 <= Fraction(15, D)
    print(f"FX8 composite_pairs={count} E_common={Fraction(collisions, count)} "
          f"E_F2_bad={Fraction(weight, count)} exact")


def hierarchy():
    # Tiny two-layer test with B=1, D_1=D_2=2, n_x=3, n_y=2, epsilon=1/4.
    # R1 stores one flip bit for each input. In layer two the inputs
    # are neighboring two-bit tables. Average the upper pairs first.
    # These tiny parameters test the integration identities, not FX2.
    levels = 2
    columns = 3
    lam = Fraction(9, 16)
    bound = (1 + lam**2) ** (levels * columns)
    words = list(product(range(2), repeat=2))
    def value(faces):
        total = 0
        for flat in product(range(4), repeat=6):
            rs = [flat[2*i:2*i+2] for i in range(columns)]
            factor = 1
            for i in range(columns):
                # Upper paired conditional trace in units of 1/256.
                factor *= 256 + 81 * (rs[(i + 1) % columns] == rs[i - 1])
                for cs in [faces[i], faces[i - 1]]:
                    # Lower single-channel trace in units of 1/16.
                    flip = ((rs[i][0] >> cs[0]) ^ (rs[i][1] >> cs[1])) & 1
                    factor *= 16 + (-9 if flip else 9)
            total += factor
        return Fraction(total, 4**6 * (256 * 16**2)**columns)
    vals = {}
    for faces in product(words, repeat=columns):
        vals[faces] = value(faces)
        assert 1 <= vals[faces] <= bound
    for faces, z in vals.items():
        assert vals[faces[::-1]] == vals[faces[1:] + faces[:1]] == z
        assert vals[tuple(f[::-1] for f in faces)] == z
    print(f"FX6 two_layers={len(vals)} inputs "
          f"aux_range=[{min(vals.values())},{max(vals.values())}] exact")


def exchange_chain():
    # H=(H0,CH), five Y_i=(U_i,C_i), arbitrary positive nearest-neighbor ring.
    # Enumerate unnormalised masses of every requested marginal.
    rng = Random(297027)
    factors = [[rng.randrange(1, 13) for _ in range(16)] for _ in range(4)]
    rows = {}
    for x in product(range(2), repeat=12):
        y = [2*x[2*i+2]+x[2*i+3] for i in range(5)]
        f = factors[2*x[0]+x[1]]
        rows[x] = prod(f[4*y[i-1]+y[i]] for i in range(5))
    H, H0, CH = (0, 1), (0,), (1,)
    U = [(2*i+2,) for i in range(5)]
    C = [(2*i+3,) for i in range(5)]
    Y = [u+c for u, c in zip(U, C)]
    B, B0 = Y[-1]+Y[1], U[-1]+U[1]
    cache = {}
    def mass(s, row):
        key = tuple(sorted(s))
        assert len(key) == len(set(key))
        if key not in cache:
            agg = Counter()
            for x, w in rows.items():
                agg[tuple(x[i] for i in key)] += w
            cache[key] = agg
        return cache[key][tuple(row[i] for i in key)]
    checks = 0
    for x in rows:
        def ratio(a, b, h):
            return Fraction(mass(h+a+b, x)*mass(h, x), mass(h+a, x)*mass(h+b, x))
        t = ratio(U[0], B0, H)
        assert t == (ratio(U[0], B0, H0)*ratio(CH, U[0], H0+B0)
                     / ratio(CH, U[0], H0))
        assert ratio(Y[0], B, H) == (t*ratio(C[0], B, H+U[0])
             *ratio(C[-1], U[0], H+B0)*ratio(C[1], U[0], H+B0+C[-1]))
        for j in [-1, 0, 1]:
            other = sum((Y[t] for t in range(5) if t != j % 5), ())
            assert ratio(C[j], other, H+U[j]) == ratio(C[j], Y[j-1]+Y[j+1], H+U[j])
        checks += 5
    print(f"FX25-27 ring_rows={len(rows)} exact_pointwise_checks={checks}")


class LazyPermutation:
    """Uniform permutation, with a partial injective map prescribed."""
    def __init__(self, d, rng):
        self.d = d
        self.rng = rng
        self.data = {}
        self.used = set()

    def prescribe(self, x, y):
        if x in self.data:
            assert self.data[x] == y
            return
        assert y not in self.used
        self.used.add(y)
        self.data[x] = y

    def __call__(self, x):
        if x not in self.data:
            v = self.rng.randrange(self.d)
            while v in self.used:
                v = self.rng.randrange(self.d)
            self.prescribe(x, v)
        return self.data[x]


def sample_decoder(d, same, rng):
    # Two y steps. Each index has two inputs and two permutation branches.
    # Condition on no uniform refresh and on the two actual index sequences.
    # If both use identical permutations, the two fixed points have equal
    # total weight on the diagonal and off it (E F = E F(F-1) = 1).
    n = 2
    diagonal = same and rng.randrange(2) == 0
    A = [rng.randrange(d) for _ in range(n)]
    if same:
        B = A if diagonal else [(x + rng.randrange(1, d)) % d for x in A]
    else:
        B = [rng.randrange(d) for _ in range(n)]
    tables = [[LazyPermutation(d, rng) for _ in range(4)] for _ in range(n)]
    idx_a, idx_b = (0, 2), (0, 2) if same else (3, 1)
    for j in range(n):
        tables[j][idx_a[j]].prescribe(A[j], A[(j + 1) % n])
        tables[j][idx_b[j]].prescribe(B[j], B[(j + 1) % n])
    accepted = []
    for i, j in product(range(4), repeat=n):
        if tables[1][j](tables[0][i](A[0])) == A[0]:
            accepted.append((i, j))
    assert idx_a in accepted
    return len(accepted) == 1


def simulate():
    rng = Random(297001)
    trials = 3000
    for d in [16, 128, 1024, 8192]:
        result = [sum(sample_decoder(d, same, rng) for _ in range(trials))
                  for same in [False, True]]
        print(f"posterior_D={d} unique_distinct={result[0]}/{trials} "
              f"unique_same={result[1]}/{trials}")


def peak_entropy():
    n, N = 6, 4
    u = Fraction(2, 3)
    s = (1-u)/N
    p = u+s
    weights = Counter()
    for word in product(range(N), repeat=n):
        changes = sum(a != b for a, b in zip(word, word[1:] + word[:1]))
        weights[changes] += 1
    mass = {r: num*p**(n-r)*s**r for r, num in weights.items()}
    trace = 1 + (N-1)*u**n
    assert sum(mass.values()) == trace
    empty = trace - N*p**n
    assert sum(w for r, w in mass.items() if r) == empty
    er = sum(r*w for r, w in mass.items())/empty
    assert er == n*Fraction(N-1, N)*(1-u)*(1-u**(n-1))/empty
    entropy = sum(-float(w/empty)*log(w/(empty*weights[r])) for r, w in mass.items() if r)
    formula = float(er)*log(1/s) - float(n-er)*log(p) + log(empty)
    assert abs(entropy-formula) < 1e-12
    print(f"FX21 words={N**n} Pr_empty={empty/trace} E_changes={er} "
          f"entropy={entropy:.12f} residual={abs(entropy-formula):.3g}")


if __name__ == "__main__":
    two_paths()
    fixed_points()
    hierarchy()
    exchange_chain()
    peak_entropy()
    simulate()
