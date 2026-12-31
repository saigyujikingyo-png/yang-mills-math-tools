"""Finite checks of SI1, SI6, SI8–SI12 and the actual lattice separations."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import exp, log, prod


def masked_word():
    stars = (-1, 0, 1)
    p = Counter()
    for j in product(stars, repeat=4):
        for k in range(4):
            d = (sum((i + 1) * a for i, a in enumerate(j)) + k) % 5
            mask = tuple((j[(i + 1) % 4] + k + i) % 2 for i in range(4))
            w = tuple(a if f else -1 for a, f in zip(j, mask))
            wc = tuple(-1 if f else a for a, f in zip(j, mask))
            p[j, w, wc, d] += 1 + ((k + 2) * prod(a + 2 for a in j)) % 9
    joint, pw, pc, pd, pwd, ps, pj = (Counter() for _ in range(7))
    for (j, w, wc, d), r in p.items():
        joint[w, wc] += r
        pw[w] += r
        pc[wc] += r
        pd[d] += r
        pwd[w, d] += r
        pj[j] += r
        for i, a in enumerate(j):
            ps[i, a, d] += r

    total = sum(p.values())
    q = {-1: F(1, 2), 0: F(2, 5), 1: F(1, 10)}
    for d in pd:
        assert sum(prod(F(ps[i, a, d], pd[d]) for i, a in enumerate(w) if a != -1)
                   for w in product(stars, repeat=4)) <= 2**4
    moment = 0
    for (j, w, wc, d), r in p.items():
        assert joint[w, wc] <= pj[j]
        assert all(a == (x if y == -1 else y) for a, x, y in zip(j, w, wc))
        cond = [F(ps[i, a, d], pd[d]) for i, a in enumerate(j)]
        indices = [i for i, a in enumerate(w) if a != -1]
        post = prod(cond[i] for i in indices)
        loss = prod(max(1, cond[i] / q[j[i]]) for i in indices)
        neg = prod(max(1, q[j[i]] / cond[i]) for i in indices)
        corr = F(pwd[w, d] * total, pw[w] * pd[d])
        code_ratio = F(pw[w], total) / prod(q[j[i]] for i in indices)
        tail_ratio = post * F(pd[d], pwd[w, d])
        assert loss == corr * code_ratio * tail_ratio * neg
        moment += F(r, total) * tail_ratio
    assert moment <= 2**4
    print("SI1 masked words", len(p), "posterior product moment", f"{float(moment):.8f}")


def cap_tables():
    # Each local token or extra token is worth its length in unit levels.
    # Compare the actual optimal subset under two simultaneous budgets.
    n_cases = subsets = 0
    for den, num in ((2, 1), (3, 1), (3, 2)):
        rho = F(num, den)
        for lengths in product((1, 2, 4), repeat=3):
            tokens = [(r, j >= num) for r in lengths for j in range(den)]
            best = Counter()
            for flags in product((0, 1), repeat=len(tokens)):
                taken = [t for t, f in zip(tokens, flags) if f]
                cost = len(taken), sum(remote for _, remote in taken)
                best[cost] = max(best[cost], sum(r for r, _ in taken))
                subsets += 1
            for C in range(len(tokens) + 1):
                for Q in range(len(tokens) + 1):
                    exact = max(v for (c, q), v in best.items() if c <= C and q <= Q)
                    profile = [sum(z <= r for r, _ in tokens) for z in range(1, 5)]
                    formula = sum(min(C, t, rho * t + Q) for t in profile)
                    if Q >= (1 - rho) * C:
                        split = sum(min(C, t) for t in profile)
                    else:
                        split = sum(min(C - Q, rho * t) + min(Q, (1 - rho) * t)
                                    for t in profile)
                    assert exact == formula == split
                    n_cases += 1
    print("SI6 cardinalities", n_cases, "selections", subsets)
    x, C, rho = 1, .25, .5
    print("SI6 full / separate / joint",
          f"{C * (1 + log(x/C)):.9f}", f"{rho:.9f}",
          f"{C * (1 + log(x*rho/C)):.9f}")
    for h in (0, log(2), 1.5):
        for x in (.125, .6, 1):
            for C in (0, .05, .13, .36, .8, 1):
                floor = x * exp(-h)
                fh = floor if C >= floor else (0 if C == 0 else C*(1+log(floor/C)))
                assert (abs(fh-floor) < 1e-12) == (C >= floor)
    print("SI7 one-sided threshold checks", 3 * 3 * 6)


class Table:
    def __init__(self, weights):
        self.weights = weights

    @lru_cache(None)
    def margin(self, fields):
        c = Counter()
        for row, weight in self.weights.items():
            c[tuple(row[i] for i in fields)] += weight
        return c

    def mass(self, row, fields):
        return self.margin(tuple(fields))[tuple(row[i] for i in fields)]

    def ratio(self, row, a, b, h=()):
        return F(self.mass(row, a+b+h) * self.mass(row, h),
                 self.mass(row, a+h) * self.mass(row, b+h))


def actual_densities():
    # X,Y, two core observations, latent boundary values, two private slices,
    # stochastic W. All thermal atoms strictly positive before selection.
    weights = {}
    for row in product(range(2), repeat=9):
        x, y, u, v, left, right, a, c, w = row
        weights[row] = ((1+x+y+3*(u == v)) * (2+left*u+right*v+3*(left == right))
                        * (2+5*(a == (x ^ y ^ left))) * (1+4*(c == (x ^ y ^ right)))
                        * (1+3*(w == (a ^ c ^ u ^ y))))
    mu = Table(weights)
    p = Table({r: v for r, v in weights.items() if r[0] or r[1] or (r[6] == r[7])})
    X, Y, U, V, B0, B1, A0, A1, W = ((i,) for i in range(9))
    H, cores = X+Y, U+V
    prv = ((U, V, B0, A0), (V, U+A0, B1, A1))
    allread = H+cores+A0+A1
    assert sum(p.weights.values()) * 3 >= sum(weights.values())
    checks = 0
    for row in weights:
        for core, extra, boundary, a in prv:
            assert mu.ratio(row, a, core+extra, H+boundary) == 1
            left = mu.ratio(row, a, extra, H+core)
            right = (mu.ratio(row, a, boundary, H) /
                     mu.ratio(row, a, core, H) /
                     mu.ratio(row, a, boundary, H+core+extra))
            assert left == right
            checks += 2
    for row in p.weights:
        def f(a, b, h=()):
            return p.ratio(row, a, b, h)
        delta = 1
        for core, extra, boundary, a in prv:
            lhs = f(W, a, H+core) / f(W, a, H+core+extra)
            rhs = f(a, extra, H+core) / f(a, extra, H+core+W)
            assert lhs == rhs
            delta *= lhs
            checks += 1
        raw = f(W, H+U+A0) * f(W, H+V+A1)
        chain = f(W, allread) * f(W, H+U) * f(W, H+V) / f(W, H+cores)
        assert raw == chain * delta
        bridge = f(W, H+U) * f(W, H+V) / f(W, H+cores)
        rhs = (f(W, X) * f(U, V, X) / f(U, V, X+W)
               * f(W, Y, X+U) * f(W, Y, X+V) / f(W, Y, X+cores))
        assert bridge == rhs
        checks += 2
    print("SI8/9/12 rational factorizations", checks, "states", len(weights),
          "selected", len(p.weights))


def private_cells_and_coins():
    # A single selector bit is allowed to look at the output's private coin.
    weights = {}
    for field in product(range(2), repeat=5):
        h, *cells = field
        for coin in range(2):
            msg = cells[0] ^ cells[2]
            output = msg ^ coin ^ h
            target = (1+sum(cells)) if output else 0
            row = field + (msg, output, target)
            weights[row] = (1 + h) * prod(1 + i + 3*(bit == h) for i, bit in enumerate(cells))
    mu = Table(weights)
    p = Table({r: n for r, n in weights.items() if r[0] or r[2] or r[4]})
    H, priv, msg, out, W = (0,), (1, 2, 3, 4), (5,), (6,), (7,)
    full = H + priv
    ncheck = 0
    for row in p.weights:
        def f(a, b, h=()):
            return p.ratio(row, a, b, h)
        assert f(priv, out, H+msg) == 1
        assert (f(W, out, H+msg) * f(priv, out, H+msg+W)
                == f(W, out, full+msg))
        assert f(W, out, full+msg) <= F(p.mass(row, full+msg), p.mass(row, full+msg+W))
        lhs = f(W, full) / f(W, H)
        rhs = 1
        for i, a in enumerate(priv):
            before, after = priv[:i], priv[i+1:]
            assert mu.ratio(row, (a,), after, H+before) == 1
            rhs *= (f(W, full) / f(W, H+before+after)
                    * f((a,), after, H+before) / f((a,), after, H+before+W))
        assert lhs == rhs
        ncheck += 8
    print("SI2a/13 masked private coin and cell identities", ncheck)


def weakest():
    nchecks = 0
    # h_+=p, h_-=q. A separate longer trial on each side is also present.
    # Work on a true circle. A segment whose end wraps has one interior list.
    for n in (16, 21, 27, 35):
        for begin in (0, n-5, n//2):
            for length in range(12, n):
                interior = [(begin + j) % n for j in range(4, length-3)]
                m = len(interior)
                assert len(set(interior)) == m
                scores = {(j, k): (19*interior[j] + 7*interior[k] + n) % 71
                          for j in range(m) for k in range(j+1, m)}
                minimum = min(scores.values())
                for plus, minus in product(range(1, 8), repeat=2):
                    count = 0
                    for t in range(m):
                        valid = [(t, t+r) for r in (plus, plus+2) if t+r < m]
                        valid += [(t-r, t) for r in (minus, minus+1) if t-r >= 0]
                        if valid:
                            count += 1
                            assert min(scores[pair] for pair in valid) >= minimum
                    assert count == (max(0, m-plus)+max(0, m-minus)-max(0, m-minus-plus))
                    nchecks += 1
    print("SI21/22 cyclic segment and union counts", nchecks)


def lattice_case(lengths, active, axial, cuts):
    """Classify an edge by all incident hypercubes, then visit every face."""
    dirs = tuple(range(4))
    steps = [[(i, 1)] for i in dirs]

    def shifted(p, changes):
        out = list(p)
        for i, delta in changes:
            out[i] = (out[i]+delta) % lengths[i]
        return tuple(out)

    shifts = {d: tuple(tuple((j, -1) for j, b in zip((a for a in dirs if a != d), bits) if b)
                       for bits in product((0, 1), repeat=3)) for d in dirs}
    pts = tuple(product(*(range(n) for n in lengths)))
    states = {}
    counts = Counter()
    for p in pts:
        for i in dirs:
            howmany = sum(active(shifted(p, delta)) for delta in shifts[i])
            role = 'outside' if howmany == 0 else ('inside' if howmany == 8 else 'wall')
            states[p, i] = role
            counts[role] += 1
            if p[axial] == cuts[1] and i != axial and role == 'inside':
                counts['middle'] += 1
            if p[axial] in (cuts[0], cuts[2]) and i != axial:
                assert role != 'inside'
                if role == 'wall':
                    counts['end'] += 1
    for p in pts:
        for i, j in combinations(dirs, 2):
            roles = {states[p, i], states[p, j], states[shifted(p, steps[i]), j],
                     states[shifted(p, steps[j]), i]}
            assert not {'outside', 'inside'} <= roles
            counts['faces'] += 1
    assert counts['wall'] > counts['end'] > counts['middle'] > 0
    return counts


def separation():
    counts = Counter()
    for width in (1, 2, 3):
        for r in (1, 2):
            counts.update(lattice_case(
                (8, 8, 4, 3),
                lambda p: 1 <= p[0] < 1+width and 4-r <= p[1] < 4+r,
                1, (4-r, 4, 4+r)))
    for shift in (0, 1, 2):
        for r in (1, 2):
            def active(p):
                x, y, z, _ = p
                return (1 <= x < 9 and 1+shift <= y < 11+shift
                        and not (3 <= x < 7 and 4 <= y < 8)
                        and 4-r <= z < 4+r)
            counts.update(lattice_case((10, 14, 8, 3), active, 2, (4-r, 4, 4+r)))
    print("SI8 rectangle and off-center rim", 12, "layouts", sorted(counts.items()))
    # Width in lattice steps w=256, old collar delta=24, k_y=4, dy=1.
    # Endpoint membership applies to the whole support of a tangential edge.
    w, delta = 256, 24
    comparisons = 0
    for off in range(4):
        for pos in range(w):
            for length in (0, 1):
                old = all(delta <= (y-off) % w <= w-delta for y in (pos, pos+length))
                new = all(delta/2 <= y % w <= w-delta/2 for y in (pos, pos+length))
                separated = all(delta/4 <= (y-off) % w <= w-delta/4 for y in (pos, pos+length))
                assert not old or new
                assert not new or separated
                comparisons += 1
    print("SI12 fixed-core containment", comparisons, "edge supports")
    assert F(4, 1) / (1 - F(1, 4)) == F(16, 3)
    print("SI18 two-axis coefficient", F(16, 3), "old", 144)


if __name__ == "__main__":
    masked_word()
    cap_tables()
    actual_densities()
    private_cells_and_coins()
    weakest()
    separation()
