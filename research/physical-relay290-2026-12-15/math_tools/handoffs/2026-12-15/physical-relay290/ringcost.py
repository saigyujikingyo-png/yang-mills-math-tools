"""Small exhaustive checks for RC3--18. Uses integer tables and the standard library."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import cos, fsum, log, log1p, pi, sqrt
from random import Random

TOL = 3e-10
worst = 0.0
counts = Counter()


def close(a, b, tag):
    global worst
    error = abs(a - b)
    worst = max(worst, error)
    if not error < TOL:
        raise ArithmeticError((tag, a, b, error))
    counts[tag] += 1


def entropy(weights):
    total = sum(weights)
    return fsum((v / total) * log(total / v) for v in weights if v)


class Table:
    """Coordinates are bits. A variable is a bit mask, the empty variable is 0."""
    def __init__(self, rows):
        self.rows = rows
        self.total = sum(w for mask, w in rows)

    @lru_cache(None)
    def marginal(self, mask):
        out = Counter()
        for z, w in self.rows:
            out[z & mask] += w
        return out

    @lru_cache(None)
    def h(self, mask):
        return entropy(self.marginal(mask).values())

    def mi(self, a, b, c=0):
        assert not ((a & b) | (a & c) | (b & c))
        return self.h(a | c) + self.h(b | c) - self.h(c) - self.h(a | b | c)

    def tc(self, a, b):
        return self.h(a) + self.h(b) - self.h(a | b)

    def likelihood(self, z, a, c=0):
        assert a & c == 0
        return self.marginal(a | c)[z & (a | c)] / self.marginal(c)[z & c]


def power(t):
    # W = 2 I + all-ones on three letters
    return [[(5**t - 2**t) // 3 + (2**t if i == j else 0)
             for j in range(3)] for i in range(3)]


def heat():
    for gaps in [(1, 2, 3, 1), (2, 1, 1, 1, 3, 2), (1,) * 8, (2, 2, 2, 3)]:
        t = sum(gaps)
        z = 5**t + 2 * 2**t
        steps = [power(g) for g in gaps]
        marg = [Counter(), Counter()]
        joint = []
        for value in product(range(3), repeat=len(gaps)):
            w = 1
            for n, step in enumerate(steps):
                w *= step[value[n - 1]][value[n]]
            joint.append(w)
            for bit in range(2):
                marg[bit][value[bit::2]] += w
        assert sum(joint) == z
        i0 = sum(entropy(m.values()) for m in marg) - entropy(joint)

        def pair(v):
            a, b = power(v), power(t - v)
            return [a[i][j] * b[i][j] / z for i in range(3) for j in range(3)]

        def ell(v):
            a = sum(power(v), [])
            return fsum(p * log(w) for p, w in zip(pair(v), a))

        # gaps connect vertex n-1 to n, so both colors use consecutive pairs.
        out = log(z)
        for i, v in enumerate(gaps):
            w = v + gaps[i - 1]
            out += ell(v) - ell(w)
            a, b = sum(power(v), []), sum(power(w), [])
            common = [min(x, y) for x, y in zip(pair(v), pair(w))]
            lhs = fsum(m * log(x / y) for m, x, y in zip(common, a, b))
            rhs = (5**(t+v-w)+2*2**(t+v-w))/z - fsum(common)
            assert lhs <= rhs + TOL
            counts["RC4"] += 1
        close(out, i0, "RC3")


def wall_tables():
    # Two gaps with one pair of walls and two sparse bits each.
    a, s, b, r, x1, x2, v1, v2, h1, h2, h3, h4 = [1 << n for n in range(12)]
    x, v, h, k = x1 | x2, v1 | v2, h1 | h2, h3 | h4
    for seed in range(5):
        rng = Random(seed)
        factors = [(a | s | x), (b | r | v), (x1 | v1 | h), (x2 | v2 | k)]
        costs = [{z & factor: rng.randrange(1, 17) for z in range(4096)}
                 for factor in factors]
        rows = []
        for z in range(4096):
            w = 1
            for m, cost in zip(factors, costs):
                w *= cost[z & m]
            rows.append((z, w))
        tab = Table(rows)
        mi, tc = tab.mi, tab.tc
        before = mi(a | s, b | r, h | k)
        after = mi(a, b, s | r | h | k)
        close(before - after, mi(s, r, h | k) + mi(a, r, h | k | s)
              + mi(s, b, h | k | r), "RC7")
        assert before <= mi(x, v, h | k) + TOL
        close(mi(x, v, h | k) - mi(x1, v1, h) - mi(x2, v2, k),
              tc(x1 | v1, x2 | v2) + tc(h, k)
              - tc(x1 | h, x2 | k) - tc(v1 | h, v2 | k), "RC8")

        def info(z, c):
            return log(tab.likelihood(z, x1, c | v1) / tab.likelihood(z, x1, c))

        sum_charge = 0
        trial = 0
        for z, w in rows:
            score = 0
            for obs, old in ((h1, 0), (h2, h1)):
                u = [tab.likelihood(z, obs, old | given)
                     for given in (x1 | v1, 0, x1, v1)]
                score += log(u[0] * u[1] / (u[2] * u[3]))
                trial += w * log(4 * u[0] * u[1]) / tab.total
            close(score, info(z, h) - info(z, 0), "RC10 point")
            def ii(u, wvar, cond=0):
                return log(tab.likelihood(z, u, wvar | cond) /
                           tab.likelihood(z, u, cond))

            def excess(u1, u2):
                return log(tab.likelihood(z, u1 | u2, h | k) /
                           (tab.likelihood(z, u1, h) * tab.likelihood(z, u2, k)))

            outer = ii(x, v, h | k) - ii(a | s, b | r, h | k)
            close(outer, ii(x, v, h | k | b | r) + ii(x, b | r, h | k | a | s),
                  "RC21 Markov")
            gap = ii(x, v, h | k) - ii(x1, v1, h) - ii(x2, v2, k)
            close(gap, ii(x1 | v1, x2 | v2) - ii(h, k) - excess(x1, x2)
                  - excess(v1, v2), "RC21 separate")
            sum_charge += w * score / tab.total
        close(sum_charge, mi(x1, v1, h) - mi(x1, v1), "RC10 mean")
        assert trial + TOL >= sum_charge
        counts["RC11"] += 1

    # X and V independent signs, p(theta|X,V)=1+rho X V cos theta.
    for rho in (.12, .36, .64, .88, .98):
        n = 4096
        vals = [1 + rho * cos(2*pi*j/n) for j in range(n)]
        charge = fsum(v * log(v) for v in vals) / n
        # integrated Fisher term with u = exp(-t), using 2n Simpson panels.
        val = lambda u: rho**2 / (2 * (1 + sqrt(1 - rho**2 * u)))
        integrated = (val(0) + val(1) + fsum(
            (2 + 2 * (j % 2)) * val(j / (2*n)) for j in range(1, 2*n))) / (6*n)
        close(charge, integrated, "RC12")


def transfer():
    for m in range(1, 6):
        for x in range(1 << m):
            for y in range(1 << m):
                total = 0
                for z in range(1 << m):
                    prev = ((z << 1) & ((1 << m) - 1)) | (z >> (m-1))
                    q = x ^ y ^ z ^ prev
                    total += 5**(m - q.bit_count())
                sign = (-1)**((x ^ y).bit_count())
                assert total == 2**m * (3**m + sign * 2**m)
                counts["RC14 step"] += 1


def flow(nx, nt, masks):
    # Two-dimensional collapsed flow, same component-counting rule as RC14.
    # The two suppressed periodic directions give loops with zero divergence.
    n = nx * nt
    tbit = lambda x, t: 1 << (nx * (t % nt) + x % nx)
    xbit = lambda x, t: tbit(x, t) << n
    row = lambda t: sum(tbit(x, t) for x in range(nx))
    x, v = (sum(xbit(i, t) for t in range(nt)) for i in (nx-1, nx-2))
    vertices = [(i, t) for t in range(nt) for i in range(nx)]
    stars = [tbit(i, t) | tbit(i, t-1) | xbit(i, t) | xbit(i-1, t)
             for i, t in vertices]
    rows = []
    defects, labels = Counter(), Counter()
    for z in range(1 << (2*n)):
        q = sum(((z & star).bit_count() % 2) << j for j, star in enumerate(stars))
        w = 5**(n - q.bit_count())
        defects[q] += w
        j = tuple((z & row(t)).bit_count() % 2 for t in range(nt))
        labels[j] += w
        rows.append((z, w))
    tab = Table(rows)
    # Weight 5 or 1 corresponds to k(0)=5/4, k(1)=1/4.
    assert defects[0] * 4**n * (3**n + 2**n) == tab.total * 5**n * 2**(n+1)
    single = sum(w for d, w in defects.items() if d & 1)
    close(single / tab.total, (1/4)*((3/2)**(n-1)-1)/((3/2)**n + 1), "RC15")
    if nt == 3 and nx == 3:
        a, b, c = tbit(0, 1), tbit(1, 1), tbit(2, 1)
        ends = row(0) | row(2)
        jends = Counter()
        for j, w in labels.items():
            jends[j[0], j[2]] += w
        close(tab.mi(a, b, c | ends),
              log(2) - entropy(labels.values()) + entropy(jends.values()), "RC16")
        close(tab.mi(a, b, ends), 0, "RC16 gap")
        close(tab.mi(a, b, ends | c) - tab.mi(a, b, c),
              tab.mi(ends, b, a | c) - tab.mi(ends, b, c), "RC6")
    strip = [sum(tbit(i, t) for i in range(nx-1)) for t in range(nt)]
    hbits = [tbit(i, t) for t in range(nt) for i in range(nx-1)]
    for mask in masks:
        h = sum(bit for j, bit in enumerate(hbits) if (mask >> j) & 1)
        active = [t for t in range(nt) if h & strip[t] == strip[t]]
        if not active:
            active = [nt-1]
        # Time-directed edge t exits vertex t, so a component ends just before it.
        components = []
        for i, t in enumerate(active):
            start = active[i-1]
            length = (t - start) % nt or nt
            components.append(sum(strip[(start + j) % nt] for j in range(1, length+1)))
        sums = Counter()
        for q, w in defects.items():
            sums[tuple((q & comp).bit_count() % 2 for comp in components)] += w
        close(tab.mi(x, v, h), len(components)*log(2) - entropy(sums.values()), "RC17")
        close(tab.mi(x, h), 0, "RC17 left")
        close(tab.mi(v, h), 0, "RC17 right")
    tab.h.cache_clear()
    tab.marginal.cache_clear()
    counts["flow states"] += len(rows)


def masks_and_gaussian():
    lengths = [2, 3, 4]
    for z in (0, .12, .35, .65, .91, 1):
        mean = 0
        for bits in product((0, 1), repeat=sum(lengths)):
            cuts = sum(all(bits[sum(lengths[:i]):sum(lengths[:i+1])]) for i in range(3))
            mean += max(cuts-1, 0) * z**sum(bits) * (1-z)**(len(bits)-sum(bits))
        prob0 = 1
        for m in lengths:
            prob0 *= 1-z**m
        close(mean, fsum(z**m for m in lengths)-1+prob0, "mask")
        # Binary flat flow. Complete rows carry the differences of row parities.
        # An unannounced replacement by a Haar bit has probability 1-z per edge.
        noise = Counter()
        for parity in product((0, 1), repeat=len(lengths)):
            prob = 1
            for i, bit in enumerate(parity):
                prob *= (1 + (-1)**bit * z**lengths[i]) / 2
            noise[tuple(bit ^ parity[0] for bit in parity[1:])] += prob
        hidden = (len(lengths)-1) * log(2) - entropy(noise.values())
        assert -TOL <= hidden <= mean * log(2) + TOL
        counts["RC20 discrete bound"] += 1
    # 4-cycle precision with equal nonzero offdiagonals -p. Conditioning
    # on node 2 removes half the connecting paths between nodes 1 and 3.
    for p in (.01, .12, .25, .36, .49):
        for m in (1, 2):
            r = m * p*p/(1-m*p*p)
            exact = -log1p(-r*r)
            walk = fsum(((2*m*p*p)**j - 2*(m*p*p)**j)/j for j in range(1, 1500))
            close(walk, exact, "RC18")
        assert (p*p/(1-p*p)) < 2*p*p/(1-2*p*p)


if __name__ == "__main__":
    heat()
    wall_tables()
    transfer()
    flow(2, 3, range(8))
    flow(3, 2, range(16))
    flow(3, 3, (0, 3, 15, 55, 63))
    masks_and_gaussian()
    for key, number in sorted(counts.items()):
        print(f"{key}  {number}")
    print(f"maximum absolute error  {worst:.3g}")
