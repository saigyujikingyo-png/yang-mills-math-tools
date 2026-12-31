"""Finite checks for SR1--28. Run with python3 -IB reset.py."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import log, prod, exp, fsum, log1p
from fractions import Fraction
from functools import lru_cache


TOL = 4e-10
worst = 0.0


def equal(x, y):
    global worst
    err = abs(float(x-y))
    worst = max(worst, err)
    assert err < TOL, (x, y, err)


def cycle(w, n):
    for x in product(range(len(w)), repeat=n):
        yield x, prod(w[v][x[(i+1) % n]] for i, v in enumerate(x))


def mm(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in zip(*b))
                 for row in a)


def check_circles():
    # Strict positive, PSD, nonuniform top vector. Three states.
    w = ((6, 2, 1), (2, 9, 2), (1, 2, 6))
    powers = [tuple(tuple(int(i == j) for j in range(3)) for i in range(3))]
    for _ in range(10):
        powers.append(mm(w, powers[-1]))

    def observation(n):
        z = 0
        arcs = Counter()
        ids = Counter()
        stationary = Counter()
        for x, weight in cycle(w, n):
            arcs[x[:5]] += weight
            z += weight
            if len(set(x)) == 1:
                ids[x[0]] += weight
            else:
                stationary[(x[0], x[1])] += weight
        assert z == sum(powers[n][j][j] for j in range(3))
        assert all(ids[i] == w[i][i]**n for i in range(3))
        for (i, j), weight in stationary.items():
            assert weight == w[i][j]*powers[n-1][j][i] - int(i == j)*w[i][i]**n
        return z, arcs

    z0, y0 = observation(8)
    z, y = observation(10)
    cap = log(3)
    for prior in ((1, 1, 1), (1, 6, 4), (0, 1, 20)):
        cost = 0
        budget = Fraction(0)
        for arc, u in y.items():
            i, j = arc[0], arc[-1]
            expected = Fraction(powers[6][j][i]*z0, powers[4][j][i]*z)
            assert Fraction(u*z0, y0[arc]*z) == expected
            score = max(1, Fraction(3*prior[i], sum(prior))) if len(set(arc)) == 1 else 3
            cost += u*max(0, log(score)-min(cap, max(0, log(expected))))/z
            budget += Fraction(y0[arc]*score, z0)
        assert cost <= log(1+budget)+TOL  # SR19
    print("circle", 3**8+3**10, "paths,", 3*len(y), "endpoint and score tests")


def check_starts():
    # p and l are small analogues of the two block lengths.
    n, p, l, radius = 11, 2, 4, 6
    positive = {1, 2}
    count = fits = missing = 0
    samples = {}
    for x in product(range(3), repeat=n):
        def read(j, width):
            v = x[j % n]
            return v if v in positive and all(x[(j+h) % n] == v for h in range(width)) else 0

        def start(j):
            v = read(j, l)
            return v if v != x[(j-1) % n] else 0

        count += 1
        y = [read(j, p) for j in range(n)]
        starts = [start(j) for j in range(n)]
        assert sum(bool(v) for v in starts) <= sum(y[j] and y[j] != y[(j+1) % n]
                                                   for j in range(n))
        gaps = [bool(starts[j]) and all(not y[(j-r) % n] for r in range(1, radius+1))
                for j in range(n)]
        assert sum(gaps[:radius+1]) <= 1
        if not starts[0]:
            continue
        assert all(not y[-j] for j in range(1, p))
        if gaps[0]:
            missing += 1
            continue
        r = next(j for j in range(p, radius+1) if y[-j])
        key = r, y[-r], x[-radius-1:-r]
        history = tuple(starts[-radius:])
        assert samples.setdefault(key, history) == history
        fits += 1
    assert missing and fits
    print("overlap", count, "words,", fits, "pasts,", missing, "no earlier block")


class Table:
    def __init__(self, rows):
        self.rows = tuple(rows)
        self.z = sum(p for _, p in rows)

    @lru_cache(None)
    def marginal(self, inds):
        out = Counter()
        for x, p in self.rows:
            out[self.val(x, inds)] += p
        return out

    @staticmethod
    def val(x, inds):
        return tuple(x[j] for j in inds)

    def m(self, x, inds):
        return self.marginal(inds)[self.val(x, inds)]

    def ratio(self, x, a, b, c=()):
        return Fraction(self.m(x, a+b+c)*self.m(x, c), self.m(x, a+c)*self.m(x, b+c))

    def total(self, x, groups, c=()):
        return Fraction(self.m(x, sum(groups, ())+c)*self.m(x, c)**(len(groups)-1),
                        prod(self.m(x, g+c) for g in groups))

    def avg(self, f):
        return fsum(p*f(x) for x, p in self.rows)/self.z

    def mi(self, a, b, c=()):
        return self.avg(lambda x: log(self.ratio(x, a, b, c)))


def check_grid():
    # Two independent strips given one pin, each cyclic Markov with four sections.
    # Last column is a private binary report of the entire configuration.
    rows = []
    for pin, *bits in product(range(2), repeat=9):
        weight = 1+pin
        for offset in (0, 4):
            for j in range(4):
                v, w = bits[offset+j], bits[offset+(j+1) % 4]
                weight *= (1 + (1+pin)*(v == w) + (j+1)*v)
        bit = (sum(bits)+pin) % 2
        for report in (0, 1):
            rows.append(((pin, *bits, report), weight*(1+3*(report == bit))))
    mu = Table(rows)
    screened = Table([(x, p) for x, p in rows if (sum(x[1:9])+x[0]) % 3])
    w, h = (9,), (0,)
    walls = tuple((i, i+4) for i in range(1, 5))
    all_walls = sum(walls, ())
    strips = ((1, 2, 3, 4), (5, 6, 7, 8))
    violations = 0
    for x, _ in rows:
        assert mu.ratio(x, *strips, h) == 1
        for strip in strips:
            for j in range(4):
                v, other = strip[j], strip[(j+2) % 4]
                nb = (strip[j-1], strip[(j+1) % 4])
                assert mu.ratio(x, (v,), (other,), nb+h) == 1
        assert mu.total(x, walls, h) == prod(mu.total(x, tuple((v,) for v in s), h)
                                             for s in strips)
    for x, _ in screened.rows:
        violations += screened.ratio(x, *strips, h) != 1
        delta = prod(screened.ratio(x, w, v, h) for v in walls)/screened.ratio(x, w, all_walls, h)
        assert delta == screened.total(x, walls, h)/screened.total(x, walls, h+w)
    p_event = screened.z/mu.z
    assert violations
    assert screened.mi(*strips, h) <= log(2)/p_event+TOL
    lhs = sum(screened.mi(w, s, h) for s in walls)
    tc = mu.avg(lambda x: log(mu.total(x, walls, h)))
    local = sum(mu.mi((s[j],), (s[j-1], s[(j+1) % 4]), h)
                for s in strips for j in range(4))
    assert tc <= local+TOL
    assert lhs <= screened.mi(w, all_walls, h)+(tc+3*log(2))/p_event+TOL
    one, two = strips
    # Exact cost of using full complements in the two-column entropy step.
    a = screened.mi(w, one+two, h)
    b = screened.mi(w, one, h+two)+screened.mi(w, two, h+one)
    equal(a-b, screened.mi(one, two, h)-screened.mi(one, two, w+h))
    print("grid", len(rows), "weighted records,", violations, "screened DLR failures")


def check_repetitions():
    # Compare two independent views given the label and the opening identity SR23.
    first = second = 0
    for k in (1, 2, 3):
        rows = []
        for label in range(3):
            for bits in product((0, 1), repeat=2*k):
                weight = (1+label)*prod((1+label if x else 4-label) for x in bits)
                rows.append(((label, *bits), weight))
        law = Table(rows)
        a, b = tuple(range(1, k+1)), tuple(range(k+1, 2*k+1))
        equal(law.mi(a, b), 2*law.mi((0,), a)-law.mi((0,), a+b))
        for row, _ in rows:
            assert law.ratio(row, a, b, (0,)) == 1
            first += 1
    rows = [(x, (1+x[0])*(2+x[0]+x[3])*(1+5*(x[0] == (x[1]+x[2]+x[3]) % 3))
             *(1+2*(x[0] == x[4]))) for x in product(range(3), repeat=5)]
    law = Table(rows)
    j, a, b, c, f = [(i,) for i in range(5)]
    for row, _ in rows:
        r = lambda u, v, t=(): law.ratio(row, u, v, t)
        assert r(a, b, c+j) == r(a, b, c)*r(j, a+b+c)*r(j, c)/r(j, a+c)/r(j, b+c)
        assert r(a, b, c+j+f) == r(a, b, c+j)
        second += 1
    print("repeat", first, "views,", second, "bridge identities")


def check_selected():
    # A nonuniform kernel on (label,coin). On a monochromatic arc its
    # labelled restriction has rank one. Check all selected coins together.
    n = 8
    u = (1, 2, 3, 1)
    w = [[u[v]*u[z] if v//2 == z//2 else 1+(v+z) % 2
          for z in range(4)] for v in range(4)]
    groups = defaultdict(Counter)
    for x, wt in cycle(w, n):
        edge = tuple(1+v//2 if v//2 == x[(j+1) % n]//2 else 0
                     for j, v in enumerate(x))
        starts = tuple(i if i and edge[j-1] != i and
                       edge[(j+1) % n] == edge[(j+2) % n] == i else 0
                       for j, i in enumerate(edge))
        if not any(starts):
            continue
        read = tuple((j+1) % n for j, i in enumerate(starts) if i)
        rest = tuple(v for j, v in enumerate(x) if j not in read)
        groups[(starts, rest)][tuple(x[j] for j in read)] += wt
    doubled = 0
    for (starts, _), cases in groups.items():
        ids = [i-1 for i in starts if i]
        doubled += len(ids) == 2
        assert len(cases) == 2**len(ids)
        normal = prod(u[2*i]**2+u[2*i+1]**2 for i in ids)
        for y, wt in cases.items():
            assert [v//2 for v in y] == ids
            assert wt*normal == sum(cases.values())*prod(u[v]**2 for v in y)
    assert doubled
    print("selected", len(groups), "conditionings,", doubled, "double starts")


def check_exchange():
    # A sharply concentrated sum modulo m. Leaving any one digit unread
    # kills label information, but conditioning on the rest restores it.
    pairs = 0
    for m in (3, 5, 7):
        wt = tuple(m**6 if k == 0 else 1+k for k in range(m))
        z = sum(wt)
        def r(a, b):
            return Fraction(m*wt[(a+b) % m], z)
        for a, b in product(range(m), repeat=2):
            means = [Fraction(0) for _ in range(3)]
            cost = 0
            for c, d in product(range(m), repeat=2):
                p = r(c, d)/m**2
                terms = (1/r(c, d), r(a, d), r(c, b))
                for j, term in enumerate(terms):
                    means[j] += p*term
                cross = r(a, b)*r(c, d)/r(a, d)/r(c, b)
                assert prod(terms) == r(a, b)/cross
                cost += float(p)*max(0, log(r(a, b))-log(cross))
                pairs += 1
            assert means == [1, 1, 1]
            assert cost <= 3
        law = Table([((i, a, b, c), wt[(a+b+c-i) % m])
                     for i, a, b, c in product(range(m), repeat=4)])
        for inds in combinations((1, 2, 3), 2):
            equal(law.mi((0,), inds), 0)
        equal(law.mi((0,), (1, 2, 3)), law.mi((1,), (2,), (0, 3)))
    print("exchange", pairs, "pairs, all conditional means and missing digits")


def check_gauge():
    # Every partition of the six labelled directions with every choice of
    # determinant signs modulo a common flip. Verify the codimension in P46.
    def partitions(x):
        if len(x) == 6:
            yield x
            return
        for i in range(2+max(x)):
            yield from partitions(x+(i,))

    count = 0
    least = 100
    for part in partitions((0,)):
        r = 1+max(part)
        if r == 1:
            continue
        for rest in product((1, -1), repeat=r-1):
            parity = (1,)+rest
            same = opposite = 0
            groups = list(range(r))
            for i, j in combinations(range(6), 2):
                a, b = part[i], part[j]
                if i//2 == j//2 or a == b:
                    continue
                if parity[a] != parity[b]:
                    opposite += 1
                    left, right = groups[a], groups[b]
                    groups = [left if v == right else v for v in groups]
                else:
                    same += 1
            comp = len(set(groups))
            codim = 2*same+opposite-3*(r-1)+r-comp
            least = min(least, codim)
            assert codim >= 2
            count += 1
    # Two endpoint bits reveal a likelihood that each one alone misses.
    t = 10000
    endpoint = Table([((u, v), 1 if u == v else t) for u, v in product(range(2), repeat=2)])
    ref = Table([((u, v), t if u == v else 1) for u, v in product(range(2), repeat=2)])
    for i in (0, 1):
        assert endpoint.marginal((i,)) == ref.marginal((i,))
    equal(endpoint.avg(lambda x: max(0, log(endpoint.m(x, (0, 1))/ref.m(x, (0, 1))))),
          t*log(t)/(t+1))
    print("gauge", count, "partitions and signs, minimum codimension", least)


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            i = row.bit_length()-1
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def check_signs():
    # Count closed centre signs modulo vertex signs fixed on the pinned faces.
    tested = 0
    for length in (5, 6, 8):
        for cut in ((), (0,), (0, 1)):
            verts = list(product(range(length), repeat=3))

            def step(v, d):
                if d in cut and v[d] == length-1:
                    return None
                return tuple((v[i]+(i == d)) % length for i in range(3))

            def bd(v):
                return {d for d in cut if v[d] in (0, length-1)}

            for fixed in (False, True):
                edge = {}
                for v in verts:
                    for d in range(3):
                        w = step(v, d)
                        if w is not None and not (fixed and bd(v) & bd(w)):
                            edge[(v, d)] = 1 << len(edge)
                curl = []
                for v in verts:
                    for d, e in combinations(range(3), 2):
                        w, z = step(v, d), step(v, e)
                        if w is None or z is None:
                            continue
                        curl.append(edge.get((v, d), 0) ^ edge.get((v, e), 0)
                                    ^ edge.get((w, e), 0) ^ edge.get((z, d), 0))
                star = defaultdict(int)
                for (v, d), bit in edge.items():
                    w = step(v, d)
                    if not fixed or not bd(v):
                        star[v] ^= bit
                    if not fixed or not bd(w):
                        star[w] ^= bit
                if length == 5:
                    assert all((u & v).bit_count() % 2 == 0 for u in star.values() for v in curl)
                dim = len(edge)-rank(curl)-rank(star.values())
                expected = (3, 1, 0)[len(cut)] if fixed else 3-len(cut)
                assert dim == expected, (length, cut, fixed, dim)
                tested += 1
    print("signs", tested, "closed and relative mod-2 dimensions")


def check_peak():
    # A strictly positive reversible semigroup K_t=e^-bt I+(1-e^-bt) sqrt(p)sqrt(p)'.
    # Integrate the arc likelihood by exactly grouping its diagonal/off-diagonal entries.
    def logadd(x, y):
        return max(x, y)+log1p(exp(-abs(x-y)))

    for alpha in (0.25, 0.5, 0.75):
        errors = []
        for bits in (256, 4096, 65536):
            dim, heavy = 2**bits, 2**int(alpha*bits)
            light, L = dim-heavy, log(dim)
            b = 5/log(L)
            T = L/b
            t = 0.25
            # exp(-bT) = 1/N. Keep logs grouped for the very rare tail.
            probs = ((heavy, log(1-1/bits)-log(heavy)), (light, -log(bits)-log(light)))
            z = lambda v: logadd(0, log(dim-1)-b*v)

            def log_diagonal(p, s):
                return logadd(-b*s, log(1-exp(-b*s))+p)

            total = penalty = 0.0
            for ni, li in probs:
                wt, wb = log_diagonal(li, t), log_diagonal(li, T-t)
                log_mass = log(ni)+wt+wb-z(T)
                qlog = wb-wt+z(2*t)-z(T)
                total += exp(log_mass)
                penalty += exp(log_mass)*max(0, min(L, qlog))
                for nj, lj in probs:
                    if nj == 1 and ni == nj:
                        continue
                    count = ni*(nj-int(li == lj))
                    log_mass = (log(count)+li+lj+log(1-exp(-b*t))+
                                log(1-exp(-b*(T-t)))-z(T))
                    qlog = log(1-exp(-b*(T-t)))-log(1-exp(-b*t))+z(2*t)-z(T)
                    total += exp(log_mass)
                    penalty += exp(log_mass)*max(0, min(L, qlog))
            equal(total, 1)
            entropy = -fsum(exp(log(n)+p)*p for n, p in probs)
            # The complementary jump probability on a fixed arc is not zero
            # at finite b. Split off this contribution before checking the
            # small O(log L/L) remainder.
            raw = (2*penalty+entropy)/L-1
            residual = raw - alpha*(1-exp(-b*t))
            assert abs(residual) <= 8*log(L)/L, residual
            errors.append(abs(raw))
        assert errors[-1] < errors[0] and errors[-1] < 0.1, errors
        print("semigroup", alpha, [round(v, 6) for v in errors])


def check_one_slice():
    # N pairs of states. The constant and zero-sum label sectors are 2x2.
    # The B coordinate has polynomial short mass but unequal B labels at
    # two times have probability of order 1/N under the short law.
    for bits in (256, 512, 1024):
        L = bits*log(2)
        small, c, big, t = exp(-L), 5/log(L), L**2, 0.25
        T = L/c
        s = (c/big)**2
        k = (1-s*s)**0.5
        a, b = s*k*(1/c-1/big), s*s/c+k*k/big
        h2 = b*b/(a*a+b*b)
        d = c+big*(big/c-1)*s*s/(1+(big/c-1)*s*s)
        # exp(-D_0 t)_{BB} and exp(-D_perp t)_{BB}
        zero = lambda v: h2+(1-h2)*exp(-d*v)
        perp = lambda v: s*s*exp(-c*v)+k*k*exp(-big*v)

        def law(v):
            cover = exp(L-c*v)+exp(L-big*v)
            z = 1+exp(-d*v)+(1-small)*cover
            first = (zero(v)+(1-small)*exp(L+log(s*s)-c*v)
                     +(1-small)*k*k*exp(L-big*v))/z
            unequal = (1-small)*(zero(t)-perp(t))*(zero(v-t)-perp(v-t))/z
            return first, unequal
        short, d_short = law(2*t)
        long, d_long = law(T)
        assert abs(short/(s*s)-1) < 2e-7 and abs(long-0.5) < 2e-7
        assert 0.99 < exp(log(d_short)+L) < 2
        assert abs(d_long-0.5) < 2e-7
        assert log(d_long)-log(d_short) > L-3
        print("single", bits, round((log(long)-log(short))/L, 5),
              "pair", round((log(d_long)-log(d_short))/L, 5))


if __name__ == "__main__":
    check_circles()
    check_starts()
    check_grid()
    check_repetitions()
    check_selected()
    check_exchange()
    check_gauge()
    check_signs()
    check_peak()
    check_one_slice()
    print("OK, maximum absolute floating equality error %.4g" % worst)
