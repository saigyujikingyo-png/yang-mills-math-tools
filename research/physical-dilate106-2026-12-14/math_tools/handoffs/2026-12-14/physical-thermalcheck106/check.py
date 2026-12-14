"""Exact checks for the independently derived identities. Python 3.10+."""
from fractions import Fraction as F
from itertools import product


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def scalar(c, a):
    return [[c * x for x in row] for row in a]


def add(*arrays):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*arrays)]


def sub(a, b):
    return add(a, scalar(-1, b))


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def power(a, k):
    out = identity(len(a))
    for _ in range(k):
        out = mul(a, out)
    return out


def det(a):
    """Integer fraction-free elimination, used on positive definite matrices."""
    a = [r[:] for r in a]
    prev = 1
    for k in range(len(a)-1):
        pivot = a[k][k]
        assert pivot
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j], rem = divmod(a[i][j]*pivot-a[i][k]*a[k][j], prev)
                assert rem == 0
        prev = pivot
    return a[-1][-1]


def skew_signs(sizes, twist, dt, bt, shift):
    """Four-dimensional signed translations, reducing time first."""
    points = list(product(range(dt), *(range(n) for n in sizes)))
    ids = {p: j for j, p in enumerate(points)}
    mats = []
    for axis in range(4):
        s = []
        for p in points:
            x = list(p)
            x[axis] += 1
            turns, x[0] = divmod(x[0], dt)
            sign = turns * bt
            for i in range(3):
                winding, x[i+1] = divmod(x[i+1]-turns*shift[i], sizes[i])
                sign += winding * twist[i]
            row = [0] * len(points)
            row[ids[tuple(x)]] = -1 if sign % 2 else 1
            s.append(row)
        mats.append(s)
    return mats


def double_cosh(h, t):
    before, now = scalar(2, identity(len(h))), h
    for _ in range(1, t):
        before, now = now, sub(mul(h, now), before)
    return now


def direct_and_reduced(sizes, twist, t, bt, shift):
    """Compare the full signed graph with a spatial matrix recurrence."""
    mats = skew_signs(sizes, twist, t, bt, shift)
    h4 = scalar(8, identity(len(mats[0])))
    for m in mats:
        h4 = sub(h4, add(m, transpose(m)))
    d = det(h4)
    assert d > 0
    space = skew_signs(sizes, twist, 1, 0, (0, 0, 0))[1:]
    ii = identity(len(space[0]))
    h = scalar(8, ii)
    u = scalar((-1)**bt, ii)
    for s, m in zip(shift, space):
        h = sub(h, add(m, transpose(m)))
        u = mul(u, power(transpose(m) if s > 0 else m, abs(s)))
    assert mul(h, u) == mul(u, h)
    reduced = sub(double_cosh(h, t), add(u, transpose(u)))
    assert d == det(reduced)
    return d, h, u, reduced


def determinant():
    # With I,J fixed, conjugations by J and I flip the indicated signs.
    cases = 0
    zero = (0, 0, 0)
    for z in list(product(range(2), repeat=3))[1:]:
        # Represent the quaternion basis modulo its signs by (I-bit, J-bit).
        # The commutator of (i,j) and (a,b) is (-1)^(ib+ja).
        hol = [(w, 0) for w in z] + [(0, 1)]
        masks = set()
        stabilizer = 0
        for i, j, _sign in product(range(2), repeat=3):
            bits = [(i*b+j*a) % 2 for a, b in hol]
            mask = sum(v << k for k, v in enumerate(bits))
            masks.add(mask)
            stabilizer += int(not mask)
        assert stabilizer == 2 and masks == {
            0, 8, sum(v << i for i, v in enumerate(z)),
            8+sum(v << i for i, v in enumerate(z))}
        assert len(masks) == 4
        assert len({min(j ^ a for a in masks) for j in range(16)}) == 4
        for t, sh in ((3, (1, 0, -1)), (4, (0, 1, 1))):
            sizes = (2, 2, 3)
            f = lambda w, b: direct_and_reduced(sizes, w, t, b, sh)
            da, h, u, a = f(z, 0)
            db, _, _, b = f(z, 1)
            dc, _, _, c = f(zero, 1)
            u2 = mul(u, u)
            pair = sub(double_cosh(h, 2*t), add(u2, transpose(u2)))
            assert mul(a, b) == pair and da*db == det(pair)
            assert all(sum(row) == 4 for row in c)
            # Restrict to the basis e_i - e_last of the sum-zero subspace.
            cp = [[x - row[-1] for x in row[:-1]] for row in c[:-1]]
            assert dc == 4 * det(cp)
            assert F(4, 2*da*db*dc) == F(1, 2*det(pair)*det(cp))
            cases += 1
    print("N56: 7 sign quotients, 4 classes each,", 3*cases,
          "exact 4D determinants, absolute factor 1/2")


def words():
    # Divide every matrix by 17 to normalize Q. The integer test is homogeneous.
    star = [[8, 1, 1, 0], [1, 10, 0, 1], [1, 0, 8, 1], [0, 1, 1, 10]]
    plus = [[3, 4, 0, 0], [4, 1, 0, 0], [0]*4, [0]*4]
    flip = identity(4)[2:] + identity(4)[:2]
    minus = mul(flip, mul(plus, flip))
    q = add(plus, minus, star)
    sp, sm = add(plus, star), add(minus, star)
    assert all(sum(row) == 17 and 2*row[i] > 17 for i, row in enumerate(q))
    assert det([r[:2] for r in plus[:2]]) < 0
    assert mul(star, plus) != mul(plus, star)
    for k in range(1, 10):
        whole = power(star, k)
        dp, dm = sub(power(sp, k), whole), sub(power(sm, k), whole)
        d, a = add(dp, dm), sub(dp, dm)
        assert all(x >= 0 for row in sub(sub(power(q, k), d), whole) for x in row)
        pieces = [mul(power(sp, k-i-1), mul(plus, mul(power(star, i+j),
                  mul(minus, power(sm, k-j-1))))) for i, j in product(range(k), repeat=2)]
        assert mul(dp, dm) == add(*pieces)
        assert mul(a, flip) == scalar(-1, mul(flip, a))
        a2 = mul(a, a)
        assert sub(mul(d, d), a2) == scalar(2, add(mul(dp, dm), mul(dm, dp)))
        # Both trace and determinant suffice in dimension two.
        sectors = [add([r[:2] for r in a2[:2]], scalar(s, [r[2:] for r in a2[:2]]))
                   for s in (-1, 1)]
        assert len({(det(x), x[0][0]+x[1][1]) for x in sectors}) == 1
        # Undeleted words have a spurious rho^k overlap even without crossings.
        u = [[3, 0], [0, 1]]
        v = [[1, 0], [0, 3]]
        assert mul(power(u, k), power(v, k)) == scalar(3**k, identity(2))
        assert mul(sub(power(u, k), identity(2)), sub(power(v, k), identity(2))) == [[0]*2]*2
    print("N69: exact noncommuting split, odd operator, sector spectra and overlap contrast")


def once():
    def cstar(alpha):
        return F(47, 64)*(alpha-1/alpha)

    alpha = F(17, 16)
    assert cstar(alpha) > F(1, 12)
    assert (4*alpha-1)/3 == F(13, 12)
    assert 16**2 < 7**3
    assert 58*2/F(13, 12) == F(1392, 13)
    assert 135**13 < 2*128**13 and (2**30) > 65536*24**3
    assert F(27, 100)**32 < F(1, 2**58)
    assert (2-F(27, 100))**2 < 3
    # N81: bound the left log by 36 eps and the right by 16 eps.
    assert 8*alpha*2 + 4*F(1, 2**80) < 18
    assert 2/F(13, 12) == F(24, 13)
    assert 52/(2*cstar(alpha)) < 512
    assert 2**60 * 512 * 512 * F(1, 2**80) == F(1, 4)
    assert (2**20) > 65536*4
    assert 3 % 2 == 1
    # C1: all strict inequalities checked with rational operations.
    s, t, T = 128, 64, 1024
    b, alpha = F(1, 3), F(65, 64)
    rho = (s*alpha-1)/(s-1)
    L = 8*(1+b)
    assert (1+b)**2/(1+b*b) == F(8, 5)
    assert rho == F(129, 127) and t/rho > 63 and alpha*t == 65
    assert (rho-1/rho)*t/(s-1) < F(1, 32)
    assert F(9, 8)**32 > L
    a = (2*b**65 + F(9, 8)*b**63)/(t*cstar(alpha))
    M = 11*2**23
    cost = M**3 * F(T**4, s*(2*s)*(8*s)) * a
    assert cost < F(1, 40) < 1-L/11 == F(1, 33)
    assert M > 65536 * 11**3 and M**2 < 8*2**50
    print("N79-N82 and C1: X <= 8/5, common gap > 2^(-25)/u, stretch cost below",
          (cost*10**9).__ceil__(), "/ 10^9")
    q, rho_max = F(2, 5), F(49, 48)
    assert (1+q)**2/(1+q*q) == F(49, 29)
    assert (4*alpha-1)/3 == rho_max
    assert F(2, 3)*(rho_max-1/rho_max) < F(1, 32) and F(9, 8)**32 > 16
    assert 64*alpha == 65 and q**65 < F(1, 9)
    assert 64/rho_max == F(3072, 49) > 62+F(2, 3)
    assert q**2 < F(11, 20)**3
    M = 11*2**22
    assert F(s**4, s*(2*s)*(8*s)) == F(32, 4)
    cost = q**128 + F(9*M**3, 64)*(q**65+F(11, 20)*q**62)/cstar(alpha)
    assert cost < F(2, 25) < F(3, 35) == 1-8/F(35, 4)
    assert M > 65536*F(35, 4)**3 and M**2 < 8**3*2**42
    print("C1+: X <= 49/29, common gap > 2^(-21)/u, stretch cost below",
          (cost*10**9).__ceil__(), "/ 10^9")


def parse_rows():
    from pathlib import Path
    records = Path(__file__).with_name("coefficients.txt").read_text().splitlines()
    return {line.split()[0]: line.split()[1:] for line in records}


def geometry():
    """Recover V by descending along each translation orbit, check all rows."""
    from itertools import combinations_with_replacement as bags
    from collections import defaultdict

    data = parse_rows()
    starts = {
        "window": ("235", "3527/495", "1678/495 2159/330 133/15 163/45 1"),
        "cross": ("235", "29/20", "25/36 196/135 367/180 1"),
        "long": ("235", "1647/4784", "1/4 3/8 7/16 15/32"),
        "spectrum": ("235", "123/55", "474/385 243/110 3 1"),
        "short": ("235", "69/208", "1/4 3/8 7/16"),
        "small": ("125", "175/268", "1/4 3/8 7/16"),
    }

    def shifted(p, n):
        return tuple(t+n for t in p)

    def shape(p):
        return shifted(p, -p[0])

    def col(code):
        if code[0].isdigit():
            return {shifted(p, int(code[0])): v for p, v in col(code[1:]).items()}
        t = code[0]
        a, b, c, d = map(int, code[1:])
        assert a <= b and (t == "D" or b <= c)
        if t == "D":
            assert d == c + 2
            return {tuple(sorted((a, b, c, d))): F(1),
                    tuple(sorted((a, b, c+1, c+1))): F(-1)}
        if t in "CR":
            sign = 1 if t == "C" else -1
            terms = [(d+j, sign*m) for j, m in enumerate([2, -3, 1])]
        elif t == "P":
            assert d < 6
            terms = [(d, 1), (6, -2**d)]
        else:
            assert t == "S" and d < 5
            r = F(1, 2) if c == 6 else F(1)
            terms = [(d, r), (d+1, -1), (6, (2-r)*2**d)]
        return {tuple(sorted((a, b, c, i))): F(v) for i, v in terms
                if not (t in "PS" and i == a == b == c == 6)}

    def combine(weighted):
        out = defaultdict(F)
        for w, row in weighted:
            for p, v in row.items():
                out[p] += w*v
        return {k: v for k, v in out.items() if v}

    def decompose(columns, goal):
        # Construct a sparse rational echelon basis; independently re-sum.
        basis = {}
        for j, row in enumerate(columns):
            coeff = {j: F(1)}
            while row and (p := max(row)) in basis:
                q, c = basis[p]
                coeff = combine([(1, coeff), (-row[p], c)])
                row = combine([(1, row), (-row[p], q)])
            assert row
            p = max(row)
            basis[p] = (combine([(1/row[p], row)]), combine([(1/row[p], coeff)]))
        out = {}
        rem = goal
        while rem:
            p = max(rem)
            q, c = basis[p]
            out = combine([(1, out), (rem[p], c)])
            rem = combine([(1, rem), (-rem[p], q)])
        assert combine([(v, columns[i]) for i, v in out.items()]) == goal
        return [out.get(i, F()) for i in range(len(columns))]

    def potential(s, c, a, b):
        ga = [("C"+s+str(i), v) for i, v in enumerate(a)]
        assert min(a) > 0 and min(b.values()) > 0
        delta = combine([(v, col(r)) for r, v in ga]+[(-v, col(r)) for r, v in b.items()])
        value = defaultdict(F)
        for p, d in delta.items():
            for k in range(1, p[0]+1):
                value[shifted(p, -k)] += d/c
        v = {p: x for p, x in value.items() if x}
        assert sum(v.values()) == 1 and max(max(t) for t in v) < 6
        assert sum(2**sum(p)*x for p, x in v.items()) == 0
        assert combine([(c, {shifted(p, 1): x for p, x in v.items()}), (-c, v)]) == delta
        return v

    specs, vals = {}, {}
    for key, (s, c, start) in starts.items():
        row = data[key]
        b = {name: F(x) for name, x in zip(row[::2], row[1::2])}
        assert len(row) == 2*len(b)
        specs[key] = (s, F(c), list(map(F, start.split())), b)
        vals[key] = potential(*specs[key])
    bounds = {"short": ("315673/208000", "7/18874368", "71/2816"),
              "small": ("2661223/1072000", "43/1132462080", "1/63"),
              "long": ("17090383/9568000",),
              "cross": ("266887/147366",),
              "window": ("3755299/1871760",)}
    for key, targets in bounds.items():
        s, c, a, b = specs[key]
        # Work from the largest index down; pair equal spatial shapes only.
        edges = defaultdict(F)
        for name, w in b.items():
            if name[0] == "C":
                i, j, k, z = map(int, name[1:])
                edges[j-i, k-i, z-i] += w
        base = sum(edges.values())
        pair = F(0)
        for i, j, z in sorted(edges, reverse=True):
            curr, prev = (i, j, z), (i, j, z-1)
            take = min(edges[curr], edges[prev])
            edges[prev] -= take
            edges[curr] -= take
            pair += take
        assert 2*pair+sum(edges.values()) == base
        v = c+pair+F(491, 1000)*sum(edges.values())
        if key == "window":
            assert (pair, sum(edges.values())) == (F(19361, 990), F(1409, 110))
            v = (v+F("1.168"))/F("17.016")
        if key == "cross":
            v /= F("3.8206")
        assert v == F(targets[0])
        print("flow crossing", key, "p, q, threshold", pair, sum(edges.values()), v)
        if key not in ("short", "small"):
            continue
        ps = data["pressure_"+key]
        assert {m for m in ps if m[0] == "R"} == {"R"+s+str(j) for j in range(3)}
        goal = combine([(1, vals[key]), (-F(1, 64), {(0,)*4: 1})])
        assert min(decompose(list(map(col, ps)), goal)) == F(targets[1])
        left, right = data["left_"+key], data["right_"+key]
        paid = set(b) | {"C"+s+str(j) for j in range(3)}
        shift = 2 if key == "short" else 1
        assert all(r[1:] in paid and int(r[0]) <= 2*shift for r in right)
        goal = combine([(1, col(str(shift)+"C"+"".join(map(str, t))+"0"))
                        for t in bags(range(3), 3)])
        weights = decompose(list(map(col, right + left)), goal)
        assert -max(weights[len(right):]) == F(targets[2])
        if key == "short":
            names, step, k, endpoint = ["C0001", "D1402"], F(7, 400), F(".9885"), "43125/128518"
        else:
            names, step, k, endpoint = ["C0112"], F(9, 200), F(".9933"), "218750/332789"
        delta = list(map(F, data["direction_"+key]))
        orig = a+list(b.values())+[F()]*len(names)
        assert len(orig) == len(delta)
        new = [p+step*q for p, q in zip(orig, delta)]
        v = potential(s, c, new[:3], dict(zip(list(b)+names, new[3:])))
        assert c/(k+F(".0001")) == F(endpoint)
        assert (k+F(".0001")) / (1-F(".002")) < 1
        specs[key+"_16"] = (s, c, new[:3], k)
        # Test the old rows only, treating translated shapes as one orbit.
        def recover(start, target):
            known = {shape(t) for t in bags(range(3), 4)}
            depth = 0
            while not target <= known:
                more = set()
                for code in start.union(left):
                    lacking = [shape(t) for t in col(code) if shape(t) not in known]
                    if len(lacking) == 1:
                        more.update(lacking)
                assert more
                known.update(more)
                depth += 1
            return depth
        assert recover(paid, set(map(shape, v))) <= 3
        need = set(map(shape, vals[key]))
        assert recover(paid, need) <= 2
        need.update(shape(tuple(sorted([*map(int, s), j]))) for j in [0, 1])
        assert recover(paid, need) <= (3 if key == "short" else 4)
        if key == "short":
            for tag in ["long", "spectrum", "cross"]:
                need.update(map(shape, vals[tag]))
            assert recover(paid|{"C2353"}, need) <= 3
        print("flow", key, "pressure/local columns", len(ps), len(weights),
              "16-step modified endpoint", endpoint)
    return specs


def spectral(spec):
    """Check the positivity after dividing off the double root at x=1."""
    from collections import defaultdict
    from math import comb

    def polynomial(a, c, k, half):
        q = defaultdict(F)
        if half:
            q[2], q[17], q[32] = k/2, -k, k/2
        else:
            q[1], q[16], q[32] = k/2, -31*k/32, 15*k/32
        for i, w in enumerate(a):
            j = (2 if half else 1) << i
            q[j] -= 2*w/c
            q[2*j] += 3*w/c
            q[4*j] -= w/c
        return q

    def check(q, above_one):
        # Polynomial long division at the high end.
        n, m = max(q), min(q)
        a = [q.get(t, F(0)) for t in range(m, n+1)]
        p = [F(0)]*(len(a)-2)
        for j in reversed(range(len(p))):
            p[j] = a[j+2]
            a[j+1] += 2*p[j]
            a[j] -= p[j]
        assert a[:2] == [0, 0]
        n = len(p)-1
        if above_one:
            assert all(sum(p[k]*comb(k, j) for k in range(j, n+1)) > 0 for j in range(n+1))
        # Bernstein coefficients on [0,1], then exact de Casteljau subdivision.
        initial = [sum(p[k]*comb(i, k)/comb(n, k) for k in range(i+1))
                   for i in range(n+1)]
        def split(beta, d):
            if min(beta) > 0:
                return 1
            assert d < 18
            left, right = [beta[0]], [beta[-1]]
            while len(beta) > 1:
                beta = [(x+y)/2 for x, y in zip(beta, beta[1:])]
                left.append(beta[0])
                right.append(beta[-1])
            return split(left, d+1)+split(right[::-1], d+1)
        return split(initial, 0)

    for name in ("short_16", "small_16", "spectrum", "cross", "window"):
        s, c, a, last = spec[name]
        half = name.endswith("_16")
        k = {"spectrum": F("2.5909"), "cross": F("3.8206"), "window": F("17.015")}.get(name, last)
        q = polynomial(a, c if name == "spectrum" else F(1), k, half)
        leaves = check(q, name != "window")
        print("flow Bernstein", name, leaves, "strict intervals in [0,1]")
        if name == "spectrum":
            assert max(x/y/c for x, y in zip(a, spec["long"][2])) == F(880, 287)
            assert F("2.591")/(1-F(32, 15)*F(".01")) < 1/spec["long"][1]
        if name == "window":
            assert sum(abs(x) for x in q.values()) < 44
            assert sum(x*2**i for i, x in q.items()) < 0
            return q
    raise AssertionError


SCALE = 1 << 96


def exp_interval(x):
    """Taylor enclosure on [0,1/2], followed by seven directed squarings."""
    assert x >= 0
    if x >= 64:
        return 0, SCALE >> 64
    # Put all alternating terms over a common integer denominator.
    u, v = x.numerator, x.denominator*128
    num = denom = 1
    for i in range(1, 24):
        num = num*i*v + (-u)**i
        denom *= i*v
    lo = num*SCALE//denom
    num = num*24*v + u**24
    denom *= 24*v
    hi = (num*SCALE+denom-1)//denom
    for _ in range(7):
        lo, hi = lo*lo//SCALE, (hi*hi+SCALE-1)//SCALE
    return lo, hi


def windows(g):
    """Two independent all-path lower bounds; no sampling assumption."""
    from collections import deque
    from math import lcm
    r = F(4001, 1000)
    n = 1024
    step = (r-1)/n
    def one(v):
        ans = 0
        for i in range(-6, 4):
            lo, hi = exp_interval(v*r**i)
            ans += 2*lo - (3*hi**2+SCALE-1)//SCALE + lo**4//SCALE**3
        return F(ans, SCALE)
    single = min(one(1+j*step) for j in range(n+1))-60*step**2/8
    assert r**(-6) > F(1, 10000) and r**4 < 1000
    assert single > F("0.491546")
    den = lcm(*(v.denominator for v in g.values()))
    terms = [(k, int(v*den)) for k, v in g.items() if v]
    def lower(t):
        return sum(b*exp_interval(k*t)[int(b < 0)] for k, b in terms)

    def solve(m):
        assert 1-F(1, 2*m) < 4/r
        # Start high, insert each successive admissible predecessor in a monotone queue.
        pts = [F(32)] + [F(m+j, m)*F(2)**a for a in range(4, -13, -1)
                         for j in range(m-1, -1, -1)]
        cost = [lower(t) for t in pts]
        err = (sum(abs(b) for _, b in terms)*SCALE+8*m*m-1)//(8*m*m)
        todo = deque([(0, 0)])
        for i in range(1, len(pts)):
            while todo[0][0] < i-2*m-1:
                todo.popleft()
            best = todo[0][1]
            fee = max(0, min(cost[i-1], cost[i])-err)
            while todo and todo[-1][1] >= best+fee:
                todo.pop()
            todo.append((i, best+fee))
        return F(best, den*SCALE)

    residual = solve(128)
    assert residual > F("1.1684372")
    print("flow 1024-subinterval and 2176-bin lower bounds, units 10^-7:",
          int(10**7*single), int(10**7*residual))


def contrasts(spec):
    # Two-level log K = (100-t) log 2 + log(1 + 2^(t-100)).
    def bound(t, upper):
        x = F(2)**(t-100)
        return x if upper else x-x*x/2
    j_hi = (bound(1, True)/2 - 31*bound(16, False)/32 + 15*bound(32, True)/32)
    window = sum(a*(2*bound(2**i, False)-3*bound(2**(i+1), True)+bound(2**(i+2), False))
                 for i, a in enumerate(spec["window"][2]))
    assert j_hi < F(1, 2**68) and window > 10**9*j_hi
    assert F(1+2**99, 1+2**98) > F(5, 3)
    # The common-shift cancellation and the constants in (43)-(48).
    for h, d, m1, m2, hp, D, chi in identity(7):
        s, ell = h-d, h-2*d
        hp0 = 4*h-2*(s+m1)-6*hp+4*(ell+2*m2)
        assert hp0 == 6*h-2*(m1-d)-8*(d-m2)-6*hp
        assert hp0+3*D+2*chi-8*m2 == 6*s-6*hp+3*D-2*m1+2*chi
    assert F(13, 6)-F(343, 125)+F(7, 12) == F(3, 500)
    assert F(13, 16) > F(9, 10)**2
    assert F(15, 4)-F(1, 256) >= F(37, 10)
    assert 4*F(19, 20)-F(1, 2)-F(3, 2)-F(2, 8) > 0
    assert 4*F(27, 10)*F(19, 20) > 9
    assert 4*F(49, 8) > (10-F(49, 8))**2
    assert F(5, 6)**2 > F(6, 12)
    assert F(1, 6)-F(15, 100000)-F(181, 1000)/(3*F(999, 1000)**2) > F(105, 1000)
    assert F("88.82")/F(".105") < 850 and F("153.64")/F(".181") < 850
    # J -> j by positive endpoint decomposition.
    for T in [16, 32]:
        weights = [F(0)]*(T+1)
        for t in range(1, T//4+1):
            if t & (t-1):
                continue
            weights[T] += F(1, 4*t)
            weights[T-2*t] += F(1, 4*t)
            weights[T-t] -= F(1, 2*t)
        weights[1] += F(1, 2)
        weights[T-1] += F(1, 2)
        weights[T//2] -= 1
        assert [(i, w) for i, w in enumerate(weights) if w] == [
            (1, F(1, 2)), (T//2, -F(T-1, T)), (T, F(T-2, 2*T))]
    # The simple whole-prefix clipping constant follows already from e < 11/4.
    assert F(1, 1)+1+F(1, 2)+F(1, 6)/(1-F(1, 4)) < F(11, 4)
    assert F(11, 4)-1 < 4*F(2, 3)**2
    print("flow: two-level contrast, entropy constants, affinity sum, clipping bound")


if __name__ == "__main__":
    determinant()
    words()
    once()
    spec = geometry()
    g = spectral(spec)
    windows(g)
    contrasts(spec)
