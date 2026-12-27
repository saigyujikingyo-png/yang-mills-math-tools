"""Independent finite checks for NPL232. No trajectory or root generation."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import ceil, comb, factorial, prod
import os
from pathlib import Path
import re
import subprocess
import sys


def lean():
    here = Path(__file__).resolve().parent
    root = Path(os.environ.get("VERIFIED_CORE", here / "../../../../VerifiedCore")).resolve()
    release = (root / "lean-toolchain").read_text().strip()
    assert release == "leanprover/lean4:v4.32.0"
    libraries = sorted((root / ".lake" / "packages").glob("*/.lake/build/lib/lean"))
    if not libraries:
        raise RuntimeError("Prebuilt Lean libraries required for --lean")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, libraries)))
    path = here / "Audit.lean"
    result = subprocess.run(
        ["elan", "run", release, "lean", "-j2", "-DwarningAsError=true", str(path)],
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    print(result.stdout, end="")
    result.check_returncode()
    proofs = re.findall(r"'Pool232\.(\w+)' depends on axioms: \[([^\]]+)\]", result.stdout)
    proofs += [(n, "") for n in re.findall(
        r"'Pool232\.(\w+)' does not depend on any axioms", result.stdout)]
    names = re.findall(r"^theorem (\w+)", path.read_text(), flags=re.MULTILINE)
    assert len(proofs) == len(names) == 45
    assert sorted(names) == sorted(n for n, _ in proofs)
    assert all(not ax or set(ax.split(", ")) <= {"propext", "Classical.choice", "Quot.sound"}
               for _, ax in proofs)


def mul(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col) if x and y) for col in cols] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def cycle(matrices):
    a = matrices[0]
    for b in matrices[1:]:
        a = mul(a, b)
    return trace(a)


def dyadic_ceiling(x, n):
    """Least power of two with nth power >= x. Only rational comparisons."""
    assert x > 0 and n > 0
    t = F(1)
    while t**n < x:
        t *= 2
    while (t/2)**n >= x:
        t /= 2
    assert (t/2)**n < x <= t**n
    return t


class Ring:
    """Positive transfer with specified reference Perron vector for the audit."""

    def __init__(self, t, lengths, halves=None, perron=None):
        self.m = len(lengths)
        self.letters = range(len(t))
        self.sites = range(self.m)
        self.paths = tuple(product(self.letters, repeat=self.m))
        self.lengths = lengths
        perron = perron or [1]*len(t)
        assert all(x > 0 for x in perron)
        tv = [sum(a*b for a, b in zip(row, perron)) for row in t]
        self.lam = F(tv[0], perron[0])
        # Symmetry, positive entries and strict diagonal dominance imply T > 0.
        for i in self.letters:
            assert 2*t[i][i] > sum(t[i]) and tv[i] == self.lam*perron[i]
            assert all(t[i][j] == t[j][i] > 0 for j in self.letters)
        powers = [None, t]
        for _ in range(2, sum(lengths)+1):
            powers.append(mul(powers[-1], t))
        if halves:
            assert all(halves[i-1]+halves[i] == lengths[i-1] for i in self.sites)
            width = [2*h for h in halves]
            self.b = [F(1)]*self.m
        else:
            g = min(lengths)
            width = [g]*self.m
            self.b = [dyadic_ceiling(trace(powers[l])**(l-g), l) for l in lengths]
        self.price = self.lam**(sum(lengths)-sum(width))
        self.edges = [powers[l] for l in lengths]
        self.diag = [[F(powers[l][j][j]) for j in self.letters] for l in width]
        self.single = [[dyadic_ceiling(1/d, 2) for d in row] for row in self.diag]
        self.q = [[x/sum(row) for x in row] for row in self.diag]
        z = [sum(row)/self.lam**l for row, l in zip(self.diag, width)]
        self.z = max(z)
        self.cost = 4*self.z**2 if halves else 16*self.z**4
        total = trace(powers[sum(lengths)])
        self.mu = F(total)/self.lam**sum(lengths)/prod(z)
        self.pi = {x: F(prod(self.edges[i-1][x[i-1]][x[i]] for i in self.sites), total)
                   for x in self.paths}
        assert sum(self.pi.values()) == 1
        assert all(self.pi[x] == self.raw(x)*prod(self.q[i][x[i]] for i in self.sites)
                   / self.price / self.mu for x in self.paths)
        assert all(0 < self.raw(x) <= self.price for x in self.paths)
        for x in product([None, *self.letters], repeat=self.m):
            compatible = (v for v in self.paths
                          if all(i is None or i == j for i, j in zip(x, v)))
            assert max(self.raw(v) for v in compatible) <= self.upper(x)

    @lru_cache(None)
    def raw(self, x):
        return prod(self.edges[i-1][x[i-1]][x[i]]/self.diag[i][x[i]] for i in self.sites)

    @lru_cache(None)
    def upper(self, x):
        # Direct definition of the cut-path weight, independent of the trace below.
        weight = F(1)
        active = [x[i-1] is not None and x[i] is not None for i in self.sites]
        for i in self.sites:
            weight *= self.edges[i-1][x[i-1]][x[i]] if active[i] else self.b[i-1]
            degree = active[i-1]+active[i]
            if degree == 2:
                weight /= self.diag[i-1][x[i-1]]
            elif degree == 1:
                weight *= self.single[i-1][x[i-1]]
        if None not in x:
            assert weight == self.raw(x)
        return weight

    def via_trace(self, pool, capped):
        """NPL §2.4. State tracks previous presence, not the previous value."""
        matrices = []
        for i in self.sites:
            left, right = pool[i-1], pool[i]

            def element(flag, u, nxt, v):
                if nxt != (u is not None):
                    return 0
                if not capped:
                    return self.edges[i-1][u][v]/self.diag[i-1][u]
                edge = self.b[i-1] if u is None or v is None else self.edges[i-1][u][v]
                degree = nxt * (flag+(v is not None))
                if degree == 1:
                    return edge*self.single[i-1][u]
                if degree == 2:
                    return edge/self.diag[i-1][u]
                return edge

            flags = (0, 1) if capped else (1,)
            matrices.append([[element(b, a, d, c) for d, c in product(flags, right)]
                             for b, a in product(flags, left)])
        return cycle(matrices)


def prefix_tests(ring, all_slots, weights, cnt):
    """Class-restricted sampling weights for every nonempty prefix of a small pool."""
    edges = [[[ring.edges[i-1][a][b]/ring.diag[i-1][a]
               for b in all_slots[i]] for a in all_slots[i-1]] for i in ring.sites]
    closing = edges[0]
    slots = range(len(all_slots[0]))
    by_prefix = Counter()
    for path, mass in weights.items():
        for t in range(1, ring.m+1):
            by_prefix[path[:t], 0 in path] += mass

    @lru_cache(None)
    def suffix(anchor, i, last, touched, mixed):
        if i == ring.m:
            return closing[last][anchor] if touched == mixed else 0
        return sum(edges[i][last][a]*suffix(anchor, i+1, a, touched or a == 0, mixed)
                   for a in slots)

    all_product = edges[1]
    fresh_product = [row[1:] for row in edges[1][1:]]
    for edge in edges[2:]+[closing]:
        all_product = mul(all_product, edge)
        fresh_product = mul(fresh_product, [row[1:] for row in edge[1:]])
    for j in slots:
        fresh = fresh_product[j-1][j-1] if j else 0
        assert fresh == by_prefix[(j,), False]
        assert all_product[j][j]-fresh == by_prefix[(j,), True]
    for t in range(1, ring.m+1):
        for prefix in product(slots, repeat=t):
            partial = prod(edges[i][prefix[i-1]][prefix[i]] for i in range(1, t))
            for mixed in (False, True):
                value = partial*suffix(prefix[0], t, prefix[-1], 0 in prefix, mixed)
                assert value == by_prefix[prefix, mixed]
                cnt["分组前缀"] += 1


def full_step(ring, n, cnt):
    """Integrate every fresh pool and all possible old states, retaining slot labels."""
    m, paths, sites = ring.m, ring.paths, ring.sites
    labels = tuple(product(range(n+1), repeat=m))
    first = (1,)*m
    paired = Counter()
    hit = Counter()
    transition = {x: Counter() for x in paths}
    avg_f = avg_product = avg_c = F(0)
    for values in product(ring.letters, repeat=m*n):
        pool = tuple((None,) + values[n*i:n*(i+1)] for i in sites)
        p = prod(ring.q[i][v] for i in sites for v in pool[i][1:])
        actual = {a: tuple(pool[i][a[i]] for i in sites) for a in labels}
        upper = {a: ring.upper(actual[a]) for a in labels}
        fresh = sum(upper[a] for a in labels if 0 not in a)
        bound = sum(upper.values()) - fresh
        c = fresh/(fresh+bound)
        assert 0 < c < 1
        f = fresh/ring.price
        avg_c += p*c
        avg_f += p*f
        avg_product += p*f*(fresh+bound)/ring.price
        assert ring.via_trace(pool, True) == fresh+bound
        assert ring.via_trace([v[1:] for v in pool], False) == fresh
        cnt["新池"] += 1
        for a in labels:
            paired[a] += p*upper[first]*upper[a]/ring.price**2
            if 0 not in a:
                hit[actual[a]] += p*c*upper[a]/fresh
        for x in paths:
            states = {a: tuple(x[i] if not a[i] else actual[a][i] for i in sites)
                      for a in labels}
            raw = {a: ring.raw(states[a]) for a in labels}
            old = sum(raw.values())-fresh
            assert 0 < old <= bound
            assert all(0 < raw[a] <= upper[a] for a in labels)
            all_slots = [(x[i],)+pool[i][1:] for i in sites]
            assert ring.via_trace(all_slots, False) == fresh+old
            if x == paths[-1]:
                prefix_tests(ring, all_slots, raw, cnt)
            rf = fresh*(bound-old)/(bound*(fresh+old))
            ro = old*(fresh+bound)/(bound*(fresh+old))
            assert rf+ro == 1 and rf >= 0 and ro > 0
            for a in labels:
                q = raw[a]/(fresh+old)
                split = ((1-c)*ro*raw[a]/old if 0 in a
                         else (c+(1-c)*rf)*raw[a]/fresh)
                assert split == q
                transition[x][states[a]] += p*q
                cnt["旧场路径"] += 1
    assert avg_f == n**m*ring.mu
    assert avg_product == n**m * sum(paired.values())
    for a in labels:
        s = sum(k in (0, 1) for k in a)
        assert paired[a] <= ring.mu**2*ring.cost**s
        if s == 0:
            assert paired[a] == ring.mu**2
        cnt["两路重合"] += 1
    upper_ratio = (1+2*ring.cost/n)**m
    assert avg_f**2 <= avg_c*avg_product <= avg_product <= avg_f**2*upper_ratio
    assert avg_c >= 1/upper_ratio >= 1-2*m*ring.cost/n
    assert sum(hit.values()) == avg_c
    rest = {x: {} for x in paths}
    for x in paths:
        for y in paths:
            rest[x][y] = transition[x][y]-hit[y]
            assert rest[x][y] >= 0
            assert ring.pi[x]*transition[x][y] == ring.pi[y]*transition[y][x]
            cnt["细致平衡"] += 1
        assert sum(rest[x].values()) == 1-avg_c
    for y in paths:
        assert sum(ring.pi[x]*rest[x][y] for x in paths)+hit[y] == ring.pi[y]
    return hit, rest, 1-avg_c


def pool_tests():
    cnt = Counter()
    two = [[4, 1], [1, 4]]
    three = [[13, 1, 2], [1, 12, 3], [2, 3, 11]]
    tilted = [[5, 2], [2, 8]]
    for t, lengths, halves, sizes, perron in [
        (two, (1, 4), None, (1, 2, 4), None),
        (two, (2, 3, 5), None, (1, 2), None),
        (three, (2, 5), None, (1, 2), None),
        (three, (1, 2, 3), None, (1,), None),
        (three, (3, 5, 4), (1, 2, 3), (1,), None),
        (two, (2, 3, 5, 4), (1, 1, 2, 3), (1,), None),
        (tilted, (3, 1, 2), None, (1, 2), [1, 2]),
        (tilted, (3, 6, 5), (1, 2, 4), (1, 2), [1, 2]),
    ]:
        ring = Ring(t, lengths, halves, perron)
        layers = [full_step(ring, n, cnt) for n in sizes]
        for depth in range(1, len(layers)+1):
            prefix = layers[:depth]
            # Replay the common part without conditioning the residual maps anew.
            out = Counter()
            for hit, rest, _ in reversed(prefix):
                out = {y: hit[y]+sum(out[x]*rest[x][y] for x in ring.paths)
                       for y in ring.paths}
            assert all(0 <= out[x] <= ring.pi[x] for x in ring.paths)
            assert 1-sum(out.values()) == prod(fail for _, _, fail in prefix)
            cnt["有限回放"] += 1
    # The last two assertions use only the positive-definite matrix [[4,1],[1,1]].
    same, cross = F(17, 25), F(8, 25)
    assert cross/4/(same+cross/4) == F(2, 19)
    assert cross/13/(same/4+cross/13) == F(32, 253) != F(2, 19)
    print("NPL5–18", dict(cnt))


@lru_cache(None)
def moment(n):
    """Single real coordinate of a Haar unit quaternion."""
    if n % 2:
        return F(0)
    r = n//2
    return F(comb(2*r, r), (r+1)*4**r)


def su2_line(beta, d, cnt):
    """One spatial site in 2D. Compare direct temporal-link integration with SU(2)
    characters. No representation formula is used to build the first matrix.
    """
    indices = range(d+1)
    # w_d(beta(1+x)) as a polynomial in x.
    p = [sum(beta**j*comb(j, i)/factorial(j) for j in range(i, d+1))
         for i in indices]
    # Haar-conjugating the second vector gives scalar product uniform on [-1,1]
    # after scaling. Integrate (x*y + sqrt(1-x^2)*sqrt(1-y^2)*u)^k in u.
    transfer = [[F(0) for _ in indices] for _ in indices]
    for k in indices:
        for h in range(k//2+1):
            factor = p[k]*comb(k, 2*h)/(2*h+1)
            for i, j in product(range(h+1), repeat=2):
                a, b = k-2*h+2*i, k-2*h+2*j
                transfer[a][b] += factor*(-1)**(i+j)*comb(h, i)*comb(h, j)
    gram = [[moment(i+j) for j in indices] for i in indices]
    # Chebyshev U_n is the full character of dimension n+1.
    chars = [[0 for _ in indices] for _ in indices]
    for n in indices:
        for j in range(n//2+1):
            chars[n][n-2*j] = (-1)**j * comb(n-j, j) * 2**(n-2*j)
    assert mul(mul(chars, gram), list(zip(*chars))) == [
        [int(i == j) for j in indices] for i in indices]
    coeff = mul(mul(chars, gram), [[x] for x in p])
    eigen = [coeff[i][0]/(i+1) for i in indices]
    assert min(eigen) > 0 and max(eigen) == eigen[0]
    current = transfer
    endpoints = (F(-1), F(-2, 7), F(0), F(3, 5), F(1))
    traces = []
    for r in range(1, 7):
        spectral = mul(list(zip(*chars)),
                       [[eigen[i]**r*x for x in chars[i]] for i in indices])
        assert current == spectral
        traces.append(trace(mul(current, gram)))
        assert traces[-1] == sum(x**r for x in eigen)
        cnt["短圆传递"] += 1
        cnt["传递系数"] += (d+1)**2

        def evaluate(x, y):
            return sum(current[i][j]*x**i*y**j for i in indices for j in indices)

        values = {(x, y): evaluate(x, y) for x, y in product(endpoints, repeat=2)}
        for x, y in product(endpoints, repeat=2):
            assert 0 < values[x, y]**2 <= values[x, x]*values[y, y]
            cnt["两端上界"] += 1
        # J(s) for the first spatial link of this loop. Compare the bound
        # and its normalization against an independent integral over that link.
        normalized = sum(current[i][j]*moment(i+j) for i in indices for j in indices)
        assert normalized == traces[-1]
        assert max(values[x, x] for x in endpoints) <= 2**(24*ceil(beta))*normalized
        current = mul(mul(current, gram), transfer)
    return eigen[0], traces


def su2_tests():
    cnt = Counter()
    for beta, d in ((F(1, 6), 4), (F(1, 3), 5), (F(1, 2), 7), (F(3, 4), 8)):
        lam, lower = su2_line(beta, d, cnt)
        next_lam, upper = su2_line(beta, d+2, cnt)
        delta = F(1, 2**(d+1))
        assert (1-delta)*next_lam <= lam <= next_lam
        for r, (lo, hi) in enumerate(zip(lower, upper), start=1):
            assert (1-delta)**r*hi <= lo <= hi
            assert 1 <= lo/lam**r <= hi/next_lam**r/(1-delta)**r
            cnt["归首迹比较"] += 1
    print("NPL2–5、19–21 二维单空间点 SU(2)", dict(cnt))


def quadrature_tests():
    """Check positive quadrature against independent 4-coordinate moments."""
    import numpy as np

    cnt = Counter()
    residual = 0.
    for d in (1, 2, 3, 4):
        n = 6*d
        theta = 2*np.pi*np.arange(n+1)/(n+1)
        t, weights = np.polynomial.legendre.leggauss(3*d+1)
        t = (1+t)*.5
        weights *= .5
        angular = {(i, j): np.mean(np.cos(theta)**i*np.sin(theta)**j)
                   for i in range(n+1) for j in range(n+1-i)}
        radial = {(i, j): (weights @ (t**(i/2)*(1-t)**(j/2)))
                  for i in range(n+1) for j in range(n+1-i)}
        for i in range(n+1):
            for j in range(n+1-i):
                for a in range(n+1-i-j):
                    for b in range(n+1-i-j-a):
                        degrees = (i, j, a, b)
                        exact = F(0)
                        if all(k % 2 == 0 for k in degrees):
                            exact = prod(F(factorial(k), 4**(k//2)*factorial(k//2))
                                         for k in degrees)/factorial(sum(degrees)//2+1)
                        value = angular[i, j]*angular[a, b]*radial[i+j, a+b]
                        residual = max(residual, abs(float(exact)-float(value)))
                        cnt["四元数单项式"] += 1
    assert residual < 5e-14
    for a in product((F(-1), F(-1, 2), F(0), F(2, 3), F(1)), repeat=3):
        r2 = sum(x*x for x in a)
        if r2 > 1:
            continue
        p = 1+r2
        for sign in (-1, 1):
            q = [sign*(1-r2)/p, *(2*x/p for x in a)]
            assert sum(x*x for x in q) == 1
            jac = [[-4*sign*a[j]/p**2 for j in range(3)]]
            jac += [[2*int(i == j)/p-4*a[i]*a[j]/p**2 for j in range(3)]
                    for i in range(3)]
            assert mul(list(zip(*jac)), jac) == [
                [4*int(i == j)/p**2 for j in range(3)] for i in range(3)]
            cnt["半球面积"] += 1
    print("NPL19–21", dict(cnt), "正表最大误差", format(residual, ".3g"))


def slab_geometry():
    """Visit actual oriented faces, including the identified one-step torus."""
    cnt = Counter()
    for r, closed, sides in product((1, 2, 3, 5), (False, True), ((4, 5, 3), (7, 3, 8))):
        shape = (r+int(not closed), *sides)
        touches = Counter()

        def next_vertex(x, axis):
            return tuple((t+int(axis == j)) % shape[j] for j, t in enumerate(x))

        for x in product(*map(range, shape)):
            for a, b in combinations(range(4), 2):
                if not closed and ((a == 0 and x[0] == r) or
                                   (a != 0 and x[0] in (0, r))):
                    continue
                edges = ((x, a), (next_vertex(x, a), b), (next_vertex(x, b), a), (x, b))
                touches.update(edges)
                if not closed:
                    assert all(u[0] < r or j != 0 for u, j in edges)
                for axis in (1, 2, 3):
                    s = x[axis]
                    cover = {s, (s+1) % shape[axis]} if axis in (a, b) else {s}
                    assert all(u[axis] in cover for u, _ in edges)
                    assert all(u[axis] == s for u, j in edges if j == axis)
                    cnt["按轴分隔"] += 1
                cnt["正面"] += 1
        assert max(touches.values()) == 6
        assert sum(touches.values()) == 4*prod(sides)*(6*r if closed else 6*r-3)
        if closed:
            assert min(touches.values()) == 6
        cnt["一键次数"] += len(touches)
    print("NPL19–20 四维薄圆及开段", dict(cnt))


def taylor(x, n):
    term = total = F(1)
    for j in range(1, n+1):
        term *= x/j
        total += term
    return total


def correction_tests():
    cnt = Counter()
    for beta in (F(1, 3), F(3, 4), F(1), F(5, 4)):
        for m in (1, 2, 3, 5, 8):
            d = max(ceil(12*beta), (4*m-1).bit_length())-1
            assert (1-F(1, 2**(d+1)))**m >= F(3, 4)
            for j in range(15):
                z = [2*beta*(j if j in (0, 14) else (13*i+7*j) % 15)/14 for i in range(m)]
                x = sum(z)
                y = prod(taylor(u, d) for u in z)
                # Starting at m*d also makes the lower Taylor polynomial dominate
                # the product by the multinomial formula.
                n = max(m*d, ceil(6*x))
                prev_lo, prev_hi = F(1, 2), F(2, 3)
                for b in range(n, n+7):
                    lo = taylor(x, b)/(2*y)
                    hi = lo+F(1, 2**b)/(2*y)
                    assert prev_lo <= lo < hi <= prev_hi
                    assert hi-lo <= F(1, 2**(b+1))
                    assert y*lo == taylor(x, b)/2
                    prev_lo, prev_hi = lo, hi
                    cnt["整根校正区间"] += 1
    for k in range(1, 100):
        for h in range(1, 2*k+1):
            m = 4*k//h
            q, r = divmod(4*k, m)
            assert m*q+r == 4*k and h <= q <= q+int(r > 0) <= 2*h
            cnt["非整除分段"] += 1
    for m in (2, 3, 5, 17):
        for z in (F(1), F(9, 8), F(5, 4), F(3, 2), F(7)):
            a = 32*m*z**4
            j0 = 0
            while 2**j0 < a:
                j0 += 1
            bound = F(1)
            for t in range(22):
                assert bound <= F(1, 2**(t*(t-1)//2))
                n = 2**(j0+t)
                fail = 1-(1+32*z**4/n)**(-m)
                assert 0 <= fail <= a/n
                bound *= fail
                cnt["倍增尾界"] += 1
    # Independent two-cost increments. Check the dyadic implication and
    # the small finite prefix distribution against the second-moment bound.
    for p in (F(1, 16), F(1, 4), F(1, 2)):
        for value in (2, 11, 31):
            mean, second = (1-p)+value*p, (1-p)+value**2*p
            for t in (F(3, 2), F(2), F(3)):
                joint = F(0)
                for path in product((1, value), repeat=8):
                    mass = p**path.count(value)*(1-p)**path.count(1)
                    crossed = False
                    for n in range(1, 9):
                        a = F(sum(path[:n]), 2*n) - mean
                        if a > 0 and a*a > t*t*second:
                            m = 1 << (n-1).bit_length()
                            b = F(sum(path[:m]), m)-mean
                            assert b > 0 and b*b > t*t*second
                            crossed = True
                        cnt["批量前缀"] += 1
                    if crossed:
                        joint += mass
                assert joint <= 2/t**2
    print("NPL17、22–25", dict(cnt))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--lean"]):
        raise SystemExit("Use check.py [--lean]")
    for test in (pool_tests, su2_tests, quadrature_tests, slab_geometry, correction_tests):
        test()
    if "--lean" in sys.argv:
        lean()
