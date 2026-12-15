"""Independent finite probability and transfer examples for the strip test."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, exp, fsum, log, prod, sqrt
from random import Random


def tv(p, q):
    return sum(abs(x-y) for x, y in zip(p, q))/2


def margins(mu, width):
    height = len(mu)//width
    p = [sum(mu[width*i:width*(i+1)]) for i in range(height)]
    q = [sum(mu[j::width]) for j in range(width)]
    return [a*b for a in p for b in q]


def random_vec(rng, n, zero=False):
    v = [rng.randint(int(not zero), 13) for _ in range(n)]
    if not sum(v):
        v[-1] = 1
    return [F(x, sum(v)) for x in v]


def two_sample(mu, width, tests):
    """Exact law of the antisymmetric tests on two iid samples."""
    law = defaultdict(F)
    for i, j in product(range(len(mu)), repeat=2):
        il, ir = divmod(i, width)
        jl, jr = divmod(j, width)
        key = tuple(F(f[i]+f[j]-f[il*width+jr]-f[jl*width+ir], 2)
                    for f in tests)
        law[key] += mu[i]*mu[j]
    assert sum(law.values()) == 1
    return law


def step(law, r):
    ans = {(0,)*len(next(iter(law))): F(1)}
    for _ in range(r):
        new = defaultdict(F)
        for x, y in product(ans, law):
            new[tuple(a+b for a, b in zip(x, y))] += ans[x]*law[y]
        ans = new
    return ans


def triple():
    rng = Random(985120)
    cnt = 0
    for width, height, m in product((2, 3), (2, 3), (2, 3, 4)):
        for n in (1, 2, 3):
            p = random_vec(rng, m)
            mu = [random_vec(rng, width*height, True) for _ in p]
            nu = [margins(r, width) for r in mu]
            tests = [[int(x>y) for x, y in zip(a, b)] for a, b in zip(mu, nu)]
            mixed = [defaultdict(F), defaultdict(F)]
            cond = [[step(two_sample(a, width, tests), n) for a in row]
                    for row in (mu, nu)]
            for k in (0, 1):
                for i, law in enumerate(cond[k]):
                    for x in list(law):
                        mixed[k][x] += p[i]*law[x]
                        if k:
                            assert law[x] == law.get(tuple(-a for a in x), 0)
                    assert sum(x[i]*w for x, w in law.items()) == (
                            0 if k else n*tv(mu[i], nu[i]))
            for z in (F(1, 4), F(1, 2), F(3, 4)):
                # Evaluate the three-batch test by disintegrating, never sampling.
                both = []
                for k in (0, 1):
                    total = F(0)
                    for i, law in enumerate(cond[k]):
                        scores = [sum(w*(int(y[j] >= z)-int(y[j] <= -z))
                                      for y, w in law.items()) for j in range(m)]
                        for x in law:
                            ids = [j for j in range(m) if x[j] >= z]
                            total += p[i]*law[x]*sum((scores[j]**2 for j in ids),
                                                     F(0))/max(1, len(ids))
                    both.append(total)
                assert 0 <= both[0] <= 1 and both[1] == 0
                c, d, t = F(0), F(0), F(0)
                for i, law in enumerate(cond[0]):
                    score = sum(w*(int(y[i] >= z)-int(y[i] <= -z))
                                for y, w in law.items())
                    for x, w in law.items():
                        if not w or x[i] < z:
                            continue
                        alpha = p[i]*w*min(F(1), mixed[1][x]/mixed[0][x])
                        size = sum(a >= z for a in x)
                        c += alpha*abs(score)
                        d += alpha*score**2/size
                        t += alpha*size
                assert c*c <= d*t and d <= both[0]
                assert t <= sum(w*sum(a >= z for a in x)
                                for x, w in mixed[1].items())
                cnt += 1
    print("D1–D5:", cnt, "exact conditional three-batch tests")


def d7():
    rng = Random(348)
    count = 0
    for d, m, width, height, den in product(
            (1, 2, 3), (2, 4), (2, 3), (2, 4), (2, 25, 500)):
        p = random_vec(rng, m)
        c = [random_vec(rng, d, True) for _ in p]
        y = [random_vec(rng, width*height, True) for _ in p]
        law = [v*a*b for v, row, mu in zip(p, c, y) for a in row for b in mu]
        mix = random_vec(rng, len(law))
        obs = [(x*(den-1)+z)/den for x, z in zip(law, mix)]
        ref = sum(v*tv(mu, margins(mu, width))**2 for v, mu in zip(p, y))
        root = cross = F(0)
        model = []
        siz = width*height
        for i in range(0, len(obs), siz):
            v = sum(obs[i:i+siz])
            q = [x/v for x in obs[i:i+siz]]
            r = margins(q, width)
            model.extend(v*a for a in r)
            root += v*tv(q, r)**2
            cross += v*tv(q, r)
        assert tv(obs, model) == cross and cross**2 <= root
        assert abs(root-ref) <= 13*tv(obs, law)
        count += 1
    print("D7:", count, "full conditional tables including zero-mass reports")


def d8():
    count = 0
    for r, theta in product(range(1, 5), [F(1, 5), F(1, 2), F(3, 4)]):
        d = 1 << r
        chi = [[(-1)**((j & k).bit_count()) for k in range(d)] for j in range(1, d)]
        for n in range(1, 5):
            num, den = theta.numerator, theta.denominator
            diff = 0
            base = (d-1)*den**n
            # Difference x xor y is uniform under the null.
            for word in product(range(d), repeat=n):
                val = sum(prod(den+num*row[x] for x in word) for row in chi)
                diff += abs(val-base)
            e = F(diff, 2*base*d**n)
            assert theta/d <= e <= ((1+theta)**n-1)/d
            if n == 1:
                assert e == theta/d
            count += 1
    print("D8:", count, "nonconstant characters and product comparisons")


def plus_examples():
    # Correlated pair law with a symmetric sign of the correlation.
    # Six-column null and alternative comparison via the count of agreements.
    ntest = 0
    for n in (25, 64, 127, 256):
        for a in (0.25, 0.5, 0.75, 0.95):
            r = 6*n
            w = (1+a)/2
            # Logs computed recursively to avoid converting large integers.
            def binom(p, i):
                return exp(log(comb(r, i))+i*log(p)+(r-i)*log(1-p))
            q = [binom(.5, i) for i in range(r+1)]
            p = [(binom(w, i)+binom(1-w, i))*.5 for i in range(r+1)]
            eps = tv(q, p)
            assert abs(fsum(q)-1)<1e-11 and abs(fsum(p)-1)<1e-11
            d = a/2
            assert d*d <= 2*eps+(64+8*log(1+2*eps))/n
            if n*d*d >= 16:
                assert 1 <= 2*eps+4*sqrt(2*eps)*exp(-n*d*d/16)
            ntest += 1
    print("D2–D3:", ntest, "binomial sign tests (floating point)")


def ring():
    # Short versus long time marginals with a nonconstant leading eigenfunction.
    # W is symmetric PD and entrywise positive, the top scale is arbitrary.
    def matmul(a, b):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)]
                for row in a]

    def trace(a):
        return sum(row[i] for i, row in enumerate(a))

    def entries(a):
        return [x for row in a for x in row]

    rng = Random(5869)
    cases = 0
    for dim, long in product((2, 3, 5, 7), (24, 48, 72, 96, 120)):
        y = [[rng.randint(1, 8) for _ in range(dim)] for _ in range(dim)]
        w = matmul(y, list(zip(*y)))
        for i in range(dim):
            w[i][i] += dim**2+3
        p = [None, w]
        for _ in range(2, long+1):
            p.append(matmul(w, p[-1]))
        # Use common scaling W/u and check square of R5 by integers.
        u = min(sum(row) for row in w)
        z = trace(p[long])
        b = trace(p[16])*u**(long-16)
        a = entries(p[5])
        g = entries(p[long-5])
        h = [i*u**(long-16) for i in entries(p[11])]
        assert sum(i*j for i, j in zip(a, g)) == z
        assert sum(i*j for i, j in zip(a, h)) == b
        lhs = sum(i*abs(j*b-k*z) for i, j, k in zip(a, g, h))
        assert lhs**2 <= 4*b*b*sum(i*i for i in a)*sum(
                (j-k)**2 for j, k in zip(g, h))
        cases += 1
    print("R5:", cases, "exact weighted short/long bridge comparisons")


def shifted():
    # Within-class independent rows. Check the staggered product law exactly
    # by summing full rows before alternately dropping a column.
    cnt = 0
    rng = Random(144)
    for n, classes in product((2, 3, 4), (2, 4)):
        p = random_vec(rng, classes)
        table = [random_vec(rng, 4, True) for _ in p]
        direct = defaultdict(F)
        shift = defaultdict(F)
        for j, law in enumerate(table):
            w = prod(v.denominator for v in law)
            b = [int(v*w) for v in law]
            weights = p[j]/w**(2*n)
            for rows in product(range(4), repeat=2*n):
                mul = prod(b[x] for x in rows)
                if not mul:
                    continue
                ww = mul*weights
                direct[rows[::2]] += ww
                shift[tuple((a & 2)+(c & 1) for a, c in zip(rows[::2], rows[1::2]))] += ww
        assert sum(direct.values()) == sum(shift.values()) == 1
        for key in product(range(4), repeat=n):
            for obs, law in ((direct, table), (shift, [margins(r, 2) for r in table])):
                val = sum(v*prod(a[index] for index in key) for v, a in zip(p, law))
                assert obs[key] == val
                cnt += 1
    print("R2–R3:", cnt, "exact shifted and aligned cylinder probabilities")


if __name__ == "__main__":
    triple()
    d7()
    d8()
    plus_examples()
    ring()
    shifted()
