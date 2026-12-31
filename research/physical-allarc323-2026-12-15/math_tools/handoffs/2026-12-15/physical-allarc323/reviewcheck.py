"""Exact finite tests of the comparison in Whole.md and examples in Review.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd


def nearby_node(p, q):
    base = (16*q+1)*q**3
    y = F(base, 16)
    s = (-pow(p, -1, q)) % q
    if gcd(s, 16*q+1) > 1:
        s = 1+(16*q+1)*(s-1)
    j = base+s
    ell = (p*j+1)//q+16
    assert gcd(ell, j) == 1 and q*ell-p*j == 16*q+1
    eta = F(ell, j)-1/y
    assert 0 < q*y*(eta-F(p, q)) == (y-q*s)/j < F(1, 16)
    return y, eta


def geometries():
    # Rational limit, irrational limit (Pell convergents), zero and 1/2 approached
    # from below. The denominator condition is imposed on the shifted angle.
    for q in range(2, 17):
        for p in range(1, q // 2 + 1):
            if gcd(p, q) == 1:
                y = q**2 * 2**24
                pairs = [(1 - 2*j*q, 2*j*p) for j in (p, 2*p)]
                yield "rational", q, F(y), F(p, q) + F(-1 if q == 2 else 1, 16*y), pairs
    p, q = 1, 2
    for _ in range(11):
        p, q = q, p + 2*q
        if q < 100:
            continue
        y, eta = nearby_node(p, q)
        pairs = []
        for f, n in [(-9, 4), (-57, 24)]:
            assert F(1, 4) < f*eta+n < F(1, 2)
            g = gcd(f, n)
            pairs.append((f//g, n//g))
            assert (f//g)/(f//g*eta+n//g) == f/(f*eta+n)
        yield "irrational", q, y, eta, pairs
    for k in range(6, 18):
        q = 2**k
        y, eta = nearby_node(1, q)
        odds = [2*(u//(2*eta))+1 for u in (F(3, 5), F(3, 4))]
        yield "zero", q, y, eta, [(-j, 1) for j in odds]
        q += 1
        y, eta = nearby_node((q-1)//2, q)
        yield "half", q, y, eta, [(-3, 2), (-7, 4)]


def check_geometry(counts):
    for kind, q, y, eta, pairs in geometries():
        assert 10*y < (eta + 1/y).denominator <= 20*y
        points = []
        for f, n in [(1, 0)] + pairs:
            r = f*eta+n
            assert gcd(f, n) == 1 and f % 2 and r > 0
            t = -f/(y*r)
            points.append(t)
            assert y*t*t < F(1, 10) and y*r*(1-t*t) > 10
            if kind == "half" and f == -3:
                assert 2 < q*(1-1/(2*r)) < 3
        left, a, b = points
        assert left < 0 < a < b and 1-a/b > F(1, 4)
        if kind == "zero":
            assert 1 < -a/left < 2 and 2 < -b/left < 4
        counts[kind] += 1

    parity = set()
    for j, ell in product(range(109, 132), range(20, 44)):
        if gcd(j, ell) != 1:
            continue
        y = F(j, 13) + F(1, 31)
        x = 1 - F(1, 5)/y
        eta = F(ell, j)-x/y
        a = pow(ell, -1, j)
        b = (1-a*ell)//j
        assert a*ell+b*j == 1
        parity.add((j % 2, a % 2))
        u, v = y/j, 2*j*x
        phi = (a*(y*eta-x)+b*y)/v
        for t in [F(-1, 17), F(0), F(2, 29), F(5, 41)]:
            # Two columns in the slanted coordinates after the deformation.
            e = ((1+t)*(y*eta+x), (1-t)*(y*eta-x))
            f = ((1+t)*y, (1-t)*y)
            c = tuple(a*i+b*k for i, k in zip(e, f))
            d = tuple(-j*i+ell*k for i, k in zip(e, f))
            assert c == (u*(1+t), phi*v*(1-t)) and d == (0, v*(1-t))
            assert c[0]*d[1] == 2*x*y*(1-t*t)
            assert tuple((j*i+a*k)/2 for i, k in zip(c, d)) == (f[0]/2, f[1]/2)
            counts["diagonal"] += 1
    assert parity == {(0, 1), (1, 0), (1, 1)}


def determinant(moments):
    coeffs = [F(1)]
    for k in range(1, len(moments)+1):
        coeffs.append(-sum(moments[j-1]*coeffs[k-j] for j in range(1, k+1))/k)
    return coeffs


def check_roles(counts):
    for i, j, h in product(range(1, 6), range(1, 6), [0, 10**500]):
        plus = [h*F(1, 2)**k + 2*F(i, 7)**k for k in range(1, 9)]
        minus = [F(j, 7)**k + F(i, 7)**k for k in range(1, 9)]
        total = [p+m for p, m in zip(plus, minus)]
        inserted = [p-m for p, m in zip(plus, minus)]
        wrong = [p+(-1)**k*m for k, (p, m) in enumerate(zip(plus, minus), 1)]
        assert wrong[0] == inserted[0] and wrong[1] == total[1] != inserted[1]
        for sign, row in [(1, plus), (-1, minus)]:
            assert [(s+sign*t)/2 for s, t in zip(total, inserted)] == row
        dp, dm, dt = map(determinant, (plus, minus, total))
        for k in range(len(dt)):
            assert sum(dp[l]*dm[k-l] for l in range(k+1)) == dt[k]
            counts["determinant"] += 1


def check_threshold(counts):
    # Use n divisible by 4 so the exponential comparison involves rationals.
    assert F(9, 8)**4 < 2
    for n, failures in product(range(4, 129, 4), range(17)):
        p = F(128-failures, 128)
        total = sum(F(comb(n, k)*failures**k*(128-failures)**(n-k), 128**n)
                    for k in range(n//4+1, n+1))
        assert 2**(n//4)*total <= (2-p)**n-p**n
        assert (2-p)**n-p**n <= 2*n*(1-p)*F(9, 8)**(n-1)
        assert 1-p <= 1-p**n
        counts["threshold"] += 1


def cutoff(z, sign):
    # As a function of the eigenvalue z. At z=0 its value is immaterial.
    if not z:
        return F(0)
    positive = min(F(1), max(F(0), 8*abs(z-F(1, 2))-F(1, 2)))
    return positive if sign == 1 else 2-positive


def branch(data, t):
    r, slope, curvature = data
    return r+t*(slope+t*curvature)


def estimate(data, sign, power, triple, counts):
    # Real symmetric matrices Q(t) diag(r_0(t),r_1(t)) Q(t)^t, where Q(t)
    # rotates by 2 atan(t). Compute spectral overlaps, without sorting roots.
    lo, s, hi = triple
    omega = (hi-s)/(hi-lo)
    assert omega*(lo-s)+(1-omega)*(hi-s) == 0
    rs = [branch(row, s) for row in data]
    ci = [cutoff(r, sign) for r in rs]
    source = sum(r**power*c for r, c in zip(rs, ci))
    active = sum(r**power for r, c in zip(rs, ci) if c)
    chord = allowance = F(0)
    for t, weight in [(lo, omega), (hi, 1-omega)]:
        d = t-s
        cross = (2*d*(1+s*t)/((1+s*s)*(1+t*t)))**2
        assert 0 < cross <= 4*d*d
        zs = [branch(row, t) for row in data]
        wc = [cutoff(z, sign) for z in zs]
        target = sum(z**power*c for z, c in zip(zs, wc))
        partial = F(0)
        for i, (r, c) in enumerate(zip(rs, ci)):
            if not c:
                continue
            assert F(1, 4) <= r <= 1
            derivative = data[i][1]+2*s*data[i][2]
            prob = [1-cross, cross] if i == 0 else [cross, 1-cross]
            mean = variance = projected = F(0)
            for p, z, cz in zip(prob, zs, wc):
                u = z-r
                assert abs(cz-c) <= 8*abs(u)
                tangent = 1+power*u/r
                assert z**power*cz >= r**power*(tangent*c-8*abs(u)*(1+power*abs(u)/r))
                mean += p*u
                variance += p*u*u
                projected += p*z**power*cz
                counts["tangent"] += 1
                if z == 0:
                    counts["zero_atom"] += 1
            assert abs(mean-derivative*d) <= 5*d*d and variance <= 5*d*d
            error = 24*abs(d)+200*power*d*d
            assert projected >= r**power*(c*(1+power*derivative*d/r)-error)
            partial += projected
        assert partial <= target
        chord += weight*target
        allowance += weight*active*(24*abs(d)+200*power*d*d)
        counts["bessel"] += 1
    assert source <= chord+allowance
    counts["comparison"] += 1
    counts["strict_defect"] += int(source > chord)


def check_comparison(counts):
    roots = [
        (F(0), F(0), F(0)),
        (F(5, 16), F(1, 5), F(-1, 4)),
        (F(7, 16), F(1, 6), F(1, 3)),
        (F(1, 2), F(-1, 7), F(1, 3)),
        (F(9, 16), F(1, 5), F(-1, 4)),
        (F(5, 8), F(1, 4), F(-1, 3)),
        (F(5, 8), F(-1, 4), F(1, 3)),
        (F(3, 4), F(0), F(-1, 2)),
    ]
    for data, sign, power, scale in product(
        combinations(roots, 2), (-1, 1), (8, 32, 88), (512, 4096)
    ):
        points = [F(k, scale) for k in (-2, 0, 3, 7)]
        for triple in combinations(points, 3):
            estimate(data, sign, power, triple, counts)
    assert counts["strict_defect"] and counts["zero_atom"]


def check_examples(counts):
    # Two endpoints, and a third with vanishing relative separation.
    for n in (8, 12, 16, 20, 24, 28, 32):
        power = n*n
        a = F(1, power)
        b = a+a*a
        def valley(t):
            return (1+t)**power + (1-t)**power
        assert valley(-a) == valley(a) > valley(0)+1
        assert 0 < valley(b)-valley(a) < 4*a
        assert 1-a/b == F(1, power+1)
        # Three well-separated points, but Y max |t|^2 stays positive.
        def peak(t):
            return (1-t*t)**power + (1-5*a+t*t)**power
        c = F(1, n)
        assert peak(-c) == peak(c) == peak(2*c) < peak(0)-F(1, 2)
        assert power*(2*c)**2 == 4
        for factor in (1-b, 1+b, 1-5*a, 1, 1-a, 1-4*a):
            assert cutoff(F(3, 4)*factor, 1) == 1
        counts["counterexamples"] += 2


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that the checks are active.")
    counts = Counter()
    check_geometry(counts)
    check_roles(counts)
    check_threshold(counts)
    check_comparison(counts)
    check_examples(counts)
    print("reviewcheck OK", " ".join(f"{key}={counts[key]}" for key in sorted(counts)))


if __name__ == "__main__":
    main()
