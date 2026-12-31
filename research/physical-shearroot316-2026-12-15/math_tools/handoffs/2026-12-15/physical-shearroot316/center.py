"""Independent finite checks for Center.md and Audit.md. Standard library only."""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb, gcd, pi
import cmath

checks = Counter()


def cis(a):
    return cmath.exp(2j * pi * float(a % 1))


def diagonal(w):
    return w[0] + w[1], w[1] - w[0]


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def geometry():
    for x in (F(2, 3), F(1), F(9, 8), F(13, 5)):
        for y in (F(5, 7), F(1), F(7, 6)):
            for v in (F(1, 2), F(1), F(5, 4), F(17, 3)):
                scale = (x + y) / 2
                b = (x - y) / (x + y)
                t = v / (2 * y)
                a = (scale, scale * b)
                c = (scale * b, scale)
                h = tuple(t * (j - i) for i, j in zip(a, c))
                assert diagonal(a) == (x, -y)
                assert diagonal(h) == (0, v)
                assert det(a, h) == x * v / 2
                slope = (x-y)/v
                d, num = slope.denominator, slope.numerator
                p = pow(num, -1, d) if d > 1 else 0
                bezout = (1-num*p)//d
                assert d*bezout + num*p == 1
                row0 = tuple(d*i-num*j for i, j in zip(a, h))
                row1 = tuple(p*i+bezout*j for i, j in zip(a, h))
                assert row0 == (d*x, 0)
                assert row1 == (p*x-v/(2*d), v/(2*d))
                assert det(row0, row1) == det(a, h)
                assert row1[0]/row0[0] == F(p, d)-v/(2*d**2*x)
                checks["single insertion"] += 1
                for k in range(13):
                    u = y + k * v
                    z = v / (2 * u)
                    row = (u, F(0))
                    column = (-z * u, z * u)
                    assert diagonal(row) == (u, -y - k * v)
                    assert diagonal(column) == (0, v)
                    assert det(row, column) == u * v / 2
                    assert -u / v + k == -y / v
                    checks["periods"] += 1


def labels():
    # Vandermonde inversion in the phase at known energies. Test all aliased rows.
    for p in range(1, 15):
        for q in range(1, 9):
            if gcd(p, q) != 1:
                continue
            v = F(p, q)
            marks = (-23, -3, -1, 0, 0, 4, 9, 21)
            table = Counter(m % p for m in marks)
            values = []
            for k in range(1, p + 1):
                values.append(sum(cis(-m * k / v) for m in marks))
            for z in range(p):
                inv = sum(cis(z * k / v) * a for k, a in enumerate(values, 1)) / p
                assert abs(inv - table[z]) < 2e-12
                for m in marks:
                    assert ((F(m - z) / v).denominator == 1) == ((m-z) % p == 0)
                checks["residues"] += 1
    for q in range(1, 21):
        for m in range(-10, 11):
            lifts = [r for r in range(q) if (2 * (r - m)) % q == 0]
            fine = [r for r in range(2 * q) if (2 * (r - m)) % (2 * q) == 0]
            assert {r % q for r in fine} == {m % q}
            assert m % q in lifts
            checks["lift"] += 1


def exact_newton():
    # v=8, y=2. Pairing opposite labels gives the true cosines at -1/4.
    v, y = 8, 2
    weights = [(-2, F(15, 16)), (3, F(16, 17)), (2, F(20, 21)), (1, F(1))]
    jmax = 72
    ordinary = [sum(m * r ** (y + v * k) for m, r in weights)
                for k in range(jmax + 1)]
    differences = []
    for j in range(jmax + 1):
        value = sum((-1) ** k * comb(j, k) * ordinary[k] for k in range(j + 1))
        direct = sum(m * r ** y * (1 - r ** v) ** j for m, r in weights)
        assert value == direct
        differences.append(value)
        checks["exact differences"] += 1
    for x in (1, 2, 3, 4, 7, 8, 10, 13, 18, 34, 42):
        alpha = F(x - y, v)
        target = sum(m * r ** x for m, r in weights)
        c = F(1)
        total = F(0)
        for j, w in enumerate(differences):
            if j:
                c *= (j - 1 - alpha) / j
            total += c * w
        if alpha.denominator == 1:
            assert total == target
        else:
            assert abs(total - target) < F(1, 10**23)
        checks["Newton"] += 1


def mixed_derivative(n, offset):
    # lambda(V) = -a*V/V0^2 + h*((V-V0)/V0)^2. At V0, F_b=0.
    # At angles in quarter turns both sine and cosine are exact integers.
    v = D(2 * n)
    a_bound = D(offset) / (100 * v)
    tau = D("6.283185307179586476925286766559005768394338798750211641949889184615632812572418")
    rows = [(8, 13, 5, 0), (2, 22, -11, 1), (2, 37, 29, 2),
            (4, 41, -15, 3), (2, 48, 19, 4)]
    terms = []
    num = v * 0
    for multiplicity, a, h, residue in rows:
        m, a, h = D(multiplicity), D(a) / 100, D(h) / 100
        ell = v * residue / 4
        cos = D([1, 0, -1, 0][residue % 4])
        sin = D([0, 1, 0, -1][residue % 4])
        lam, lp, lpp = -a/v, -a/v**2, 2*h/v**2
        num += 4 * v * m * h / v**2 * lam.exp() * cos
        terms.append((m, ell, lam, lp, lpp, cos, sin))
    raw, draw = [], []
    lscale, dlscale = D(0), D(0)
    jmax = 72
    for k in range(jmax + 1):
        s, ds = D(0), D(0)
        for m, ell, lam, lp, lpp, c, sn in terms:
            u = D(1) + k * v
            factor = m * (u * lam).exp()
            val = factor * c
            dt = 2 * factor * ((k * lam + u * lp) * c + tau * ell * sn / v**2)
            s += val
            ds += dt
            if k == 0:
                lscale += val * (lam + v * lp)
                dlscale += dt * (lam + v * lp) + 2 * val * (2 * lp + v * lpp)
        raw.append(s * (-k * v * a_bound).exp())
        draw.append((ds - 2 * k * a_bound * s) * (-k * v * a_bound).exp())
    s, ds = raw[0], draw[0]
    assert s > 0
    lprime = (dlscale * s - lscale * ds) / s**2
    full, dfull = D(0), D(0)
    for j in range(1, jmax + 1):
        # Differentiate at the ordinary nodes first, then take the differences.
        w = sum((-1)**k * comb(j, k) * raw[k] for k in range(j + 1))
        dw = sum((-1)**k * comb(j, k) * draw[k] for k in range(j + 1))
        full += w / j
        dfull += dw / j
        direct = D(0)
        for m, ell, lam, lp, lpp, c, sn in terms:
            r = (v * (lam - a_bound)).exp()
            direct += m * lam.exp() * c * (1-r)**j
        assert abs(w - direct) < D("1e-63")
        checks["decimal differences"] += 1
    result = lprime + (dfull - (D(1)/n + ds/s) * full) / (n * s)
    target = num / s
    assert abs(2*a_bound - full/(n*s) - lscale/s) < D("1e-21")
    assert abs(result - target) < D("1e-20"), (result, target)
    checks["mixed derivative"] += 1
    return abs(result-target)


def tails():
    for r in [D(k)/100 for k in (1, 5, 10, 30, 50, 80, 95, 99)]:
        for j in (1, 2, 3, 8, 10, 16, 32, 100):
            left = -r.ln() - sum((1-r)**k / k for k in range(1, j+1))
            right = (-j*r/2).exp() * (D(2)/r).ln()
            assert -D("1e-86") <= left <= right + D("1e-86")
            assert (1-r)**j <= (-j*r).exp()
            checks["tails"] += 1


def branches():
    for sign in (1, -1):
        a = F(1, 7)
        for j in range(1, 10):
            z = sign * a * j
            assert z*z == a*a*j*j
            assert cis(z/(2*a)) == cis(-z/(2*a))
            assert z/(2*a) - (-z/(2*a)) == sign * j
            checks["coincident lifts"] += 1
    for size in range(1, 5):
        for h in range(-9, 10):
            base = Counter((i//2, i % 3) for i in range(size))
            shift = Counter((i//2+h, i % 3) for i in range(size))
            assert (base == shift) == (h == 0)
            checks["log translation"] += 1


if __name__ == "__main__":
    geometry()
    labels()
    exact_newton()
    branches()
    with localcontext() as ctx:
        ctx.prec = 100
        worst = max(mixed_derivative(n, offset)
                    for n in (4, 6, 10, 24, 100, 400) for offset in (1, 5, 10))
        tails()
    print(dict(checks))
    print(f"maximum absolute error in (6) at J=72: {worst:.3e}")
