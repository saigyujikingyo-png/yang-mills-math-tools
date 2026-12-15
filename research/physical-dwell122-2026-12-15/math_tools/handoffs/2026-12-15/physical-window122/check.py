"""Finite algebra checks for physical-window122. Python standard library only."""

from fractions import Fraction
from itertools import product
from math import exp, expm1, isclose, log, log1p, sqrt
from random import Random


def close(x, y, *, tol=2e-10):
    assert isclose(x, y, abs_tol=tol, rel_tol=tol), (x, y)


def tr(a):
    return list(zip(*a))


def mm(a, b):
    bt = tr(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in bt] for row in a]


def pair(a, b):
    return sum(x*y for row, col in zip(a, b) for x, y in zip(row, col))


def rectangles(k, b, m, n):
    """Direct contraction on each of the 9 choices of two rows and two columns."""
    a = [[k, b], [m, n]]
    z = {}
    for u, v in product(range(3), repeat=2):
        r, s = int(u > 0), int(u > 1)
        c, d = int(v > 0), int(v > 1)
        x = mm(a[r][c], tr(a[s][c]))
        y = mm(a[r][d], tr(a[s][d]))
        z[u, v] = pair(x, y)
    return z


def lists_and_mixed_law(rng):
    """V8, V9 before the operator bound. All counts and probabilities exact."""
    ni, nj, na, nb = (rng.randint(2, 6) for _ in range(4))

    def matrix(rows, cols):
        return [[rng.randint(1, 9) for _ in range(cols)] for _ in range(rows)]

    k, b = matrix(ni, nj), matrix(ni, nb)
    m, n = matrix(na, nj), matrix(na, nb)
    r, s = mm(k, tr(m)), mm(b, tr(n))
    p, q = mm(tr(k), b), mm(tr(m), n)
    bestj = {(i,a): max(range(nj), key=lambda j: k[i][j]*m[a][j])
             for i, a in product(range(ni), range(na))}
    besti = {(j,d): max(range(ni), key=lambda i: k[i][j]*b[i][d])
             for j, d in product(range(nj), range(nb))}
    mass, lostj, losti, hit = 0, 0, 0, 0
    draws_j, draws_i = Fraction(), Fraction()
    joint = [[0]*nj for _ in range(na)]
    for a, d in product(range(na), range(nb)):
        picked, rows, cols = 0, set(), set()
        for i, j in product(range(ni), range(nj)):
            z = k[i][j]*m[a][j]*b[i][d]*n[a][d]
            joint[a][j] += z
            mass += z
            draws_j += z*(1-Fraction(k[i][j]*m[a][j], r[i][a]))
            draws_i += z*(1-Fraction(k[i][j]*b[i][d], p[j][d]))
            lostj += z*(bestj[i, a] != j)
            losti += z*(besti[j, d] != i)
            if bestj[i, a] == j and besti[j, d] == i:
                assert i not in rows and j not in cols
                rows.add(i)
                cols.add(j)
                picked += m[a][j]*b[i][d]
                hit += z
        assert picked**2 <= sum(x*x for x in m[a])*sum(row[d]**2 for row in b)
    assert joint == [[m[a][j]*x for j, x in enumerate(row)]
                     for a, row in enumerate(mm(n, mm(tr(b), k)))]
    assert mass == rectangles(k, b, m, n)[1, 1] == pair(r, s) == pair(p, q)
    assert hit+lostj+losti >= mass
    for lost, draws, x, y, u, v in [
            (lostj, draws_j, r, s, mm(tr(k), k), mm(tr(m), m)),
            (losti, draws_i, p, q, mm(k, tr(k)), mm(b, tr(b)))]:
        error = sum(abs(a*(a-bb)) for row, col in zip(x, y)
                    for a, bb in zip(row, col))
        off = pair(u, v)-sum(u[i][i]*v[i][i] for i in range(len(u)))
        assert lost <= draws <= off+error


def groups(rng):
    """V11a via an explicit PSD error. Also check the V11c Cauchy lower bound."""
    k, h, a, d = (rng.randint(2, 6) for _ in range(4))
    y = [rng.randint(0, k-1) for _ in range(a)]
    w = [[rng.randint(0, 5) for _ in range(d)] for _ in range(a)]
    tau = rng.randint(1, 4)
    # NN* = tau I + E, E = ww*. Power iteration lower tests the op bound.
    e = mm(w, tr(w))
    upper = 0
    for g in range(k):
        ids = [i for i in range(a) if y[i] == g]
        if not ids:
            continue
        block = [[e[i][j]+tau*(i == j) for j in ids] for i in ids]
        v = [1/sqrt(len(ids))]*len(ids)
        for _ in range(50):
            out = [sum(x*t for x, t in zip(row, v)) for row in block]
            norm = sqrt(sum(x*x for x in out))
            v = [x/norm for x in out]
        upper += norm**2
    assert upper <= 2*k*tau**2+2*pair(e, e)+1e-8
    m = [[rng.randint(0, 4) for _ in range(k*h)] for _ in range(a)]
    gram = mm(tr(m), m)
    cross = sum(x for j, row in enumerate(gram)
                for l, x in enumerate(row) if j//h != l//h)
    total, captured = 0, 0
    for row in m:
        u = [sum(x*x for x in row[g*h:(g+1)*h]) for g in range(k)]
        total += sum(u)
        captured += max(u)
    assert (cross+total)*captured >= total**2


def plane(q):
    """Points and lines in the prime finite field, normalized first nonzero coordinate."""
    v = ([(1, i, j) for i, j in product(range(q), repeat=2)]
         + [(0, 1, j) for j in range(q)] + [(0, 0, 1)])
    h, d = len(v), q+1
    a = [[int((x*r+y*s+z*t) % q == 0) for (r, s, t) in v] for (x, y, z) in v]
    assert all(sum(row) == d for row in a)
    assert mm(a, tr(a)) == [[1+q*(i == j) for j in range(h)] for i in range(h)]
    return a


def check_plane(q):
    a = plane(q)
    h, d = len(a), q+1
    pi = [[1/h]*h for _ in range(h)]
    k = [[x/d for x in row] for row in a]
    # Direct 4-cycles with a fixed occupied edge, keeping all four D,C counts.
    totals = [0, 0, 0, 0]
    near = [[j for j, x in enumerate(row) if x] for row in a]
    for i, row in enumerate(near):
        for j in row:
            hist = [0, 0, 0, 0]
            for r, l in product(near[j], row):
                hist[2*(r != i)+(l != j)] += a[r][l]
            assert hist == [1, d-1, d-1, 0]
            totals = [x+y for x, y in zip(totals, hist)]
    close((totals[1]+totals[2])/sum(totals), 2*(d-1)/(2*d-1))
    if q <= 7:
        for uv, z in rectangles(k, pi, pi, pi).items():
            close(z, 1+(h-1)*q*q/d**4 if uv == (0, 0) else 1)
    return (totals[1]+totals[2])/sum(totals)


def calibration(h, c):
    p = exp(c)
    b = log1p((p-p*p)/(h-1+p*p))
    x = exp(b)*(h-1+p)
    lo, hi = 2, log(10*h)/c
    for _ in range(96):
        t = (lo+hi)/2
        if exp(b*t)*(h-1+exp(c*t)) > 2*x:
            hi = t
        else:
            lo = t
    close(x, exp(2*b)*(h-1+p*p))
    close(2*x, exp(b*t)*(h-1+exp(c*t)))
    return t, exp(c*t/2)


def lifts(q, rng):
    """Check V12--V18 by contraction before and after the isometric lift."""
    a = plane(q)
    h, d = len(a), q+1
    # Separate finite algebra tests, before imposing the large-q calibration.
    D, theta = sqrt(h), 0.6
    eta = 1/theta
    v, vm = (D-1)/h, (D**theta-1)/h
    u = 1+v
    params = [(u, v), (u**eta, v**eta), (1+vm, vm), (1, 0)]

    def edge(x, y):
        return [[sqrt(x)/h+sqrt(y/q)*(bit-d/h) for bit in row] for row in a]

    mats = [edge(*p) for p in params]
    for mat, (x, y) in zip(mats, params):
        assert min(map(min, mat)) >= 0
        for i, row in enumerate(mm(tr(mat), mat)):
            for j, z in enumerate(row):
                close(z, (x-y)/h+y*(i == j))
    for (r, s), z in rectangles(*mats).items():
        counts = [(2-r)*(2-s), (2-r)*s, r*(2-s), r*s]
        val = 0
        for coord, mult in [(0, 1), (1, h-1)]:
            e = mult
            for pp, n in zip(params, counts):
                e *= pp[coord]**(n/2)
            val += e
        close(z, val)
    z = h-1+D**2
    close(h*(u*u+(h-1)*v*v), z)
    close(h*h*(h-1)/h**2+h*(v+1/h)**2*h, z)

    # Explicitly test endpoint realignment in both directions.
    for _ in range(2000):
        x, y, xp, yp = (rng.randrange(h) for _ in range(4))
        if rng.random() < 0.5:
            yp = (xp-x+y) % h
        gram = ((x-y-xp+yp) % h == 0)/h+v*(x == xp and y == yp)
        time = ((x-xp-y+yp) % h == 0)*(D if x == xp else 1)/h
        close(gram, time)
        x, y, xp, yp = (rng.randrange(h*h) for _ in range(4))
        if rng.random() < 0.5:
            yp = (xp-x+y+h*rng.randrange(h)) % (h*h)
        elif rng.random() < 0.5:
            yp = (xp-x+y) % (h*h)
        r, rp = (x-y) % (h*h), (xp-yp) % (h*h)
        i, j = (x-xp) % (h*h), (y-yp) % (h*h)
        gram = (r % h == rp % h)/h**3+v*(r == rp)/h**2
        space = (u-v)*(i % h == j % h)/h**3+v*(i == j)/h**2
        close(gram, space)
    # Freeze one coordinate per slice. Each block has one entry per row/column.
    c = 0.2
    xi = 0.0
    for x, y in product(range(h), repeat=2):
        values = [exp(c/2) if j == x else 1 for j in range(h)]
        assert len({(j-x+y) % h for j in range(h)}) == h
        xi += (sum(values)/h)**2
    close(xi, (h-1+exp(c/2))**2)


def continue_paths(q, *, c=0.2, theta=0.6):
    """Scalar identities only. No projective plane construction for large q."""
    h = q*q+q+1
    t, D = calibration(h, c)
    assert D < q+1
    a, m = (D-1)/h, (D**theta-1)/h
    eta = 1/theta
    w1 = expm1(eta*log1p(a))-a**eta
    y1 = w1+h*a**eta
    spatial = expm1(eta*log1p(m))
    temporal = (expm1(theta*log1p(w1))
                + (expm1(theta*log1p(y1))-expm1(theta*log1p(w1)))/h)
    assert temporal > spatial
    z = h-1+D*D
    gap = (temporal-spatial)/a
    short = (h-1)*expm1(2*log1p(w1)/t)+expm1(2*log1p(y1)/t)
    assert short >= (h-1)*2*log1p(w1)/t-1e-10
    # The two endpoint likelihood tests of P2, including the exactly calibrated Z.
    ratio = (h-1+exp(2*c))/z
    assert ratio < 2 < ratio*D*D/exp(2*c)
    off = (1+a)**eta-a**eta
    on = (off+h*a**eta)/(1+h*a)
    threshold = h*((1+a)**(1+eta)+(h-1)*a**(1+eta))/z
    assert on < threshold < off
    return gap, short


def peak():
    """V4--V5 with an independent scalar model before taking the fixed-m limit."""
    a, b = 0.9, 0.6
    worst = 0
    for ell in [20, 80, 320]:
        t, h = ell/a, exp(ell)
        for m in [1, 2, 4]:
            for u, v in product(range(3), repeat=2):
                exponent = (t+u*m)*(a+b*v*m/t)
                observed = exp(-m*(u*a+v*b))*(h-1+exp(exponent))/(2*h-1)
                predicted = (1+exp(-m*(u*a+v*b)))/2
                correction = (expm1(u*v*b*m*m/t)*h+1-predicted)/(2*h-1)
                # Exact correction uses predicted - exp(-m*(u*a+v*b)).
                close(observed-predicted, correction)
                if ell == 320:
                    worst = max(worst, abs(observed-predicted))
    return worst


def leakage(q, c=0.2):
    """One high mode and a heat flow on the remaining h-1 labels."""
    h = q*q+q+1
    t, d = calibration(h, c)
    s, z = t/2, h-1+d*d
    rate = 1/(s*sqrt(h))

    def low(w):
        return exp(-rate*w)

    def off(w):
        # Low block is low(w) I + (1-low(w)) J/(h-1).
        return -(h-2)*expm1(-rate*w)/h

    # Endpoint differences are uniform on h labels.
    assert off(s)*sqrt(h) <= 1
    pos = expm1(c)/sqrt(h)
    assert (h-2)*rate**2*low(1) <= 1
    for m in (1, 3, s, t):
        # Check both signed estimates separately.
        rise = d*(-expm1(-c*m))/h
        fall = exp(-c*m)*(h-2)*(low(s)-low(s+m))/h
        decay = (h-2)*low(1)*expm1(-rate)**2
        zprev = exp(c*(t-1))+1+(h-2)*low(t-1)
        assert rise <= 10*sqrt(z/h)*pos
        assert fall <= 10*sqrt(zprev*decay)/h
        close(exp(-c*m)*off(s+m), exp(-c*m)*off(s)+fall)
        # V21 uses sqrt(Z) from the actual perturbed long circle.
        true_z = exp(c*t)+1+(h-2)*low(t)
        assert h*exp(-c*m)*off(s+m)/sqrt(true_z) <= 2
    return sqrt(h)*off(s)


def main():
    rng = Random(122)
    for _ in range(36):
        lists_and_mixed_law(rng)
        groups(rng)
    print("V8--V11c  36 exact mixed laws and 36 group bounds")
    values = [check_plane(q) for q in (2, 3, 5, 7, 11)]
    print("V11  incidence mismatch", *("%.8f" % x for x in values))
    for q in (2, 3, 5, 7):
        lifts(q, rng)
    print("V12--V18  4 lifted contractions and 8000 pairs of realignments")
    values = [continue_paths(q) for q in (17, 19, 23, 53, 257, 65537, 2**32)]
    assert abs(values[-1][0]-1) < 0.001
    print("V19  path gap divided by a*", *("%.8f" % x for x, _ in values))
    print("V4--V5  finite correction checked, max for log h = 320", "%.8f" % peak())
    values = [leakage(q) for q in (17, 23, 53, 257, 65537)]
    print("V20--V21  normalized nonzero leakage", *("%.8f" % x for x in values))


if __name__ == "__main__":
    main()

