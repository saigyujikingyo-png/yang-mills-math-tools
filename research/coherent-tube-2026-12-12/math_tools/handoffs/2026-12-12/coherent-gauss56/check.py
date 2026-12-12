"""Independent finite checks of the coherent-window estimates. No dependencies."""
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def inverse(matrix):
    n = len(matrix)
    rows = [[Q(z) for z in row] + [Q(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for i in range(n):
        a = rows[i][i]
        assert a > 0
        rows[i] = [z/a for z in rows[i]]
        for j in range(n):
            if j == i:
                continue
            c = rows[j][i]
            if c:
                rows[j] = [x-c*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def window(k, start, d):
    c = [row[start:start+d+1] for row in k[start:start+d+1]]
    gram = sum(sum(row) for row in inverse(c))
    assert gram > 0
    # Prediction from the final site versus the common translation variance.
    assert c[0][-1]**2 <= c[-1][-1]/gram
    return gram, c


def geometry():
    nopen = ncircle = 0
    for x in (Q(5, 4), Q(3, 2), Q(2), Q(3)):
        lam = x+1/x-2
        sh = (x-1/x)/2
        def coth(t):
            return (x**(2*t)+1)/(x**(2*t)-1)
        for d in range(1, 6):
            for l, r in [(Q(0), Q(0)), (Q(1), Q(1)), (Q(1, 9), Q(15)),
                         (coth(1), coth(1)), (coth(2), coth(3))]:
                n = d+1
                a = [[Q(0)]*n for _ in range(n)]
                for j in range(d):
                    a[j][j] += 1+lam/2
                    a[j+1][j+1] += 1+lam/2
                    a[j][j+1] = a[j+1][j] = -1
                a[0][0] += sh*l
                a[d][d] += sh*r
                gram, k = window(inverse(a), 0, d)
                assert gram == d*lam+sh*(l+r)
                c, s = (x**d+x**(-d))/2, (x**d-x**(-d))/2
                assert k[0][d]**2*(c+l*s)*(c+r*s) == k[0][0]*k[d][d]
                nopen += 1
            for left, right in ((1, 1), (2, 4), (4, 3)):
                n = left+right+d-1
                a = [[(2+lam if i == j else -1 if abs(i-j) == 1 else 0)
                      for j in range(n)] for i in range(n)]
                gram, _ = window(inverse(a), left-1, d)
                assert gram == d*lam + sh*(coth(left)+coth(right))
                if left == right == 1:
                    assert gram == (d+1)*lam+2
                nopen += 1
        for n in range(3, 13):
            a = [[(2+lam if i == j else -1 if (i-j) % n in (1, n-1) else 0)
                  for j in range(n)] for i in range(n)]
            k = inverse(a)
            for d in range(1, n//2+1):
                gram, c = window(k, 0, d)
                assert gram == d*lam+2*sh*(x**(n-d)-1)/(x**(n-d)+1)
                assert c[0][0] == (x**n+1)/(x**n-1)/(2*sh)
                assert c[0][d]/c[0][0] == (x**d+x**(n-d))/(1+x**n)
                assert gram*c[0][d] <= 1
                ncircle += 1
    print(f"Geometry: {nopen} open chains, {ncircle} periodic windows, all exact.")


def shift(v, i, s=1):
    return tuple(x+s*(i == j) for j, x in enumerate(v))


def hodge():
    rng = Random(77150)
    axes = range(4)
    nboxes = 0
    for r, height in product((2, 3, 4), (1, 2, 4, 7)):
        shape = r, r, r, height
        vv = tuple(product(*(range(m+1) for m in shape)))
        inner = {v for v in vv if all(0 < x < m for x, m in zip(v, shape))}
        edges = {(v, i) for v in vv for i in axes if v[i] < shape[i]
                 and all(0 < v[j] < shape[j] for j in axes if j != i)}
        faces = [(v, i, j) for v in vv for i, j in combinations(axes, 2)
                 if v[i] < shape[i] and v[j] < shape[j]]
        a = {e: rng.randrange(-11, 12) for e in edges}
        p = {v: rng.randrange(-5, 6) for v in inner}
        g = {(v, i): p.get(shift(v, i), 0)-p.get(v, 0) for v, i in edges}
        def curl(f, v, i, j):
            return (f.get((v, i), 0)+f.get((shift(v, i), j), 0)
                    - f.get((shift(v, j), i), 0)-f.get((v, j), 0))
        def div(v, i):
            return a.get((shift(v, i, -1), i), 0)-a.get((v, i), 0)
        assert all(curl(g, *f) == 0 for f in faces)
        energy = sum(curl(a, *f)**2 for f in faces)
        energy += sum(sum(div(v, i) for i in axes)**2 for v in inner)
        split = sum(div(v, i)**2 for v in inner for i in axes)
        for v, i, j in faces:
            for k, l in [(i, j), (j, i)]:
                split += (a.get((shift(v, k), l), 0)-a.get((v, l), 0))**2
        assert energy == split
        def barrier(v):
            return Q(v[0]*(r-v[0]), 2) if v in inner else 0
        for v in inner:
            assert 8*barrier(v)-sum(barrier(shift(v, i, d)) for i in axes
                                    for d in (-1, 1)) >= 1
        nboxes += 1
    print(f"Relative Hodge identity, curl of a gradient and maximum principle: {nboxes} boxes.")


def mul(q, r):
    a, b, c, d = q
    w, x, y, z = r
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def conj(x):
    return x[0], -x[1], -x[2], -x[3]


def trace_word(z):
    return mul(mul(z[0], z[1]), mul(conj(z[2]), conj(z[3])))[0]


def gauge():
    rng = Random(1088)
    def unit():
        a = [rng.randrange(-3, 4) for _ in range(3)]
        r = sum(x*x for x in a)
        return (Q(1-r, 1+r),) + tuple(Q(2*x, 1+r) for x in a)
    h = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    edges = [(0, 1), (1, 2), (3, 2), (0, 3)]
    count = 0
    for _ in range(12):
        x = [unit() for _ in edges]
        y = [unit() for _ in edges]
        w = list(map(add, x, y))
        for vertex, axis in product(range(4), h):
            def derive(z):
                total = 0
                for i, (a, b) in enumerate(edges):
                    if vertex in (a, b):
                        updated = w[:]
                        updated[i] = (mul(axis, z[i]) if a == vertex
                                      else mul(z[i], conj(axis)))
                        total += trace_word(updated)
                return total
            assert derive(w) == 0
            assert 2*derive(y) == derive(list(map(minus, y, x)))
            count += 1
    print(f"Time-link cancellation: {count} rational SU(2) derivatives, including reversed links.")


def powers():
    m, n = Q(1, 1000), Q(4, 1000)
    t, nu = Q(480, 1000), Q(5, 1000)
    half = Q(1, 2)
    alpha = m+t-half
    boundary = 2*m-Q(1, 20)
    init = n/2+3*m+Q(45, 100)
    sol = 2*m+init
    assert init == Q(455, 1000) and sol == Q(457, 1000)
    assert nu+2*(sol-t) <= -Q(1, 25)
    hess = max(2*m+max(alpha, boundary), n+6*m-1)
    drift = max(m+n/2+half+boundary, n+3*m-half)-t
    assert hess <= -Q(17, 1000) and drift <= -Q(25, 1000)
    assert max(hess, drift, max(n, nu)-2*t, -nu) == -nu
    assert m+2*(m+alpha)+nu <= -nu
    assert 2*m+2*alpha <= -Q(36, 1000)
    gamma = Q(12, 100)
    assert gamma-Q(1, 10) == Q(2, 100)
    assert 2*m+max(t-half, boundary, 4*m-1, gamma-1) <= -Q(18, 1000)
    assert 4*m-Q(9, 10) < 0
    alpha0, kappa, h, sigma = Q(1, 20), Q(7, 10), Q(1, 8), Q(1, 20)
    assert 0 < alpha0 < Q(1, 16)
    assert 12*alpha0 < kappa < 1-4*alpha0
    assert 2*alpha0 < h < kappa/2-4*alpha0
    assert 0 < sigma < 1-2*alpha0-kappa
    assert max(2*alpha0-h, 6*alpha0-1, 2*alpha0+kappa+sigma-1) < 0
    assert 4*alpha0+kappa-1 < 0
    print("Powers: verified chart, drift, selection, angle, Hessian and gradient losses.")


if __name__ == "__main__":
    geometry()
    hodge()
    gauge()
    powers()
