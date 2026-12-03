"""Exact checks for seed20-proof.md. Standard library, no file output."""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import prod


def series(x, offset=None):
    """Enclose exp(x), Z(x) (offset 1), or 4 Z'(x)/x (offset 2)."""
    def ratio(k):
        if offset is None:
            return x / k
        return x*x / (4*k*(k+offset))

    total = term = F(1)
    for k in range(1, 81):
        term *= ratio(k)
        total += term
    r = ratio(81)
    assert 0 < r < 1
    return total, total + term*r/(1-r)


def atan_bounds(x):
    a = sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(12))
    return a, a + x**25/25


@lru_cache(None)
def kappa_hi(x):
    return series(x)[1] / series(x, 1)[0]


def bounds():
    pi_lo = 16*atan_bounds(F(1, 5))[0] - 4*atan_bounds(F(1, 239))[1]
    e_lo = series(F(1))[0]
    rows = [('0.1', '1.743', '4.3193e-8'), ('0.6', '9.699', '2.2896e-6'),
            ('2.299188', '66.056', '8.8816e-9'),
            ('2.510363', '75.178', '4.5200e-9')]
    for beta, upper, lower in rows:
        b = F(beta)
        z1, z5, z6 = [series(k*b, 1) for k in (1, 5, 6)]
        a = b*series(b, 2)[0]/(4*z1[1])
        r = z1[0]*z5[0]/z6[1]
        k5sq = kappa_hi(5*b)**2
        d2 = min(k5sq, max(kappa_hi(F(1))**2, k5sq/(e_lo*5*b)))
        c = pi_lo**2*a**4*r**7/(32*d2)
        k6 = kappa_hi(6*b)
        assert c > F(lower) and k6 < F(upper) and 0 < a < 1 and 0 < r < 1
        print(beta, 'kappa(6b)<', upper, 'C(1)>', lower,
              'approximate formula', format(float(c), '.11g'))


def det(m):
    if len(m) == 1:
        return m[0][0]
    return sum((-1)**i * v * det([row[:i]+row[i+1:] for row in m[1:]])
               for i, v in enumerate(m[0]))


@lru_cache(None)
def schur(x, d):
    if len(x) == 1:
        return x[0]**d[0]
    return sum(x[-1]**(d[0]+sum(u-1-v for u, v in zip(d[1:], k)))
               * schur(x[:-1], k)
               for k in product(*(range(i, j) for i, j in zip(d, d[1:]))))


def alternants():
    count = 0
    for size in range(1, 5):
        x = tuple(F(k+1, size+2) for k in range(size))
        z = x[0]/2
        van = prod(b-a for a, b in combinations(x, 2))
        for d in combinations(range(8), size):
            full = det([[v**j for j in d] for v in x])
            assert full == schur(x, d)*van and full > 0
            for j in range(size):
                y = x[:j]+(z,)+x[j+1:]
                part = abs(det([[v**i for i in d] for v in y])/full)
                crude = (z/x[j])**d[0] * prod(abs((z-w)/(x[j]-w))
                                               for k, w in enumerate(x) if k != j)
                assert part <= crude
                count += 1
    print('alternant interpolation checks', count)


def pd(m):
    """Strict positive definiteness by rational symmetric elimination."""
    while m:
        p = m[0][0]
        if p <= 0:
            return False
        m = [[m[i][j]-m[i][0]*m[0][j]/p for j in range(1, len(m))]
             for i in range(1, len(m))]
    return True


@lru_cache(None)
def moment(k, kind):
    a, b = F(1, 8), F(7, 8)
    if kind == 'step':
        a = F(1, 2)
    if kind == 'x':
        k += 1
    return (b**(k+1)-a**(k+1))/(k+1)


def above(indices, kind, cut):
    return pd([[moment(i+j, kind)-cut*moment(i+j, 'one')
                for j in indices] for i in indices])


def windows():
    count = 0
    for n, size, kind in product((0, 1, 4), (2, 3, 4), ('step', 'x')):
        full = tuple(range(n, n+size))
        lo, hi = F(0), F(1)
        for _ in range(48):
            mid = (lo+hi)/2
            if above(full, kind, mid):
                lo = mid
            else:
                hi = mid
        assert above(full, kind, lo) and not above(full, kind, hi)
        for inds in combinations(range(n, n+size+3), size):
            if inds != full:
                assert above(inds, kind, hi)
                count += 1
    print('strict sparse-versus-consecutive comparisons', count)


def reflection():
    # Seven binary links. The two four-link monomials share their first link.
    vertices = list(product((-1, 1), repeat=7))
    length = len(vertices)
    g = [x[0]*(prod(x[1:4])-prod(x[4:])) for x in vertices]
    signs = [(a > 0)-(a < 0) for a in g]
    left = [1+(37*i*i+3*i) % 17 for i in range(length)]
    z, a = F(5, 4), F(3, 5)
    for right in (left, [1+(19*j*j+7*j+1) % 29 for j in range(length)]):
        ww = hv = hh = vv = 0
        for i, x in enumerate(vertices):
            for j, y in enumerate(vertices):
                # e^(beta x.y) with beta=log(2); common denominator 2^7.
                w = 4**sum(s == t for s, t in zip(x, y))
                ww += w*left[i]*right[j]
                hv += w*g[i]*signs[j]*right[j]
                hh += w*g[i]*g[j]
                vv += w*signs[i]*signs[j]*left[i]*right[j]
        W = F(ww, 128*sum(left)*sum(right))
        h_v = F(hv, 128*length*sum(right))/W
        h_h = F(hh, 128*length**2)/W
        assert h_v == z**7*a**4*F(sum(w*abs(t) for w, t in zip(right, g)),
                                   sum(right))/W
        # Binary Haar E[g^2] = 2, whereas SU(2) has E[g^2] = 1/2.
        assert h_h == z**7*a**4*2/W
        if right is left:
            assert h_v**2 <= h_h*F(vv, ww)
    print('reflection identities, binary pair configurations', 2*length**2)


def spectral_examples():
    def c(n):
        return 4*(F(1, 2)**(n+1)-F(1, 4)**(n+1))/(n+1)

    def mix(n):
        return (3*c(n)+F(3, 4)**n)/4

    n = 4096
    assert abs(n*c(n)**2/c(2*n)-4) < F(1, 100)
    assert abs(mix(n)**2/mix(2*n)-F(1, 4)) < F(1, 10**12)
    # A mass at transfer zero would be removed by a positive time shift.
    zeromix = lambda k: (F(0)**k+F(1, 2)**k)/2
    hankel = lambda i: det([[zeromix(a+b) for a in i] for b in i])
    assert hankel([0, 1]) > 0 and hankel([1, 2]) == 0
    print('spectral controls, n', n)


def trace_order():
    # A finite positive spectral measure. The base x*dnu has integer weights.
    X = [F(k, 9) for k in (1, 2, 3, 5, 6, 8)]
    W = [7, 4, 9, 5, 2, 3]

    @lru_cache(None)
    def mu(n):
        return sum(w*x**n for x, w in zip(X, W))

    def tr(I, verify=True):
        g0 = [[mu(i+j-2) for j in I] for i in I]
        g1 = [[mu(i+j-1) for j in I] for i in I]
        denom = det(g0)
        num = sum(det([g1[i] if i == k else g0[i] for i in range(len(I))])
                  for k in range(len(I)))
        if verify:
            z = deriv = F(0)
            for js in combinations(range(len(X)), len(I)):
                weight = prod(W[j] for j in js)
                weight *= det([[X[j]**(i-1) for i in I] for j in js])**2
                z += weight
                deriv += weight*sum(X[j] for j in js)
            assert (z, deriv) == (denom, num)
        return num/denom

    ntests = 0
    old = F(0)
    for n in range(1, 7):
        t = tr(tuple(range(1, n+1)), n <= 4)
        assert t > old
        old = t
        if n <= 4:
            for inds in combinations(range(1, n+4), n):
                assert tr(inds) >= t
                ntests += 1
    assert old == sum(X)
    print('trace comparisons and exact ordered determinant sums', ntests)


@dataclass(frozen=True)
class G:
    # Gaussian rational arithmetic for the two complex branches.
    re: F
    im: F = F(0)

    def __neg__(self):
        return G(-self.re, -self.im)

    def __add__(self, b):
        return G(self.re+b.re, self.im+b.im)

    def __sub__(self, b):
        return self+(-b)

    def __mul__(self, b):
        return G(self.re*b.re-self.im*b.im, self.re*b.im+self.im*b.re)

    def __truediv__(self, b):
        r = b.re*b.re+b.im*b.im
        assert r > 0
        c = self*G(b.re, -b.im)
        return G(c.re/r, c.im/r)


def folded_poles():
    # The product Poisson model obeys both ordinary-axis representations.
    # Its diagonal density has a pole away from the allowed real cut.
    one, two, zero = G(F(1)), G(F(2)), G(F(0))
    checks = 0
    for beta in (F(1, 8), F(1, 4), F(1, 3)):
        r = G(beta)
        s = r*r

        def pk(z):
            return (one-s)/((one-r*z)*(one-r/z))

        for t in (F(3, 4), F(1), F(4, 3)):
            u = G((1-t*t)/(1+t*t), 2*t/(1+t*t))
            assert u.re**2+u.im**2 == 1 and abs(u.re) < F(1, 2)
            for zm in (F(3, 4), F(4, 5), F(5, 6)):
                z = G(zm)
                x = z*z/u
                # Sum (1-s) sum_m s^m D_m(q1) D_m(k) on the diagonal lattice.
                direct = (one-s)/((one-x)*(one-u))*(
                    one/(one-s/(x*u))-x/(one-s*x/u)
                    -u/(one-s*u/x)+x*u/(one-s*x*u))
                folded = (pk(z)*pk(z/u)+pk(-z)*pk(-z/u))/two
                assert direct == folded
                checks += 1
            x0 = s/u
            assert x0.im != 0
            # The z=r pole is entirely in the first branch.
            assert pk(-r)*pk(-r/u) != zero
            residue = (one-s)*x0/((one-x0)*(one-u))
            assert residue == x0*pk(r/u) and residue != zero
    print('folded complex identities', checks, 'nonreal poles', checks//3)


if __name__ == '__main__':
    bounds()
    alternants()
    windows()
    reflection()
    spectral_examples()
    trace_order()
    folded_poles()
