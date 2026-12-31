"""Exact finite algebra and real scalar checks for R1--R13. No writes."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import cosh, exp, log, sqrt
from random import Random


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def tx(a):
    return list(zip(*a))


def mult(a, b):
    return [[dot(i, j) for j in tx(b)] for i in a]


def inverse(a):
    n = len(a)
    aug = [list(map(Q, row)) + [Q(i == j) for j in range(n)] for i, row in enumerate(a)]
    for i in range(n):
        pivot = next((j for j in range(i, n) if aug[j][i]), None)
        if pivot is None:
            return None
        aug[i], aug[pivot] = aug[pivot], aug[i]
        v = aug[i][i]
        aug[i] = [x/v for x in aug[i]]
        for j in range(n):
            if j != i:
                aug[j] = [x-aug[j][i]*y for x, y in zip(aug[j], aug[i])]
    return [row[n:] for row in aug]


def exposing(slopes):
    d = len(slopes)
    if d == 1:
        return [(0, 0, 0)], [-1]
    mat = [[x-y for x, y in zip(v, slopes[-1])] for v in slopes[:-1]]
    inv = inverse(mult(mat, tx(mat)))
    if inv is None:
        return None
    right = mult(tx(mat), inv)
    rays, bases = [], []
    for i in range(d):
        b = [int(i == j)-int(i == d-1) for j in range(d-1)]
        ray = [dot(row, b) for row in right]
        c = dot(slopes[-1], ray)-int(i == d-1)
        assert all(dot(v, ray) == c+int(i == j) for j, v in enumerate(slopes))
        rays.append(ray)
        bases.append(c)
    assert sum(bases) == -1 and all(sum(x) == 0 for x in tx(rays))
    assert sum(bases)/d == -Q(1, d)
    return rays, bases


def affine_tests():
    slopes = list(product((-2, 1), repeat=3)) + [(0, 0, 0), (2, 1, 3)]
    counts = [0]*4
    for d in range(1, 5):
        for group in combinations(slopes, d):
            if exposing(group) is not None:
                counts[d-1] += 1
    return counts


def variance_tests():
    c = 0
    for n in range(2, 6):
        for v in combinations(range(-4, 4), n):
            for base in (2, 3, 5):
                for t in range(-4, 5):
                    a = [Q(base)**(t*z)*(2+j) for j, z in enumerate(v)]
                    h = sum(a)
                    lhs = dot(a, [s*s for s in v]) - dot(a, v)**2/h
                    rhs = sum(a[i]*a[j]*(v[i]-v[j])**2 for i, j in combinations(range(n), 2))/h
                    assert lhs == rhs
                    # Deleting any one vertex bounds the variance by the surviving mass.
                    for j in range(n):
                        assert rhs <= (max(v)-min(v))**2*(h-a[j])
                    c += 1
    return c


def residues():
    c = 0
    for k in range(-150, 151):
        distances = [min(k % m, (-k) % m) for m in (1, 2, 6, 12, 36, 108, 324)]
        for threshold in (0, 1, 5, 41, 131):
            w = [d*d if d >= threshold else 0 for d in distances]
            assert w == sorted(w)
            assert w[-1] == (k*k if abs(k) >= threshold else 0)
            c += 1
    return c


def scale_tests():
    # The factors j^4 and T^2 multiplying the log curvature must cancel T^6.
    count = 0
    for t, i, h in product((7, 20, 55, 110), range(-3, 4), (1, 2, 4, 5)):
        x = Q(t+i, t)
        center = t+h
        low = int(center/x)
        y0, y1 = low*x, (low+1)*x
        w = (y1-center)/x
        assert 0 <= w <= 1 and w*y0+(1-w)*y1 == center
        assert w*y0**2+(1-w)*y1**2-center**2 == (center-y0)*(y1-center)
        for y in (y0, y1):
            j = y/x
            assert (j**4*x**2/t**6)*t**2 == (y/t)**4/x**2
        left = t-int(sqrt(t))
        alpha = Q(h, center-left)
        assert alpha*left+(1-alpha)*center == t
        assert alpha*left**2+(1-alpha)*center**2-t*t == (t-left)*h
        count += 1
    return count


def differences():
    rng = Random(443)
    error = 0.0
    for _ in range(2000):
        z = [rng.uniform(-4, 4) for _ in range(7)]
        w = [rng.uniform(0.1, 10) for _ in z]
        a, b = sum(p*exp(v) for p, v in zip(w, z)), sum(p*exp(-v) for p, v in zip(w, z))
        l = (log(a)-log(b))/2
        var = sum(p*v*v for p, v in zip(w, z))-dot(w, z)**2/sum(w)
        bound = 2*sqrt(a*b)-2*sum(w)
        direct = 2*sum(p*(cosh(v-l)-1) for p, v in zip(w, z))
        assert var <= bound+1e-11
        error = max(error, abs(bound-direct)/max(1, bound))
    return error


def profile():
    slopes = [(-3, -1, -1), (-1, -3, -1), (-1, -1, -3), (-2, -2, -2)]
    rays, bases = exposing(slopes)
    # One-dimensional test retains the middle slope uniformly on exponential grids.
    points = 0
    for T in (2, 3, 5, 24, 100):
        for t in range(-8, 9):
            weights = [Q(T)**(t*v[0])/4 for v in slopes]
            p = [v[0] for v in slopes]
            var = dot(weights, [x*x for x in p])-dot(weights, p)**2/sum(weights)
            ratio = var/Q(T)**(-2*t)
            assert Q(1, 16) <= ratio <= 1
            points += 1
    maxratio = 0
    for i, (v, r, b) in enumerate(zip(slopes, rays, bases)):
        for T in (10, 100, 1000, 10000, 10**6):
            # Divide by T^b up front, so large affine intercepts are harmless.
            def H(s):
                return sum(T**float(dot(a, r)-b)*exp(s*a[0]+s*s/(2*T)) for a in slopes)/4
            j = 2*sqrt(H(-1)*H(1))-2*H(0)+T**(-3)*H(0)
            assert 0 < j < 20
            maxratio = max(maxratio, j)
    return points, maxratio


def far_rates():
    n = 0
    for t, y, m, h, b in product(range(8, 21), (2, 4, 7), (20, 50), (1, 2, 3), (Q(1, 10), Q(1, 6))):
        a, s = Q(1, m), Q(h, t)
        # Exponent in R8 including the normalized common e^(aY).
        actual = (1-s)*a*(t+y)+s*(2*a*(t+y)-2*b*t)-a*(t+y)
        assert actual == -(2*b-a)*h+a*h*y/t
        for num, den in ((1, 3), (1, 2), (2, 3)):
            sigma = 2*b-a
            beta = sigma*Q(num, den)
            L = 3/(sigma-beta)
            assert 6+L*beta-sigma*L == 3
        n += 1
    return n


if __name__ == '__main__':
    print('affine independent:', affine_tests())
    print('weighted variance:', variance_tests())
    print('residue filters:', residues())
    print('two length interpolations:', scale_tests())
    print('centred difference, maximum relative error:', differences())
    print('four slopes, one-axis tests and max scaled J:', profile())
    print('far rates:', far_rates())
