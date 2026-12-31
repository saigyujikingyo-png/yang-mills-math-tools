"""Exact checks of the scalar cone and separate positivity. No file writes."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, fsum, cosh, exp, log, sqrt


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def orbit(v):
    return sorted(set(permutations(v)))


def check_psd(a):
    """Exact congruence elimination, including directions of zero variance."""
    while a:
        u = a[0][0]
        assert u >= 0
        if u == 0:
            assert all(x == 0 for x in a[0])
            a = [row[1:] for row in a[1:]]
        else:
            c = a[0][1:]
            a = [[x-c[i]*c[j]/u for j, x in enumerate(row[1:])]
                 for i, row in enumerate(a[1:])]


def cone_cases():
    # Orbit mixtures, scaled so all displacements below give rational weights.
    one = (1, 1, 1)
    count = boxes = hankel = 0
    lower = upper = pure = 0
    points = list(product(range(-2, 3), repeat=3))
    types = [(-6, -6, -6), (-3, -3, -3), (-1, -1, -1), (-3, 0, 0),
             (-3, -3, 3), (-6, 3, 0), (-6, -3, 0), (-9, 3, -6)]
    directions = [one, (-1, 1, 0), (1, 1, 0), (2, -1, 1), (1, 0, 0)]
    for i, a in enumerate(types):
        for b in types[i:]:
            slopes = orbit(a) + orbit(b)
            w = [tuple(F(x, 3) for x in s) for s in slopes]
            cap = max(max(s) for s in w)
            kap = max(F(1, 3), -cap)
            n = len(w)
            assert all(sum(s) <= -1 for s in w)
            # Z=1+M. The static atom has mass one half.
            g = sum(s[0] for s in w)/(2*n)
            d = sum(s[0]**2 for s in w)/(2*n) - g*g
            h = sum(s[0]*s[1] for s in w)/(2*n) - g*g
            assert g <= -kap/2 and d-h >= 0 and d+2*h >= 3*g*g
            lower += int(d+2*h == 3*g*g and d > g*g)
            upper += int(d == h and d > g*g)
            pure += int(d == h == g*g)
            mu = [F(1, 2), g, g, g]
            full = [(1, *s) for s in w] + [(0,)*4]*n
            mat = [[sum(F(s[p]*s[q]) for s in full)/(2*n)-mu[p]*mu[q]
                    for p in range(4)] for q in range(4)]
            assert mat[0][0] == F(1, 4) and mat[0][1:] == [g/2]*3
            check_psd([[x-mu[p]*mu[q] for p, x in enumerate(row)]
                       for q, row in enumerate(mat)])
            count += 1
            for point in points:
                # v = 6 log(2) * point. Pairwise equalization stays integral.
                weights = [F(2)**(2*dot(s, point)) for s in slopes]
                z = sum(weights)
                for p in range(3):
                    j = (p+1) % 3
                    even = list(2*x for x in point)
                    even[p] = even[j] = point[p]+point[j]
                    assert sum(F(2)**dot(s, even) for s in slopes) <= z
                    if point[p] == min(point):
                        assert sum(u*s[p] for u, s in zip(weights, w)) <= -kap*z
                boxes += 1
            for direction in directions:
                nodes = [dot(direction, s) for s in w]
                lo, hi = min(nodes), max(nodes)
                if direction == one:
                    assert hi <= -3*kap
                for selector in (lambda x: F(1), lambda x: hi-x, lambda x: x-lo):
                    moments = [sum(selector(x)*x**k for x in nodes)/n
                               for k in range(11)]
                    check_psd([[moments[p+q] for q in range(6)] for p in range(6)])
                    hankel += 1
    assert lower and upper and pure
    print("C1-C5 exact: mixtures", count, "boxes", boxes, "Hankel forms", hankel)
    print("C1 exact: lower endpoint only", lower, "upper only", upper, "both", pure)


def separate_counterexample():
    # c_ijk is symmetric. Every one-coordinate slice is a nonnegative
    # exponential sum, although some multivariate coefficients are negative.
    c = {(1, 1, 1): F(9), (2, 2, 2): F(9)}
    for key, weight in [((1, 2, 2), -1), ((0, 2, 2), F(1, 16)),
                        ((1, 3, 3), F(1, 16))]:
        c.update({p: F(weight) for p in orbit(key)})
    trials = 0
    for x, y in product((F(2)**j for j in range(-8, 9)), repeat=2):
        rows = [sum(weight*x**j*y**k for (a, j, k), weight in c.items() if a == i)
                for i in range(4)]
        assert rows[1] == x*y*(9-x*y+(x*y)**2/16)
        assert rows[2] == x*x*y*y*(9-1/x-1/y+(1/x**2+1/y**2)/16)
        assert min(rows) > 0
        trials += 1
    z = sum(c.values())
    shear = sum(w*(i-j)**2 for (i, j, k), w in c.items())/(2*z)
    assert z == F(123, 8) and shear == F(-4, 123)
    print("signed counterexample: positive rows", trials, "d-h for log M", shear)


def noncommuting():
    # Tr exp(x sigma_x + y sigma_z) / 2 = cosh(sqrt(x^2+y^2)).
    # The Taylor coefficients of x^4, y^4 and x^2 y^2 exclude a joint law.
    fourth = F(factorial(4), factorial(4))
    mixed = F(2*factorial(2)**2, factorial(4))
    assert fourth == 1 and mixed == F(1, 3)
    # Noncommuting fields. For 0<x compare the curvature and logarithmic means.
    worst = 0
    for n in range(1, 21):
        x = n/4
        for b in range(1, 5):
            delta = 2**-10
            def phi(s):
                return log(cosh(sqrt(x*x+b*b*s*s)))
            p = exp(x)/(2*cosh(x))
            q = exp(-x)/(2*cosh(x))
            exact = 2*b*b*(p-q)/(log(p)-log(q))
            def diff(t):
                return fsum([phi(t), phi(-t), -2*phi(0)])/t**2
            calc = (4*diff(delta/2)-diff(delta))/3
            worst = max(worst, abs(calc-exact))
    assert worst < 2e-8
    print("Pauli: incompatible joint fourth moment", mixed, "curvature residual", worst)


def ker_trace():
    # Exact positive W eigenvalues for q-copies. Trace B^2 via an independently
    # enumerated two-layer torus with one internal cycle per layer.
    trials = 0
    for q, k in product(range(2, 5), range(1, 4)):
        r = F(1, 2**(k*k))
        assert 1-r > 0 and 1+(q-1)*r > 0
        for length in (2, 3):
            field = list(product(range(q), repeat=length))
            def cuts(z):
                return sum(z[i] != z[(i+1) % length] for i in range(length))
            def diff(x, y):
                return sum(a != b for a, b in zip(x, y))
            tr2 = sum(r**(cuts(x)+cuts(y)+2*diff(x, y))
                      for x, y in product(field, repeat=2))
            hs2 = sum(r**(cuts(x)+cuts(y)+2*diff(x, y))
                      for x, y in product(field, repeat=2)
                      if x != y or len(set(x)) > 1)
            assert tr2-q == hs2 <= q*((1+(q-1)*r)**(2*length-1)-1)
            trials += 1
    print("OB10 exact: torus spin HS checks", trials)


if __name__ == "__main__":
    cone_cases()
    separate_counterexample()
    noncommuting()
    ker_trace()
