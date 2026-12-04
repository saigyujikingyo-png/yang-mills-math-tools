"""Exact checks for the pressure and finite-volume shear estimates."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


def check_geometry(length):
    """Return incidence counts after omitting the common 1/sqrt(V) factor."""
    faces_at_edge = defaultdict(list)
    faces_at_pair = Counter()
    faces = []

    def shift(x, axis):
        y = list(x)
        y[axis] = (y[axis] + 1) % length
        return tuple(y)

    for x in product(range(length), repeat=3):
        for axis, sign in ((0, 1), (1, -1)):
            edges = (
                (x, axis), (shift(x, axis), 2),
                (shift(x, 2), axis), (x, 2),
            )
            faces.append(edges)
            for edge in edges:
                faces_at_edge[edge].append(sign)
            for pair in combinations(edges, 2):
                faces_at_pair[frozenset(pair)] += 1

    volume = length**3
    assert len(faces) == 2 * volume
    assert set(faces_at_pair.values()) == {1}
    assert all(sum(len(faces_at_edge[e]) for e in face) == 12 for face in faces)
    for (_, axis), signs in faces_at_edge.items():
        assert len(signs) == (2, 2, 4)[axis]
        assert sum(signs) == (2, -2, 0)[axis]
    same_edge_cost = F(4, factorial(2) * volume) * sum(
        sum(signs)**2 for signs in faces_at_edge.values()
    )
    assert same_edge_cost == 16


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conjugate(x):
    return (x[0], -x[1], -x[2], -x[3])


def plaquette_scalar(links):
    a, b, c, d = links
    return multiply(multiply(a, b), multiply(conjugate(c), conjugate(d)))[0]


def check_mixed_derivatives():
    units = tuple(tuple(int(i == j) for i in range(4)) for j in range(4))
    point = (
        (F(3, 5), F(4, 5), 0, 0), (F(-2, 3), F(1, 3), F(2, 3), 0),
        (0, 0, F(5, 13), F(12, 13)), (F(1, 2),) * 4,
    )
    assert all(sum(x*x for x in u) == 1 for u in point)
    costs = []
    for order in (2, 3, 4):
        for slots in combinations(range(4), order):
            norm = F(0)
            for indices in product(range(4), repeat=order):
                arguments = list(point)
                for slot, index in zip(slots, indices):
                    arguments[slot] = units[index]
                norm += plaquette_scalar(arguments)**2
            assert norm == 4**(order - 1)
        costs.append(2 * comb(4, order) * norm)
    assert costs == [48, 128, 128]


def check_constants():
    for beta in [F(2), F(5, 2), F(2299188, 1000000), F(3), F(20), F(2000)]:
        ell = 1 - 2 / beta
        for i in range(51):
            h = F(i, 100)
            first = 24 * beta * (1 - ell)**2 + 72 * ell / (1 - h*h)
            total = first + 16 * ell**2 + 48 + 128 / beta + 128 / beta**2
            upper = 160 - 32 / beta + 192 / beta**2
            assert total <= upper <= 192
            if h == F(1, 2):
                assert total == upper
    assert 192 * F(6, 4) == 288
    for indices in combinations(range(1, 10), 3):
        spectrum = [(F(i, 10), F(i + 2, 3)) for i in indices]
        w0 = sum(weight for s, weight in spectrum)
        w2 = sum(s*s*weight for s, weight in spectrum)
        inv = sum((1/s-s)*weight for s, weight in spectrum)
        curvature = sum((1+s)/(1-s)*weight for s, weight in spectrum)
        assert w2*w2 <= w0*w0 <= inv*curvature/4
        for n in range(15):
            wn = sum(s**n * weight for s, weight in spectrum)
            assert (2*n+1) * wn <= curvature


def check_tilted_chain():
    # Rational hyperbolic point and rational ratio H/q from a Pythagorean triple.
    # This makes both eigenvalues and their spectral projections rational.
    checked = 0
    for t in (F(1, 30), F(1, 12), F(1, 7), F(1, 5)):
        hypercos = (1+t*t)/(1-t*t)
        hypersin = 2*t/(1-t*t)
        for ratio, hypotenuse in ((F(3, 4), F(5, 4)), (F(4, 3), F(5, 3)),
                                  (F(5, 12), F(13, 12)), (F(12, 5), F(13, 5))):
            q = hypersin/(hypersin+ratio)
            if q >= F(1, 2):
                continue
            a = 1-q
            width = q*hypotenuse
            assert width**2 == q*q + a*a*hypersin**2
            top, other = a*hypercos+width, a*hypercos-width
            assert top*other == 1-2*q > 0
            # Projector onto the positive highest eigenvector of the symmetric transfer.
            proj_hi = (a*(hypercos+hypersin)-other)/(top-other)
            proj_lo = (a*(hypercos-hypersin)-other)/(top-other)
            magnet = proj_hi-proj_lo
            var = 1-magnet**2
            s = other/top
            assert proj_hi+proj_lo == 1
            assert var == q*q/width**2
            log_top_second = a*q*q*hypercos/width**3
            assert var*(1+s)/(1-s) == log_top_second
            assert var*(1/s-s) == 4*a*q*q*hypercos/((1-2*q)*width)
            assert var*(1/s-s) <= 4*a*q/(1-2*q)
            checked += 1
    assert checked >= 10
    return checked


def check_zero_field_obstruction():
    for k in (F(2), F(5, 2), F(4), F(27), F(100), F(100000)):
        s = 1-1/k
        w = lambda n: (k*s**n + F(1, 2)**n)/8
        assert w(0)-w(2) == (2-1/k+F(3, 4))/8 > F(19, 486)
        assert w(-1)-w(1) <= F(9, 16) < F(379, 2)
        assert (k-2)/8 <= w(2) <= (k+1)/8
        q = 1/(2*k)
        all_fields_upper = (4*k*(1-q)*q/(1-2*q) + F(3, 2))/8
        assert all_fields_upper <= F(9, 16)
    for length, b in product((4, 6, 8), (F(1, 4), F(1, 2), F(3, 4))):
        volume = length**3
        k = volume*b*b
        # The second cumulant follows from the exact product of two cosh factors.
        second_cumulant = 2*(b*volume/4)**2 + 2*volume*F(1, 4)**2
        assert second_cumulant/volume == (k+1)/8
        for i in range(-10, 11):
            t = F(i, 40)
            difference = (5*t*t/16+b*b/4) - (b*abs(t)/2+t*t/16)
            assert difference == (b-abs(t))**2/4 >= 0


def check_two_slice_ratio():
    g, inv_bound = F(19, 486), F(379, 2)
    norm_lower = g/(g+inv_bound)
    assert norm_lower == F(19, 92116)
    c = F(1, 64)
    assert F(1, 6)/(1-F(1, 20)) < F(1, 5)
    assert c*c/5 < norm_lower/4
    assert F(31, 32)*F(3, 4)**2 > F(1, 2)
    assert F(5, 4)**2 == F(25, 16)
    # Values of the exponential are rational. State reversal commutes with P.
    source = (-2, -1, 0, 1, 2)
    for field in (F(201, 200), F(401, 400)):
        plus = [field**j for j in source]
        minus = [1/x for x in plus]
        sh = [(x-y)/2 for x, y in zip(plus, minus)]
        for persistence in (F(1, 5), F(2, 3), F(7, 8)):
            def applied(values):
                mean = sum(values)/len(values)
                return [persistence*x+(1-persistence)*mean for x in values]

            p_plus, p_minus, p_sinh = map(applied, (plus, minus, sh))
            z_same = sum(x*x for x in p_plus)/len(source)
            z_opp = sum(x*y for x, y in zip(p_plus, p_minus))/len(source)
            assert 1 <= z_opp <= z_same <= F(32, 31)
            assert z_same-z_opp == 2*sum(x*x for x in p_sinh)/len(source)


if __name__ == "__main__":
    for length in (4, 6, 8):
        check_geometry(length)
    check_mixed_derivatives()
    check_constants()
    chains = check_tilted_chain()
    check_zero_field_obstruction()
    check_two_slice_ratio()
    print(f"OK: 3 Wilson boxes; mixed costs 48,128,128; inverse <=192; "
          f"squared average <=288; 84 spectra; {chains} exact tilted transfers; "
          f"two-slice ratio factors 1/2,25/16.")
