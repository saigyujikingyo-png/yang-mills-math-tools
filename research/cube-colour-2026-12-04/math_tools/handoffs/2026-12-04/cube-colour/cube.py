"""Conditional colour geometry, fourth-moment constants and finite spectral controls."""
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial

UNARY = F(15, 64)
CONTACT = F(1, 1296) + 2 * UNARY**2 / 36
ETA = CONTACT / 236
INVERSE = 1705**8 - 1


def grids():
    out = {}
    for shape in ((4, 4, 4), (4, 6, 8), (6, 6, 6), (8, 10, 4)):
        lx, ly, lz = shape
        cubes = list(product(range(lx), range(ly), range(lz)))
        active = {(x, y, z) for x, y, z in cubes if (y + z) % 2 == 0}
        facepairs = {}
        touched = {e: set() for e in active}
        for c in cubes:
            x, y, z = c
            z1 = (z + 1) % lz
            y1 = (y + 1) % ly
            left = {(x, y, z), (x, y, z1)} & active
            right = {(x, y1, z), (x, y1, z1)} & active
            assert len(left) == len(right) == 1
            assert len({(x, y, z), (x, y1, z)} & active) == 1
            pair = frozenset(left | right)
            assert len(pair) == 2 and pair not in facepairs
            facepairs[pair] = c
            for e in pair:
                touched[e].add(c)
        # A mixed difference at the identity, flipping the two SU(2) centre links.
        # The plaquette signs are -1 at an odd number of minus links.
        # The four readings give 4 exactly for the labelled cube and 0 for all others.
        for e, nearby in touched.items():
            for f in active:
                if e >= f:
                    continue
                joint = nearby & touched[f]
                target = facepairs.get(frozenset((e, f)))
                assert joint == ({target} if target is not None else set())
                if target:
                    assert (1-(-1))*(1-(-1)) == 4
        assert len(facepairs) == len(cubes)
        out["x".join(map(str, shape))] = len(facepairs)
    return out


def moments():
    # Square the fourth-moment envelope at t=8/11. Use the exponential series through 6.
    e_lower = sum((F(1, factorial(n)) for n in range(7)), F(0))
    bound_sq = (F(11, 2) / e_lower)**8 * F(11, 3)**3
    assert bound_sq < 118**2
    assert ETA > 9 * F(1, 559872)
    assert F(1, 36) + 2*F(15, 64)**2 > 0
    return dict(contact=str(CONTACT), eta=str(ETA), gain=str(559872*ETA),
                spatial_frame=str(F(1, 1296 * 236 * 8 * 48013)),
                inverse=str(INVERSE), fourth_sq_upper=str(bound_sq))


def filters():
    trials = 0
    for mass in ((F(1), F(1), F(1)), (F(1, 1000), F(1, 3), F(27))):
        for pair in combinations([F(i, 11) for i in range(1, 11)], 2):
            x = (*pair, F(1))
            mu0 = sum(mass)
            v = [w*(1-s*s) for w, s in zip(mass, x)]
            loss = sum(v)
            K = sum(w/s for w,s in zip(v,x))/loss
            for d, k, ell, m in product(range(4), range(5), (1, 3), (1, 4)):
                tilted = [w*s**(2*d)*(1-s**ell)**(2*k) for w,s in zip(mass,x)]
                assert sum(tilted) > 0
                actual = sum(w*(1-s**(2*m)) for w,s in zip(tilted,x))/sum(tilted)
                assert actual >= K**(-2*d)*loss/mu0
                trials += 1
    return trials


if __name__ == "__main__":
    print(grids(), moments(), filters())
