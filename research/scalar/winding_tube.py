"""Deterministic checks for private axial links in a spatial SU(2) APE winding."""

from collections import Counter
from functools import lru_cache
from itertools import product

import numpy as np
from scipy.integrate import quad
from scipy.special import ive


def shift(point, axis, amount=1):
    result = list(point)
    result[axis] += amount
    return tuple(result)


def stencil(axis):
    origin = (0, 0, 0)
    out = [(origin, axis)]
    for k in range(3):
        if k == axis:
            continue
        up = shift(origin, k)
        down = shift(origin, k, -1)
        end = shift(origin, axis)
        out.extend([(origin, k), (up, axis), (end, k),
                    (down, k), (down, axis), (shift(down, axis), k)])
    return out


@lru_cache(None)
def descendants(steps, axis):
    if steps == 0:
        return Counter({((0, 0, 0), axis): 1})
    result = Counter()
    for shift0, child in stencil(axis):
        for (site, direction), count in descendants(steps-1, child).items():
            at = tuple(a+b for a, b in zip(shift0, site))
            result[at, direction] += count
    return result


def check_support():
    for m in range(1, 7):
        support = descendants(m, 0)
        for k in (1, 2):
            for sign in (-1, 1):
                want = (shift((0, 0, 0), k, sign*m), 0)
                extreme = {key: v for key, v in support.items()
                           if key[1] == 0 and sign*key[0][k] >= m}
                assert extreme == {want: 1}
        print(f"{m} APE steps: {len(support)} raw links, one private occurrence on each outer line")


def check_single_step():
    angles = np.linspace(0., .25, 400)[1:]
    dimensions = np.arange(2, 251)[:, None]
    chars = np.sin(dimensions*angles)/(dimensions*np.sin(angles))
    assert np.max(np.abs(chars)-np.cos(angles)) < 1e-13
    for kappa in (0., .5, 4., 20., 100., 1000.):
        density = lambda t: np.exp(kappa*(np.cos(t)-1))*np.sin(t)**2
        integral = lambda f: quad(f, 0., np.pi, epsabs=1e-14, epsrel=2e-12)[0]
        mass = integral(density)
        perp = integral(lambda t: density(t)*np.sin(t)**2/3)/mass
        exact = 1/4 if kappa == 0 else ive(2,kappa)/(kappa*ive(1,kappa))
        assert abs(perp-exact) < 3e-12 and perp+1e-13 >= 1/(4+kappa)
        for c in (0., .3, 1., 2., 7.):
            # Offset and vMF mode parallel; the vector mean is then axial.
            def transformed(t):
                h = np.hypot(c+np.cos(t), np.sin(t))
                return (c+np.cos(t))/h
            mean = integral(lambda t: density(t)*transformed(t))/mass
            bound = 1-2/((1+c)**2*(4+kappa))
            assert mean**2 <= bound+2e-12
    print("S³ transverse variance, one-step fundamental bound and 249 SU(2) characters passed")


def check_geometry():
    for r, B in product((.25, .1, .01, .001), (0., .5, 1., 2., 7.)):
        for bdot in np.linspace(-B, B, 1001):
            selected = max(abs(1+bdot), abs(1+np.cos(r/2)*bdot))
            assert selected >= r*r/16-2e-15
    print("Normalized-translation ball estimates passed on the deterministic parameter grid")


def check_conditional_background():
    # The coordinates are transverse j,k,t. All non-axial links are the identity.
    target = (0, 0, 0)
    private = (1, 0, 0)
    center = {target: 1}
    others = [shift(target, k, s) for k in (0, 1) for s in (-1, 1)
              if shift(target, k, s) != private]
    for site in others:
        center[site] = -1
    neighbors = [shift(private, k, s) for k in range(3) for s in (-1, 1)]
    for site in neighbors:
        if site != target:
            assert center.get(site, -1) == -1
            center[site] = -1
    assert private not in center
    assert 4*center[target] + sum(center[x] for x in others) == 1
    assert sum(center[x] for x in neighbors) == -4
    print("Wilson neighbors give vMF field -4 beta and exact APE sum I+q")


if __name__ == "__main__":
    check_support()
    check_single_step()
    check_geometry()
    check_conditional_background()
