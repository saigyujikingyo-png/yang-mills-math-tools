"""Z2 lattice arithmetic for AGT. The two length-one directions have site loops."""
from itertools import product
import math

import numpy as np


def states(n):
    return np.array(list(product((-1, 1), repeat=n)), dtype=np.int64)


def same_five(q):
    return np.where(q == 1, 5, 4)


def gauge(n):
    # Walls indexed by i=t. a_i goes to i, b_i goes to i-1 in the next wall.
    # A square across wall s=i0 has its diagonal endpoints i,i+1 in that wall.
    # Variables a,b in this layer supply different paths on its two boundaries.
    v = states(n)
    gram = 1 + (v[:, None] == v[None, :]).astype(np.int64)
    gram = np.prod(gram, axis=-1)
    assert np.array_equal(gram @ gram.T, np.prod(same_five(v[:, None]*v[None, :]), axis=-1))
    idx = 1 << np.arange(n-1, -1, -1)
    def signs_to_index(x):
        return ((1+x)//2) @ idx
    T = np.zeros_like(gram)
    for a in v:
        mul = a*v
        upper = signs_to_index(a*np.roll(v, -1, axis=1))
        lower = signs_to_index(np.roll(mul, -1, axis=1))
        T += gram[:, upper] @ gram[:, lower].T
    # Each tx plaquette sign is free except for its product over the torus.
    z = (1 << (n*n)) * (9**(n*n) + 1)
    assert np.trace(np.linalg.matrix_power(T.astype(object), n)) == z
    if n == 3:
        # Direct original t,x path products, with both forward edge families.
        z0 = 0
        both = states(n*n).reshape(-1, n, n)
        for a in both:
            plaquette = a*np.roll(a, -1, axis=0)*both*np.roll(both, -1, axis=2)
            z0 += int(np.prod(same_five(plaquette), axis=(1, 2)).sum())
        assert z0 == z


def spin(n):
    # One length-one transverse direction. Its two electric/space bonds reduce
    # to w=3 for equal loop signs and w=1 otherwise. The second copy is identical.
    v = states(n)
    idx = 1 << np.arange(n-1, -1, -1)
    s = len(v)
    def shift(k):
        return ((1 + np.roll(v, -k, axis=1))//2) @ idx
    def w(u, z):
        return 1 + 2*(u == z)
    t = np.prod(w(v[:, None], v[None, :]), axis=2)
    x = np.prod(w(v, np.roll(v, -1, axis=1)), axis=1)
    ordinary = t*x[:, None]
    K = t * np.prod(w(v[:, None], np.roll(v, 1, axis=1)[None, :]), axis=2)
    power = np.linalg.matrix_power
    if n <= 4:
        zz = states(n*n).reshape(-1, n, n)
        exact = int(np.prod(w(zz, np.roll(zz, -1, axis=1))*w(zz, np.roll(zz, -1, axis=2)), axis=(1, 2)).sum())
        assert exact == np.trace(power(ordinary.astype(object), n)) == np.trace(power(K.astype(object), n))
    # Scale both transfers identically to avoid large products. Moving coordinates
    # already include the twist. Identify the two-step boundaries by their v.
    c = float(K.max())*s**0.5
    K = K/c
    ordinary = ordinary/c
    z = np.trace(power(ordinary, n))
    z_diag = np.trace(power(K, n))
    assert math.isclose(z, z_diag, rel_tol=2e-12)
    J = K @ K
    D = J[:, shift(1)]
    assert np.allclose(D, D.T, atol=1e-14)
    assert np.linalg.eigvalsh(D).min() >= -1e-11
    q = n//2
    untwisted = power(D, q)
    raw = untwisted[:, shift(-q)]
    if n % 2:
        raw = raw @ K
    else:
        assert np.trace(untwisted) > z*(1+1e-7)
    assert abs(np.trace(raw)/z - 1) < 2e-12
    if n < 5:
        return
    # Width four, two interior sites on one side and their geometric mirror.
    norm_D = np.linalg.eigvalsh(D)[-1]
    count = 0
    for i in range(n):
        for b in (-1, 1):
            V = (v[:, i, None] == 1) & (v[None, :, i-1] == b)
            H = (v[None, :, i-1] == 1) & (v[:, i-1, None] == b)
            left = [K @ (K*test) for test in (~V, V)]
            right = [(K*test) @ K for test in (~H, H)]
            def part(j, k):
                return (left[j] @ right[k])[:, shift(2)]/norm_D**2
            C, Dv, Dh, F = part(1, 1), part(1, 0), part(0, 1), part(0, 0)
            assert np.allclose(C, C.T) and np.allclose(F, F.T)
            assert np.allclose(Dv, Dh.T) and np.allclose(C+Dv+Dh+F, D@D/norm_D**2)
            tilting = C + math.sqrt(2)*Dv
            assert np.linalg.norm(tilting, 2) <= 1 + 2e-12
            # Actual trace with the unaltered complement and seam.
            T = tilting[:, shift(-2)]*norm_D**2
            tr = np.trace(T @ power(K, n-4))
            bound = np.trace(D@D)*np.trace(power(D, (n-4)//2))*max(1, math.sqrt(norm_D))
            assert tr > 0 and tr <= bound*(1+1e-10)
            count += 1
    return count


if __name__ == '__main__':
    for size in range(3, 7):
        gauge(size)
    count = sum(spin(size) or 0 for size in range(3, 9))
    print('Z2 wall checks: 4 gauge periods, 6 spin periods,', count, 'interior pairs')
