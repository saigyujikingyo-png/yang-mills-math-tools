"""Exact finite arithmetic and independent nonabelian checks for flux gluing."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import expm1, factorial, log, log1p

import numpy as np


PLANES = ((0, 1), (0, 2), (0, 3), (2, 3), (1, 3), (1, 2))


def pfaffian(b):
    return ((b & (b >> 3) & 7).bit_count()) % 2


def exp_minus_bounds(x, terms=12):
    assert 0 <= x <= 1 and terms % 2 == 0
    upper = sum((-x)**i/factorial(i) for i in range(terms+1))
    return upper-x**(terms+1)/factorial(terms+1), upper


def next_purity(p):
    for _ in range(3):
        p = p*p-(1-p)**2/2
    return 1-(1/p-1)**2/2


def arithmetic():
    lower, upper = Q(977038482, 10**9), Q(977038484, 10**9)
    assert next_purity(lower) < lower and next_purity(upper) > upper
    p0lo, _ = exp_minus_bounds(Q(1, 50))
    _, next_hi = exp_minus_bounds(42*Q(1, 50)**2)
    assert next_purity(p0lo) > next_hi
    for perm in permutations(range(4)):
        moved = [PLANES.index(tuple(sorted((perm[a], perm[b])))) for a, b in PLANES]
        for old in range(64):
            new = sum(((old >> i) & 1) << j for i, j in enumerate(moved))
            assert pfaffian(old) == pfaffian(new)
    assert sum(pfaffian(b) for b in range(64)) == 28
    # A seed on the genuine continuous SU(2) group, using the Haar marginal bound.
    eps = expm1(12*768*.001**2/8)
    seed = 2*log1p(4.5*eps)
    assert seed < .010348
    print(f"Exact threshold bracket {float(lower):.9f} < p* < {float(upper):.9f}")
    print(f"SU(2) n0=2 beta=.001: S <= {seed:.10f}; lattice gap >= {-log(42*seed)/2:.8f}")


def surface_moment(h):
    """Integrate each Haar link by Schur orthogonality, counting all corner identifications."""
    parent = list(range(4*h*h))
    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    edge_terms = {}
    for x, y in product(range(h), repeat=2):
        xy = 4*(x*h+y)
        # With common orientation, store indices at the positive edge start and end.
        terms = [((x, y, 0), (xy, xy+1)), (((x+1)%h, y, 1), (xy+1, xy+2)),
                 ((x, (y+1)%h, 0), (xy+3, xy+2)), ((x, y, 1), (xy, xy+3))]
        for edge, term in terms:
            edge_terms.setdefault(edge, []).append(term)
    for pair in edge_terms.values():
        assert len(pair) == 2
        for a, b in zip(*pair):
            parent[root(a)] = root(b)
    classes = len({root(i) for i in range(4*h*h)})
    return Q(2)**(classes-len(edge_terms)-h*h)


def su2_rectangles():
    """Compare six displaced cocycles and all choices of time on continuous SU(2) fields."""
    def mul(a, b):
        scalar = a[..., 0]*b[..., 0]-(a[..., 1:]*b[..., 1:]).sum(axis=-1)
        vec = a[..., :1]*b[..., 1:]+b[..., :1]*a[..., 1:]+np.cross(a[..., 1:], b[..., 1:])
        return np.concatenate((scalar[..., None], vec), axis=-1)
    def inverse(a):
        return a*np.array([1., -1., -1., -1.])
    bits = np.array([[(b >> j)&1 for j in range(6)] for b in range(64)])
    def wilson(field, displaced=-1):
        sheets = []
        bulk = 0.
        for j, (u, v) in enumerate(PLANES):
            x, y = field[..., u, :], field[..., v, :]
            value = mul(mul(mul(x, np.roll(y, -1, axis=u)), inverse(np.roll(x, -1, axis=v))), inverse(y))[..., 0]
            mask = [slice(None)]*4
            mask[u], mask[v] = (0 if j == displaced else -1), -1
            sheets.append(value[tuple(mask)].sum())
            bulk += value.sum()
        return bulk-2*bits@np.asarray(sheets)
    shape = (3, 2, 4, 2)
    rng = np.random.default_rng(91103)
    field = rng.normal(size=(*shape, 4, 4))
    field /= np.linalg.norm(field, axis=-1, keepdims=True)
    original = wilson(field)
    errors = []
    for j, (u, v) in enumerate(PLANES):
        newer = field.copy()
        slab = [slice(None)]*4
        slab[u], slab[v] = 0, -1
        newer[(*slab, v, slice(None))] *= -1
        select = bits[:, j] == 1
        errors.append(np.max(abs(wilson(newer, j)[select]-original[select])))
    for perm in permutations(range(4)):
        p = list(perm)
        rotated = field.transpose(*p, 4, 5)[..., p, :]
        moved = [PLANES.index(tuple(sorted((p[a], p[b])))) for a, b in PLANES]
        new_masks = (bits[:, moved] @ (1 << np.arange(6))).astype(int)
        errors.append(np.max(abs(wilson(rotated)[new_masks]-original)))
    assert max(errors) < 2e-12
    print(f"Continuous SU(2) (3,2,4,2): 64 twists, 24 axis permutations, 6 moved sheets; maximum action error {max(errors):.3g}")


def quaternion_group():
    # Elements are sign times one of 1,i,j,k. The defining two-dimensional irrep has
    # normalized real trace ±1 at ±1 and zero at the other six elements.
    basis = np.eye(4, dtype=int)
    values = np.vstack((basis, -basis))
    index = {tuple(q): i for i, q in enumerate(values)}
    multiply = np.zeros((8, 8), dtype=int)
    for i, a in enumerate(values):
        for j, b in enumerate(values):
            v = a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:], b[1:])
            multiply[i,j] = index[(a[0]*b[0]-a[1:] @ b[1:], *v)]
    invert = np.argmin(np.where(multiply == 0, 0, 1), axis=1)
    return multiply, invert, values[:, 0]


def q8_check(beta=.31):
    mult, inv, tr = quaternion_group()
    def comm(a, b):
        return tr[mult[mult[mult[a, b], inv[a]], inv[b]]]
    signs = np.array([[1-2*((code >> i) & 1) for i in range(6)] for code in range(64)])
    # Direct four-dimensional single-site integral; all six faces are genuine commutators.
    links = np.array(list(product(range(8), repeat=4))).T
    plaquettes = np.array([comm(links[i], links[j]) for i, j in PLANES])
    direct = np.exp(beta*signs @ plaquettes).mean(axis=1)
    x = np.array(list(product(range(8), repeat=3)))
    def index(y):
        return 64*y[:, 0]+8*y[:, 1]+y[:, 2]
    one = np.exp(beta*tr[mult[:, inv]])/8
    d = np.kron(one, np.kron(one, one))
    dg = sum(d[:, index(mult[mult[g,x], inv[g]])] for g in range(8))/8
    magnetic = np.array([comm(x[:, j-1], x[:, k-1]) for j, k in PLANES[3:]])
    twists = [index(np.bitwise_xor(x, [4*((k >> j)&1) for j in range(3)])) for k in range(8)]
    z1, z2 = np.zeros(64), np.zeros(64)
    for m in range(8):
        weight = np.exp(.5*beta*signs[8*m, 3:] @ magnetic)
        transfer = weight[:, None]*dg*weight[None, :]
        for k, perm in enumerate(twists):
            z1[8*m+k] = np.trace(transfer[perm])
            z2[8*m+k] = np.sum(transfer*transfer[perm])
    assert np.allclose(z1, direct, atol=5e-13, rtol=0)
    signed = np.array([(-1)**pfaffian(b) for b in range(64)])
    characters = np.array([[(-1)**((m&k).bit_count()) for k in range(8)] for m in range(8)])
    for trace in (z1, z2):
        projected = trace.reshape(8, 8) @ characters.T/8
        assert projected.min() > -1e-14
        assert np.isclose(np.trace(projected), signed @ trace/8)
        assert np.all(trace <= trace[0]+1e-13)
        eta, f = signed @ trace/trace.sum(), trace[0]/trace.sum()
        assert min(eta, f) >= 1/64
    pf_p = (signed @ z2/8)/(signed @ z1/8)**2
    p = z2[0]/z1[0]**2
    e1, e2 = signed @ z1/z1.sum(), signed @ z2/z2.sum()
    f1, f2 = z1[0]/z1.sum(), z2[0]/z2.sum()
    assert abs(8*p*e2*f1**2/(e1**2*f2)-pf_p) < 1e-13
    print(f"Q8 Wilson: 4096 direct fields, eight Gauss averages, 64 twists, maximum one-step error {max(abs(z1-direct)):.3g}")
    print(f"Q8 Wilson beta={beta}: p_per={p:.9f}, p_locked={pf_p:.9f}, signs {e1:.8f}, {e2:.8f}")


if __name__ == "__main__":
    arithmetic()
    su2_rectangles()
    for width in (2, 3, 4):
        assert surface_moment(width) == Q(1, 4)**(width*width)
    print(f"SU(2) 2x2 wrapped plane Haar moment {surface_moment(2)}; log eigenvalue term per magnetic bit {4*surface_moment(2)} beta^4")
    q8_check()
