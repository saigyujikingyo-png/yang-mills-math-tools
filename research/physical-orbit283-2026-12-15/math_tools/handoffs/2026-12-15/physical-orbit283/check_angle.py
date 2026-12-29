"""Deterministic algebra and finite inequality checks. No Markov chain."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, log, pi, sqrt

import numpy as np

counts = Counter()
# Each quaternion below is represented by twice its four real coefficients.
coords = np.vstack((2*np.eye(4, dtype=np.int64), -2*np.eye(4, dtype=np.int64),
                    list(product((1, -1), repeat=4))))
index = {tuple(x): i for i, x in enumerate(coords)}
inv = np.array([index[tuple(x * [1, -1, -1, -1])] for x in coords])


def exact_mul(a, b):
    t = np.r_[a[0]*b[0] - a[1:] @ b[1:],
              a[0]*b[1:] + b[0]*a[1:] + np.cross(a[1:], b[1:])]
    assert not np.any(t % 2)
    return index[tuple(t // 2)]


table = np.array([[exact_mul(a, b) for b in coords] for a in coords])
dot4 = coords @ coords.T


def mul(a, *others):
    for b in others:
        a = table[a, b]
    return a


def conj(r, a):
    return mul(r, a, inv[r])


def square(a, upper, b, lower):
    return mul(a, upper, inv[b], inv[lower])


def gauge_match():
    r, s, t, u = np.indices((24,)*4)
    v, w, top = 9, 10, 15
    # Fix the unrotated face values i and j. The upper link of face 0 is
    # exactly the lower link of face 1, with the same rotations t and u.
    a0, a1 = 11, 21
    b0, b1 = mul(inv[v], inv[1], a0, w), mul(inv[w], inv[2], a1, top)
    assert square(a0, w, b0, v) == 1 and square(a1, top, b1, w) == 2
    v0, v1 = mul(r, v, inv[s]), mul(t, w, inv[u])
    p0 = square(mul(r, a0, inv[t]), v1, mul(s, b0, inv[u]), v0)
    p1 = square(mul(t, a1), top, mul(u, b1), v1)
    assert np.array_equal(p0, conj(r, 1)) and np.array_equal(p1, conj(t, 2))
    axes = np.full(24, -1)
    axes[[1, 2, 3, 5, 6, 7]] = np.arange(6)
    cells = (((v0*24 + v1)*6 + axes[p0])*6 + axes[p1]).ravel()
    hist = np.bincount(cells)
    assert len(hist) == 24**2 * 6**2 and np.all(hist == 16)
    counts['adjacent orbit states'] = r.size
    counts['joint cells'] = len(hist)

    positive = coords[:, 0] >= 0
    selected = np.where(positive[v0], v0, v1)
    p = F(int(positive.sum()), 24)
    p_sel = F(int(positive[selected].sum()), selected.size)
    assert p == F(5, 8) and p_sel == 1-(1-p)**2 == F(55, 64)
    # In continuous SU(2) the same postselection gives 3/4 instead of 1/2.
    assert 1-(1-F(1, 2))**2 == F(3, 4)

    # If the second end is chosen after v0 is read, every local d is zero.
    gj = conj(inv[v0], 1)
    assert np.all(mul(1, v0, inv[gj], inv[v0]) == 0)
    counts['postselected cancellations'] = r.size
    return str(p), str(p_sel)


def edge_tensors():
    i, j, v = np.indices((24,)*3)
    h = mul(i, v, inv[j], inv[v])
    twice_d = 4 - dot4[0, h]
    twice_u = 4 - coords[i, 0]*coords[j, 0]
    assert np.all(twice_d <= 2*twice_u)
    assert np.array_equal(twice_d.sum(axis=-1), 24*twice_u[..., 0])
    counts['edge averages'] = i.size
    i, j, a, b = np.indices((24,)*4)
    v = (3*i + 5*a + 9*j + b) % 24
    p = (7*a + 11*i + b + j) % 24
    new_g = mul(i, p, v, inv[j], inv[v])
    new_h = mul(a, p, v, inv[b], inv[v])
    h = mul(a, v, inv[b], inv[v])
    # Integer scales are 8 for the tensor squared distance, 2 for the chord
    # squared, 4 for the test scalar, and 2 for the local squared displacement.
    delta8 = 16 - dot4[i, a]*dot4[j, b]
    x4, y4 = dot4[i, a], dot4[j, b]
    assert np.all(32-4*abs(x4+y4) <= 2*delta8)
    theta = np.arccos(coords[:, 0]*0.5)
    for beta in (1., 9., 45., 256.):
        def Wedge(u, v):
            return (4*beta*np.sin((theta[u]-theta[v])*0.5)**2 +
                    np.log1p(beta * np.sin(theta[u])*np.sin(theta[v])))
        assert np.all(Wedge(i, j) <= 12*(Wedge(a, b)+beta*delta8/8) + 1.e-10)
        counts['edge cost comparisons'] += i.size
    chord2 = 4 - dot4[new_g, new_h]
    error4 = dot4[h, new_g]-dot4[h, new_h]-dot4[0, new_g]+dot4[0, new_h]
    d2 = 4 - dot4[0, h]
    assert np.all(4*chord2 <= 16*delta8)
    assert np.all(error4**2 <= 16*d2*delta8)
    assert np.any(error4 != 0)
    counts['C2 tests'] = i.size

    # Keep both opposite arcs. The product transforms by conjugation.
    x, y = a, b
    loop = mul(i, j)
    after = mul(inv[x], i, y, inv[y], j, x)
    assert np.array_equal(coords[after, 0], coords[loop, 0])
    vals = coords[loop, 0]
    assert vals.sum() == 0 and (vals**2).sum() == vals.size
    counts['parallel arc tests'] = i.size


def averaged_detector():
    # A finite-group analogue of an unreported auxiliary element and
    # uniform reorientation. A fixed subset tests the result, regardless of g.
    g, aux, outer = np.indices((24, 24, 24))
    h = conj(outer, mul(g, aux, inv[g], inv[aux]))
    report = np.isin(h, [1, 4, 9, 18]).sum(axis=(1, 2))
    i, j = np.indices((24, 24))
    assert np.array_equal(report[conj(i, j)], report[j])
    assert report[0] == report[4] == 0 and report.max() > 0
    counts['unreported rotations'] = h.size


def heat_trace():
    # A positive four-state transfer with a uniform diagonal and trace > 1.
    h = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                  [1, 1, -1, -1], [1, -1, -1, 1]])
    assert np.array_equal(h @ h.T, 4*np.eye(4, dtype=int))
    assert np.all((h*np.array([4, 3, 2, 2])) @ h.T > 0)
    for m in range(1, 41):
        trace = 1+F(3, 4)**m+2*F(1, 2)**m
        thermal = F(4, 3)**m
        # Rank-two projector on a single point has norm squared 2/4.
        assert F(2, 4) <= thermal*trace/4
        if m == 1:
            assert thermal/4 < F(2, 4)
        counts['exact heat bounds'] += 1


def boxes():
    for a in range(2, 34):
        for b in range(a, 2*a + 1):
            i, j = np.indices((a, b))
            f = np.cos(i + 2*j) + np.sin(0.3*i - 0.4*j) + (i + j)/(a+b)
            ext = np.pad(f, ((0, a), (0, b)), mode='symmetric')
            grad = sum((np.diff(f, axis=d)**2).sum() for d in (0, 1))
            grad2 = sum(((ext - np.roll(ext, 1, axis=d))**2).sum()
                        for d in (0, 1))
            assert abs(grad2 - 4*grad) < 1.e-9
            m, n = np.indices(ext.shape)
            den = 4*(np.sin(pi*m/(2*a))**2 + np.sin(pi*n/(2*b))**2)
            green = np.sum(1/den.ravel()[1:])/ext.size
            assert green <= 2*log(2+b)
            assert np.max((f-f.mean())**2) <= green*grad2 + 1.e-10
            counts['Neumann reflected boxes'] += 1


def costs(theta, beta):
    r, s = np.cos(theta), sqrt(beta)*np.sin(theta)
    S = (s*s).sum()
    W = U = tv = 0.
    for axis in (0, 1):
        r1, s1 = (np.roll(x, 1, axis) for x in (r, s))
        a2 = 4*np.sin((theta-np.roll(theta, 1, axis))/2)**2
        u = 2-2*r*r1
        assert np.allclose(a2+2*s*s1/beta, u, rtol=2e-12, atol=2e-12)
        U += u.sum()
        W += np.sum(beta*a2 + np.log1p(s*s1))
        tv += abs(r-r1).sum()
    D = beta*min((theta**2).sum(), ((pi-theta)**2).sum())
    p = log(2+beta)
    assert p*U <= 8*W + 1.e-9
    assert W <= beta*U + 1.e-8
    assert S*p <= 8*beta*W + 1.e-9
    assert beta*tv**2 <= 16*(S*W+W*W)/beta + 1.e-9
    assert D <= 40*(S+beta*tv**2) + 1.e-9
    return D, W


def profiles():
    ratios = [[], []]
    for L in (32, 64, 128, 512, 2048, 8192, 32768):
        for beta in (4, 8, 16, 32, 64, sqrt(L), L/2, L, 2*L):
            p = log(2+beta)
            rho = sqrt(L*p)
            branch = int(beta < rho)
            if branch:
                a, n, w = pi, ceil(sqrt(L/beta)), ceil(sqrt(beta/p))
                assert w <= n
            else:
                a, n, w = sqrt(rho/beta), ceil(sqrt(L/rho)), ceil(sqrt(L/rho))
            side = 2*(n+2*w+2)
            i, j = np.indices((side, side))
            start = side//2 - n//2
            dist = np.maximum.reduce((start-i, start-j, i-start-n+1, j-start-n+1))
            theta = a*np.clip(1-dist/w, 0, 1)
            D, W = costs(theta, beta)
            assert D >= L - 1.e-8 and 0.1 < W/rho < 400
            ratios[branch].append(W/rho)
            counts['central droplet' if branch else 'bump'] += 1
    return [(round(min(x), 4), round(max(x), 4)) for x in ratios]


if __name__ == '__main__':
    print('nonnegative real part, fixed vs selected', gauge_match())
    edge_tensors()
    averaged_detector()
    heat_trace()
    boxes()
    print('W/rho, bump and droplet', profiles())
    print(dict(counts))
