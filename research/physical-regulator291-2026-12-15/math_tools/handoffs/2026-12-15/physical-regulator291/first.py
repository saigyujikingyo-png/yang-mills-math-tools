"""Finite identities for Regulator.md and Stretch.md. No Wilson simulation."""
from collections import Counter, deque
from itertools import product, combinations
from pathlib import Path
import re

import numpy as np

RNG = np.random.default_rng(2911229)
AXES = range(4)
UNIT = np.eye(4)
ONE = UNIT[0]


def shift(x, j, d):
    return x[:j] + (x[j] + d,) + x[j + 1:]


def edges(b):
    for x in product(range(2*b+1), repeat=4):
        for j in AXES:
            if x[j] < 2*b:
                yield x, j


def build(b):
    # Subdivide retained tree edges before attaching the new points.
    s = 1 << (2*b).bit_length()
    old = set()
    while s > 1:
        h = s // 2
        now = set(old)
        covered = set()
        for x, j in old:
            m = shift(x, j, h)
            covered.add(m)
            now.add((m, j))
        for x in product(range(0, 2*b+1, h), repeat=4):
            odds = [j for j in AXES if x[j] % s]
            if not odds:
                continue
            k = odds[0]
            if x in covered:
                assert odds == [k]
            else:
                now.add((shift(x, k, -h), k))
        assert len(now) == (2*b//h+1)**4 - 1
        old, s = now, h
    return old


def h_edge(x, j):
    # The first dyadic scale where x and x+e_j round down together.
    return 2*((x[j]+1) & -(x[j]+1))


def check_trees():
    for b in (1, 2, 3, 4, 6, 8):
        tree = build(b)
        # Every lower-round path appears literally, including old midpoints.
        n = 0
        for x in product(range(2*b+1), repeat=4):
            y = x
            h = 1
            while h <= 2*b:
                for i in AXES:
                    if y[i] & h:
                        for _ in range(h):
                            y = shift(y, i, -1)
                            assert (y, i) in tree
                            n += 1
                assert y == tuple(t // (2*h) * (2*h) for t in x)
                h *= 2
            assert y == (0,)*4
        count = Counter(h_edge(x, j) for x, j in edges(b))
        expected = 4*2*b*(2*b+1)**3
        total = sum(m*s*s for s, m in count.items())
        for k in range((2*b).bit_length() + 1):
            s = 1 << k
            assert sum(m for t, m in count.items() if t>s) == 4*(2*b//s)*(2*b+1)**3
        # For one axis sum_k 4*4^k*(2b/2^k) <= 32*b^2. There are
        # 4*(2b+1)^3 <= 108*b^3 parallel coordinate lines in total.
        assert sum(count.values()) == expected and total <= 3456*b**5
        print(f"S2 b={b} tree={len(tree)} chords={expected-len(tree)} "
              f"downward_checks={n} sum(h^2)={total}")


def finite_box_gram():
    b = 1
    tree = build(b)
    all_edges = list(edges(b))
    idx = {e: i for i, e in enumerate(all_edges)}
    chords = [e for e in all_edges if e not in tree]
    graph = {}
    for x, j in tree:
        y = shift(x, j, 1)
        graph.setdefault(x, []).append((y, idx[x, j], 1))
        graph.setdefault(y, []).append((x, idx[x, j], -1))
    root = (b,)*4
    paths = {root: np.zeros(len(idx), dtype=int)}
    todo = deque([root])
    while todo:
        x = todo.popleft()
        for y, i, sign in graph[x]:
            if y not in paths:
                paths[y] = paths[x].copy()
                paths[y][i] += sign
                todo.append(y)
    assert len(paths) == (2*b+1)**4
    jmat = np.zeros((len(idx), len(chords)), dtype=int)
    for k, (x, j) in enumerate(chords):
        jmat[:, k] = paths[x] - paths[shift(x, j, 1)]
        jmat[idx[x, j], k] += 1
    np.testing.assert_array_equal(jmat[[idx[e] for e in chords]], np.eye(len(chords)))
    curl = []
    for x in paths:
        for a, c in combinations(AXES, 2):
            if x[a] < 2*b and x[c] < 2*b:
                f = np.zeros(len(idx), dtype=int)
                f[idx[x, a]] = f[idx[shift(x, a, 1), c]] = 1
                f[idx[x, c]] = f[idx[shift(x, c, 1), a]] = -1
                curl.append(f)
    d = np.asarray(curl)
    sigma = np.linalg.pinv(d.T, rcond=1e-11) @ jmat
    err = np.max(np.abs(d.T @ sigma-jmat))
    assert err < 1e-12
    # Zero-mode removed finite torus Green kernel, only a numerical analogue.
    n = 12
    freq = 2 - 2*np.cos(2*np.pi*np.arange(n)/n)
    denom = sum(np.meshgrid(*([freq]*4), indexing="ij", sparse=True))
    denom[(0,)*4] = np.inf
    table = np.fft.ifftn(1/denom).real
    loc = np.array([x for x, _ in all_edges])
    dirs = np.array([i for _, i in all_edges])
    coord = loc[:, None, :] - loc[None, :, :]
    green = table[tuple(np.moveaxis(coord, -1, 0))] * (dirs[:, None] == dirs)
    gram = jmat.T @ green @ jmat
    lam, vec = np.linalg.eigh(gram)
    assert lam[0] >= 1/16 - 1e-12
    invroot = (vec / np.sqrt(lam)) @ vec.T
    mid = invroot @ jmat.T @ green
    projected = np.linalg.eigvalsh(green - mid.T @ mid)[0]
    assert projected >= -1e-12
    fill = np.linalg.norm(sigma @ invroot, 2)**2
    assert 1-1e-8 < fill < 10
    # Weighted LSI uses a pullback by M^(1/2) on scores.
    res = RNG.normal(size=len(chords))
    np.testing.assert_allclose(np.dot(invroot @ res, invroot @ res),
                               res @ np.linalg.solve(gram, res), atol=1e-10)
    print(f"G2-G3 k={len(chords)} finite_lambda_min={lam[0]:.9f} "
          f"fill_ratio={fill:.9f} fill_residual={err:.2e} "
          f"projection_min={projected:.2e}")


def skew_trace():
    # Nontrivial point-gauge surrogate. All signs checked on integers.
    t = np.array([[8, 1, 2, 1], [1, 8, 1, 2], [2, 1, 7, 1], [1, 2, 1, 7]],
                 dtype=object)
    swap = np.eye(4, dtype=object)[[1, 0, 3, 2]].astype(int).astype(object)
    p2 = np.eye(4, dtype=int).astype(object) + swap
    assert np.array_equal(p2@p2, 2*p2) and np.array_equal(t@p2, p2@t)
    assert np.linalg.eigvalsh(t.astype(float))[0] > 0
    vals = []
    test_count = 0
    for n in (7, 10, 13):
        powers = [np.linalg.matrix_power(t, s) for s in range(n+1)]
        for _ in range(12):
            h = RNG.integers(-3, 4, (4, 4)).astype(object)
            h = h - h.T
            k = t*h
            diagonal = np.trace((t*h*h)@p2@powers[n-1])
            seq = [int(np.trace(k@powers[j-1]@k@p2@powers[n-j-1]))
                   for j in range(1, n)]
            assert max(seq) <= 0
            for m in range(1, n):
                value = m*diagonal + 2*sum((m-j)*seq[j-1] for j in range(1, m))
                assert 0 <= value <= m*diagonal
                test_count += 1
            vals.extend(seq)
    # Alternating the signs of h shows why variable weights need summation by parts.
    print(f"G4 exact_prefixes={test_count} cross_terms={len(vals)} "
          f"largest_cross={max(vals)} reversed_weight_positive={-min(vals)}")


def multiply(a, b):
    a, b = np.broadcast_arrays(a, b)
    scalar = a[..., :1]*b[..., :1] - (a[..., 1:]*b[..., 1:]).sum(-1, keepdims=True)
    vec = a[..., :1]*b[..., 1:] + b[..., :1]*a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((scalar, vec), axis=-1)


def prod(*args):
    out = ONE
    for item in args:
        out = multiply(out, item)
    return out


def inv(a):
    return a * np.array([1, -1, -1, -1])


def rot(q, e):
    return prod(q, e, inv(q))


def expdir(t, a):
    t = np.asarray(t)[..., None]
    return np.cos(t)*ONE + np.sin(t)*a


def loop(w):
    return prod(w[..., 0, :], w[..., 1, :], inv(w[..., 2, :]), inv(w[..., 3, :]))


def unit(shape):
    v = RNG.normal(size=shape+(4,))
    return v/np.linalg.norm(v, axis=-1, keepdims=True)


def plaquette_derivative():
    w = unit((192, 4))
    u = RNG.normal(size=(len(w), 4))
    total = u[:, 0] + u[:, 1] - u[:, 2] - u[:, 3]
    f = loop(w)[:, 1:]
    worst = 0.
    for color in UNIT[1:]:
        def action(t):
            return 1 - loop(multiply(expdir(t*u, color), w))[:, 0]
        h = 2e-6
        actual = (action(h)-action(-h))/(2*h)
        direction = total[:, None]*color
        direction += u[:, 1:2]*(rot(w[:, 0], color)-color)
        direction -= u[:, 2:3]*(rot(w[:, 3], color)-color)
        predicted = np.sum(f*direction[:, 1:], axis=1)
        worst = max(worst, np.max(abs(actual-predicted)))
    assert worst < 2e-9
    print(f"S7 derivatives={3*len(w)} max_residual={worst:.2e}")


def torque():
    # Haar orbit integration for the Wilson one-face action. The common
    # angular shift is tested pointwise and the signed second-variation
    # identity is tested by periodic spectral quadrature.
    n = 512
    beta = 6.5
    theta = 2*np.pi*np.arange(n)/n
    wave = np.fft.fftfreq(n)*n
    error = shift_error = 0.
    for _ in range(20):
        color = UNIT[1+RNG.integers(0, 3)]
        w = unit((4,))
        b = RNG.integers(-3, 4, 4)
        def action(speed):
            return 1-loop(rot(expdir(theta[:, None]*speed, color), w))[:, 0]
        s = action(b)
        shift_error = max(shift_error, np.max(abs(action(b-b[0])-s)))
        spec = np.fft.fft(s)
        first = np.fft.ifft(1j*wave*spec).real
        second = np.fft.ifft(-wave**2*spec).real
        prob = np.exp(-beta*s)
        prob /= prob.sum()
        error = max(error, abs(prob @ (beta*first**2-second)))
    assert error < 3e-10 and shift_error < 3e-13
    print(f"S14 orbits=20 IBP_residual={error:.2e} same_color_shift={shift_error:.2e}")


def expvec(v):
    t = np.linalg.norm(v)
    return np.r_[np.cos(t), np.sinc(t/np.pi)*v]


def logvec(w):
    return w[1:]*np.arctan2(np.linalg.norm(w[1:]), w[0])/np.linalg.norm(w[1:])


def exp_diff(z):
    # Left multiplication tangent of exp(z+epsilon u) exp(-z).
    r = np.linalg.norm(z)
    s = np.sinc(r/np.pi)
    cross = np.cross(z, np.eye(3)).T
    return (s*np.cos(r)*np.eye(3) + (1-s*np.cos(r))*np.outer(z, z)/r**2
            + s*s*cross)


def chart_divergence():
    h = 3e-7
    worst = 0.
    for r in (.001, .3, .91, 1.7, 2.7, np.pi-.045):
        for _ in range(5):
            z = RNG.normal(size=3)
            z *= r / np.linalg.norm(z)
            w = expvec(z)
            div = np.zeros(3)
            for j, color in enumerate(UNIT[1:]):
                def row(t):
                    return exp_diff(logvec(prod(expdir(t, color), w)))[j]
                div += (row(h)-row(-h))/(2*h)
            rhs = 2*(1/np.tan(r)-1/r)*z/r
            worst = max(worst, np.max(abs(div-rhs))/(1+np.linalg.norm(rhs)))
    assert worst < 1e-7
    print(f"G14 chart_points=30 relative_divergence_residual={worst:.2e}")


def gram_noise():
    """Integrate the Gaussian noise analytically on a finite state table."""
    v = unit((5, 2))
    states = np.concatenate((v, v[:, ::-1]))
    count = len(states)
    perm = np.roll(np.eye(count), count//2, axis=0)
    projection = (np.eye(count)+perm)/2
    weight = np.tile(RNG.uniform(.5, 1., count//2), 2)
    x, y = states[:, None], states[None, :]
    coeff = np.array([.8, -1.1])
    noise = np.empty((count, 2, 4, 3))
    for edge in (0, 1):
        for a, basis in enumerate(UNIT):
            noise[:, edge, a] = coeff[edge]*rot(
                states[:, 1-edge], prod(basis, inv(states[:, edge])))[:, 1:]
    gaps = []
    for beta in (.15, .5, 1.2, 3.):
        t = weight[:, None]*weight[None, :]*np.exp(-beta*((x-y)**2).sum(axis=(2, 3))/2)
        np.testing.assert_allclose(projection @ t, t @ projection, atol=1e-13)
        assert np.linalg.eigvalsh(t)[0] > 0
        rem = projection @ np.linalg.matrix_power(t, 5)
        prob = t*rem.T
        prob /= prob.sum()
        d = np.sqrt(beta)*prod(y, inv(x))
        fx = (coeff[None, None, :, None]*rot(x[:, :, ::-1], d)).sum(axis=2)[..., 1:]
        fy = (coeff[None, None, :, None]*rot(y[:, :, ::-1], d)).sum(axis=2)[..., 1:]
        h = (fx+fy)/2
        np.testing.assert_allclose(h + h.transpose(1, 0, 2), 0., atol=1e-13)
        baseline = np.sum(prob*(4*h*h).sum(axis=2))
        minus = np.sum(prob*(((fx+fy)**2).sum(axis=2) +
                             ((noise[:, None]-noise[None, :])**2).sum(axis=(2, 3, 4))))
        plus = np.sum(prob*(((fx-fy)**2).sum(axis=2) +
                            ((noise[:, None]+noise[None, :])**2).sum(axis=(2, 3, 4))))
        assert baseline <= minus + 1e-12 and minus <= plus + 1e-12
        gaps.append(plus-minus)
    print(f"G5 projected_Gram_noise={len(gaps)} min_gap={min(gaps):.7f}")


def links():
    files = list(Path(__file__).resolve().parent.glob("*.md"))
    for doc in files:
        for target in re.findall(r"\]\(([^)]+\.md)\)", doc.read_text()):
            assert (doc.parent/target).is_file(), (doc.name, target)


if __name__ == "__main__":
    assert __debug__
    check_trees()
    finite_box_gram()
    skew_trace()
    plaquette_derivative()
    torque()
    chart_divergence()
    gram_noise()
    links()
