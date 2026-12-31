"""Finite algebra checks for WR1--30. No Wilson sampling or files written."""
from itertools import product
from math import log
import numpy as np

rng = np.random.default_rng(295317)
norm = np.linalg.norm
tol = 5e-11


def unit(x):
    return x / norm(x, axis=-1, keepdims=True)


def quat(*shape):
    return unit(rng.normal(size=shape + (4,)))


def inv(x):
    return x * [1, -1, -1, -1]


def mul(a, b):
    av, bv = a[..., 1:], b[..., 1:]
    return np.concatenate((a[..., :1] * b[..., :1] -
                           np.sum(av * bv, axis=-1, keepdims=True),
                           a[..., :1] * bv + b[..., :1] * av +
                           np.cross(av, bv)), axis=-1)


def gauge():
    worst = 0.
    count = 0
    for d in range(1, 10):
        n = 23
        time = quat(2*d+1, n)
        bottom, top = quat(2*d, n), quat(2*d, n)
        left, right = np.zeros_like(time), np.zeros_like(time)
        left[d, :, 0] = right[d, :, 0] = 1
        for edge, prefix in ((bottom, left), (top, right)):
            for j in range(d, 2*d):
                prefix[j+1] = mul(prefix[j], edge[j])
            for j in range(d-1, -1, -1):
                prefix[j] = mul(prefix[j+1], inv(edge[j]))
        b = mul(mul(left, time), inv(right))
        old = time[:-1] - mul(mul(bottom, time[1:]), inv(top))
        aligned = b[:-1] - b[1:]
        worst = max(worst, np.max(abs(norm(old, axis=-1) - norm(aligned, axis=-1))))
        count += old.size // 4
        for step in (1, 7):
            shift = lambda a: np.roll(a, -step, axis=1)
            v, w = quat(2*d+1, n), quat(2*d+1, n)
            v1 = mul(mul(left, v), inv(shift(left)))
            w1 = mul(mul(right, w), inv(shift(right)))
            old = time - mul(mul(v, shift(time)), inv(w))
            aligned = b - mul(mul(v1, shift(b)), inv(w1))
            worst = max(worst, np.max(abs(norm(old, axis=-1) - norm(aligned, axis=-1))))
            count += old.size // 4
    assert worst < tol
    return count, worst


def hessians():
    # Test exact Hessians including two fixed ends, two free neighbours,
    # arbitrary rotations in the tangent frame, and the Haar density.
    least = 1e100
    count = 0
    for d in range(1, 7):
        for _ in range(6):
            beta = 1e5 * d*d
            r = .01 / d
            m = 5
            n = (2*d+1)*m
            u = .8*r*unit(rng.normal(size=(n, 3)))
            w = np.sqrt(1 - np.sum(u**2, axis=1))
            b = np.column_stack((w, u))
            J = np.repeat(np.eye(4)[None, :, 1:], n, axis=0)
            J[:, 0, :] = -u / w[:, None]
            H = np.zeros((3*n, 3*n))
            sl = lambda i: slice(3*i, 3*i+3)
            Id = np.eye(3)
            for i in range(n):
                H[sl(i), sl(i)] -= (Id/w[i]**2 + 2*np.outer(u[i], u[i])/w[i]**4) / beta
            for i in range(n):
                for j in (i+m, (i//m)*m + (i+1) % m):
                    if j >= n:
                        continue
                    O = np.eye(4)
                    if j != i+m:
                        O[1:, 1:] = np.linalg.qr(rng.normal(size=(3, 3)))[0]
                        a = rng.uniform(-r, r)
                        O[:2, :] = np.array([[np.cos(a), -np.sin(a)],
                                              [np.sin(a), np.cos(a)]]) @ O[:2, :]
                    for s, t, R in ((i, j, O), (j, i, O.T)):
                        # second derivative of -b_s dot (R b_t)
                        H[sl(s), sl(s)] += (R @ b[t])[0] * (
                            Id / w[s] + np.outer(u[s], u[s])/w[s]**3)
                        H[sl(s), sl(t)] -= J[s].T @ R @ J[t]
            H = H[3*m:-3*m, 3*m:-3*m]
            assert norm(H-H.T) < tol
            least = min(least, d*d*np.linalg.eigvalsh(H)[0])
            count += 1
    assert least > 1.5
    return count, least


def components(n, edges, flags):
    labels = list(range(n))
    for edge, flag in zip(edges, flags):
        if flag:
            old = {labels[v] for v in edge}
            labels = [min(old) if z in old else z for z in labels]
    return [np.flatnonzero(np.array(labels) == j) for j in set(labels)]


def exchange():
    n = 6
    edges = [(0, 1), (1, 2, 3, 4), (2, 3), (2, 5), (1, 4), (0, 4, 5)]
    signs = np.array(list(product((-1, 1), repeat=n)))
    patterns = np.array(list(product((0, 1), repeat=len(edges))))
    residual = 0.
    cases = 0
    for _ in range(15):
        J = []
        for edge in edges:
            z = signs[:, edge]
            w = rng.normal(size=(len(edge), len(edge)))
            J.append(.13*np.sum(z*(z @ w), axis=1))
        J = np.column_stack(J)
        base = J.min(axis=0)
        h = np.expm1(J-base)
        full = np.exp(J.sum(axis=1))
        total = np.zeros_like(full)
        coeff = rng.uniform(-1, 1, n)
        A = np.tanh(signs @ coeff)
        # A has per-sign oscillations at most 2 |coeff|.
        for pat in patterns:
            dens = np.prod(np.where(pat, h, 1.), axis=1)*np.exp(base.sum())
            total += dens
            if dens.sum() > 0:
                p = dens / dens.sum()
                blocks = components(n, edges, pat)
                assert abs(p @ A) < tol
                assert p @ A**2 <= sum((2*np.abs(coeff[b]).sum())**2 for b in blocks) + tol
                for b in blocks:
                    key = np.array([sum(2**(n-1-i) for i in b)])
                    flipped = np.bitwise_xor(np.arange(len(signs)), key[0])
                    assert np.max(abs(p[flipped]-p)) < tol
                cases += 1
        residual = max(residual, np.max(abs(total/full-1)))
        # Removing a single independent hyperedge before testing reachability.
        probs = rng.uniform(.08, .84, len(edges))
        for e, edge in enumerate(edges):
            p_left = p_right = 0.
            for pat in patterns:
                wt = np.prod(np.where(pat, probs, 1-probs))
                root = next(c for c in components(n, edges, pat) if 0 in c)
                p_left += wt*bool(pat[e] and set(root).intersection(edge))
                deleted = pat.copy()
                deleted[e] = 0
                root = next(c for c in components(n, edges, deleted) if 0 in c)
                p_right += probs[e]*wt*bool(set(root).intersection(edge))
            residual = max(residual, abs(p_left-p_right))
    assert residual < tol
    return cases, residual


def arms():
    worst = 0.
    wrong = 0.
    for _ in range(500):
        # Positive finite arm kernels, with the opposite wall hidden.
        K = np.exp(rng.normal(size=(6, 9)))
        base = np.exp(rng.normal(size=2))
        ratio = np.exp(rng.normal(size=9))
        joints = [base[j] * ((K*ratio**j).T @ (K*ratio**j)) for j in (0, 1)]
        Z = np.array([p.sum() for p in joints])
        p, q = (a/a.sum() for a in joints)
        r = ratio*np.sqrt(base[1]*Z[0]/(base[0]*Z[1]))
        h = np.sqrt(p*q).sum()
        p1, q1 = p.sum(axis=1), q.sum(axis=1)
        aff = np.sqrt(p1*q1).sum()
        assert aff**2 <= h+tol
        assert p1[r >= 1].sum() + q1[r <= 1].sum() <= 2*np.sqrt(h)+tol
        assert max((p1 @ np.sqrt(r))**2, (q1 @ (1/np.sqrt(r)))**2) <= h+tol
        worst = max(worst, np.max(abs(p*np.outer(r, r)-q)))
        wrong = max(wrong, np.max(abs(p*np.outer(ratio, ratio)-q)))
    assert worst < tol and wrong > .05
    return 500, worst, wrong


def mass():
    worst = 0.
    for q in range(120):
        n = 7+q % 19
        theta = np.abs(rng.normal(size=(n, n+2)))**(1+(q%5)/3)
        a = np.pad(theta, ((0, n), (0, n+2)), mode='symmetric')
        z = np.fft.fft2(a) / a.size
        energy = sum(np.sum(np.diff(theta, axis=j)**2) for j in (0, 1))
        lap = sum((2-2*np.cos(2*np.pi*np.fft.fftfreq(dim))).reshape(
            (-1, 1) if j == 0 else (1, -1)) for j, dim in enumerate(a.shape))
        worst = max(worst, abs(np.sum(lap*abs(z)**2)*a.size/(4*energy)-1))
        t = np.sum(theta**2)/energy
        radius = max(1, n/np.sqrt(t))
        f = [np.abs(np.fft.fftfreq(dim))*dim for dim in a.shape]
        r = np.maximum(f[0][:, None], f[1][None, :])
        masks = [r < radius, (r >= radius) & (r <= 2*radius), r > 2*radius]
        pieces = [np.fft.ifft2(z*mask*a.size).real for mask in masks]
        worst = max(worst, np.max(abs(sum(pieces)-a)))
        assert np.sum(pieces[-1]**2) <= (n+2)**2*energy/(2*radius)**2 + tol
    assert worst < tol
    return 120, worst



def slab():
    n = 8192
    r = .02 / rng.integers(1, 11, size=(n, 1))**2
    anchors = quat(4, n)
    anchors[3] = mul(mul(anchors[0], anchors[1]), inv(anchors[2]))
    skew = .4 * r * unit(rng.normal(size=(n, 3)))
    anchors[3] = mul(anchors[3], np.column_stack((
        np.sqrt(1-np.sum(skew**2, axis=-1)), skew)))
    u = .85*r*unit(rng.normal(size=(4, n, 3)))
    w = np.sqrt(1 - np.sum(u**2, axis=-1, keepdims=True))
    vel = rng.normal(size=u.shape)
    dot = np.sum(u*vel, axis=-1, keepdims=True)
    acc = -np.sum(vel**2, axis=-1, keepdims=True)/w - dot**2/w**3
    Q = mul(np.concatenate((w, u), axis=-1), anchors)
    dQ = mul(np.concatenate((-dot/w, vel), axis=-1), anchors)
    ddQ = mul(np.concatenate((acc, np.zeros_like(vel)), axis=-1), anchors)
    G = quat(4, n)
    X = mul(mul(G[[0, 1, 3, 0]], Q), inv(G[[1, 2, 2, 3]]))
    one = np.zeros((n, 4))
    one[:, 0] = 1
    P, dP, ddP, PX = one, np.zeros_like(one), np.zeros_like(one), one
    for j in range(4):
        v, dv, ddv, x = (a[j] if j < 2 else inv(a[j]) for a in (Q, dQ, ddQ, X))
        ddP = mul(ddP, v) + 2*mul(dP, dv) + mul(P, ddv)
        dP = mul(dP, v) + mul(P, dv)
        P, PX = mul(P, v), mul(PX, x)
    assert np.all(norm(P-one, axis=1) <= 5*r[:, 0])
    rem = np.sum((P-one)*ddP, axis=-1)
    ratio = abs(rem) / (r[:, 0]*np.sum(vel**2, axis=(0, 2)))
    worst = max(np.max(abs(ddP[:, 0]+np.sum(dP**2, axis=-1)+rem)),
                np.max(abs(PX-mul(mul(G[0], P), inv(G[0])))))
    assert worst < tol and ratio.max() < 30
    return n, worst, ratio.max()


if __name__ == '__main__':
    for check in (mass, gauge, hessians, exchange, arms, slab):
        print(check.__name__, *check())
