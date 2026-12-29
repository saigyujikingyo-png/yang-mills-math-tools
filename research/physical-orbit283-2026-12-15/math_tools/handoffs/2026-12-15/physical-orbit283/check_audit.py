"""Finite algebra for Q1--Q13. No Wilson samples or file I/O."""
from collections import Counter
from itertools import product

import numpy as np


rng = np.random.default_rng(82383)
count = Counter()


def unit(*shape):
    a = rng.normal(size=shape)
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def qmul(x, y):
    a, b = x[..., :1], y[..., :1]
    s, t = x[..., 1:], y[..., 1:]
    return np.concatenate((a*b - (s*t).sum(axis=-1, keepdims=True),
                           a*t + b*s + np.cross(s, t)), axis=-1)


def inv(x):
    return x * np.array((1, -1, -1, -1))


def together(x, *args):
    for arg in args:
        x = qmul(x, arg)
    return x


def sq(x):
    return (x*x).sum(axis=-1)


def normalized(indicator):
    return indicator / np.maximum(indicator.sum(axis=-1, keepdims=True), 1)**0.5


def transfer():
    for dim in (3, 6, 10):
        for n in (2, 3, 5, 12):
            for _ in range(12):
                root = rng.random((dim, dim))
                R = root @ root.T
                R /= np.linalg.eigvalsh(R)[-1]
                power = np.linalg.matrix_power
                Z = np.trace(power(R, n))
                mass = R * power(R, n-1).T / Z
                assert abs(mass.sum()-1) < 3.e-14
                m = 13
                fields = rng.uniform(size=(dim, m))
                level = 0.63
                E = fields >= level
                F = normalized(fields >= 0.78)
                G = normalized(E)
                direct = (mass * (F @ G.T)).sum()
                B = R * (F @ G.T)
                assert abs(direct - np.trace(B @ power(R, n-1))/Z) < 3.e-14
                block = np.array([R * np.outer(e, e) for e in E.T])
                probs = np.trace(power(block, n), axis1=1, axis2=2) / Z
                b_schatten = np.linalg.svd(B, compute_uv=False)
                mid = (np.sum(b_schatten**n)/Z)**(1/n)
                assert direct <= mid + 1.e-13
                assert mid <= probs.sum()**(1/n) + 1.e-13
                assert probs.sum()**(1/n) <= (m*probs.max())**(1/n)+1.e-13
                count['Q3 transfer bounds'] += 1
                if n == 3:
                    full = np.zeros(m)
                    for a, b, c in product(range(dim), repeat=3):
                        p = R[a, b] * R[b, c] * R[c, a] / Z
                        full += p * (E[a] & E[b] & E[c])
                        count['Q3 direct paths'] += 1
                    assert np.allclose(full, probs, atol=3.e-14, rtol=0.)
                # Q4 count-ratio truncation on an exchangeable two-wall law.
                prev = E.sum(axis=1)
                now = (fields >= 0.78).sum(axis=1)
                assert mass[now[None, :] <= now[:, None]].sum() >= .5-1.e-14
                common = (fields >= 0.78).astype(float) @ E.T
                valid = ((now[:, None] >= now[None, :]) &
                         (prev[None, :] <= 2*now[None, :]))
                assert np.all((common / np.maximum(now[:, None], 1))[valid] <=
                              2**0.5*(F @ G.T)[valid]+1.e-14)


def skt6():
    # Q_8 as integer unit quaternions. The pivot is unchanged. A single
    # shared upper gauge at each site randomizes the two-key input jointly.
    group = np.vstack((np.eye(4, dtype=int), -np.eye(4, dtype=int)))
    idx = {tuple(x): i for i, x in enumerate(group)}
    mul = np.array([[idx[tuple(qmul(a, b))] for b in group] for a in group])
    inverse = np.array([idx[tuple(inv(a))] for a in group])
    pivot, key, s, t = np.indices((8, 8, 8, 8))
    label = pivot % 4
    g = np.array([1, 2, 3, 4])[label]
    image = mul[g, key]
    shifted = mul[pivot, inverse[s]]
    new_key = mul[key, inverse[t]]
    new_image = mul[image, inverse[t]]
    assert np.array_equal(mul[new_image, inverse[new_key]], g)
    code = 64*label + 8*shifted + new_key
    assert np.array_equal(np.bincount(code.ravel()), np.full(4*64, 16))
    assert np.all((label[:, :, 0, 0] == np.arange(8)[:, None] % 4))
    count['SKT6 input and gauge tuples'] += pivot.size


def wall():
    for k in (4, 7, 13):
        sites = np.arange(k*k).reshape(k, k)
        x = np.roll(sites, -1, axis=0)
        y = np.roll(sites, -1, axis=1)
        xy = np.roll(x, -1, axis=1)
        for _ in range(15):
            V, W = unit(2, 2, k*k, 4)
            a = unit(k*k, 4)
            def losses(z):
                return 1-together(z[0, sites], z[1, x], inv(z[0, y]), inv(z[1, sites]))[..., 0]
            lv, lw = losses(V), losses(W)
            h, J = .42, 6
            step = h/J
            grid = h + step*np.arange(1, J+1)
            hits = lv[None] >= grid[:, None, None]
            if not hits[-1].any():
                continue
            denom = hits.sum(axis=(1, 2), keepdims=True)
            wf = (hits/denom).mean(axis=0)
            B = (hits*(lw[None] < grid[:, None, None]-step)/denom).sum()/J
            t2 = np.zeros(k*k)
            for ids in (sites, x, y, xy):
                t2[ids] += wf/4
            assert abs(t2.sum()-1) < 2.e-14
            r = np.cos(np.sqrt(t2))
            tau = [2-2*r[sites]*r[d] for d in (x, y)]
            energy = sum(u.sum() for u in tau)
            paid = 0.
            for j, d in enumerate((x, y)):
                cross = together(a[sites], W[j, sites], inv(a[d]), inv(V[j, sites]))
                paid += (tau[j]*(1-cross[..., 0])).sum()
            assert paid/energy >= B*step**2/512 - 2.e-14
            count['Q1 weighted face checks'] += k*k


def sign_moments():
    side = 3
    d = side*side
    signs = np.array(list(product([-1., 1.], repeat=d)))
    signs = signs[np.prod(signs[:, :5], axis=1)>0]
    assert np.all(np.prod(signs[:, :5], axis=1) == 1)
    from itertools import combinations
    for r in range(1, 5):
        for indices in combinations(range(d), r):
            assert not np.prod(signs[:, indices], axis=1).sum()
            count['four-wise products'] += 1
    ix = np.arange(d).reshape(side, side)
    a = np.tile(np.arange(d), 2)
    b = np.concatenate([np.roll(ix, -1, axis=j).ravel() for j in (0, 1)])
    for _ in range(12):
        v = unit(2*d, 4)
        rotations = np.empty((2*d, 3, 3))
        for j in range(3):
            rotations[:, :, j] = together(v, np.eye(4)[j+1], inv(v))[:, 1:]
        axis = unit(d, 3)
        theta = rng.uniform(0., np.pi, d)
        p = unit(2*d, 4)
        r, s = np.cos(theta), np.sin(theta)
        u = 2-2*r[a]*r[b]
        gi = np.empty((len(signs), d, 4))
        gi[..., 0] = r
        gi[..., 1:] = signs[..., None] * s[:, None] * axis
        gt = together(v, gi[:, b], inv(v))
        left = gi[:, a]
        h = qmul(left, inv(gt))
        dist = sq(left-gt)
        assert np.allclose(dist.mean(axis=0), u, rtol=0., atol=2.e-14)
        z = h - np.array([1., 0., 0., 0.])
        after = together(left, p, inv(gt))
        assert np.allclose((z*after).sum(axis=-1),
                           ((np.eye(4)[0]-qmul(inv(left), gt))*p).sum(axis=-1),
                           rtol=0., atol=3.e-15)
        for score in ((z*p).sum(axis=-1), -(z*after).sum(axis=-1)):
            assert np.allclose(score.mean(axis=0), -u*p[:, 0]/2, rtol=0., atol=2.e-14)
            assert (score**2 <= 2*u+1.e-13).all()
            count['Q17 edge means'] += score.shape[1]
        for weights in (np.ones_like(u), u):
            target = np.sum((z*p).sum(axis=-1)*weights, axis=-1)
            source = np.sum((z*after).sum(axis=-1)*weights, axis=-1)
            miss = (target >= 0) | (source < 0)
            assert np.all((dist @ weights)[miss] <= 8*(weights @ (1-p[:, 0]))+1.e-12)
            count['Q7 decision pairs'] += len(signs)
        x = gi[..., 1:]/np.sqrt(u.sum())
        xn = np.linalg.norm(x[0], axis=-1)
        z0 = x*xn[None, :, None]
        def energy(y0):
            return sq(y0[:, a]-np.einsum('eij,nej->nei', rotations, y0[:, b])).sum(axis=-1)
        W2 = dist @ u / u.sum()**2
        assert np.all(energy(z0) <= 2*W2+1.e-13)
        rho = range(-12, 1)
        bands = [x*np.maximum(1-np.abs(np.log2(xn)-j), 0)[None, :, None] for j in rho]
        assert np.all(sum(energy(y0) for y0 in bands) <= 36*energy(x)+1.e-13)
        assert np.all(sum(4.**j*energy(y0) for j, y0 in zip(rho, bands)) <= 144*W2+1.e-13)
        count['Q9 weighted paths'] += len(signs)
        for radius in (1, 2, 3):
            data = []
            for y0 in bands:
                if not np.any(y0):
                    data.append(np.zeros(len(signs)))
                    continue
                # Average all offsets, including the base point. Distinct
                # offsets inside one box index distinct input signs.
                avg = np.zeros_like(y0)
                for dh, dk in product(range(radius), repeat=2):
                    y1 = y0
                    for direct, steps in ((1, dk), (0, dh)):
                        for _step in range(steps):
                            sl = slice(direct*d, direct*d+d)
                            y1 = np.einsum('eij,nej->nei', rotations[sl], y1[:, b[sl]])
                    avg += y1/radius**2
                norm2 = sq(avg).sum(axis=-1)
                S = sq(y0[0])
                assert abs(norm2.mean() - S.sum()/radius**2) < 1.e-13
                assert norm2.var() <= 8*S.max()*S.sum()/radius**2+1.e-13
                assert np.all(sq(y0-avg).sum(axis=-1) <= 2*radius**2*energy(y0)+1.e-13)
                data.append(norm2)
                count['Q10 nonempty averages'] += 1
            cv = np.cov(np.array(data), bias=True)
            i, j = np.indices(cv.shape)
            assert np.max(abs(cv[abs(i-j)>=2])) < 3.e-14


if __name__ == '__main__':
    transfer()
    skt6()
    wall()
    sign_moments()
    for name, value in count.items():
        print(name, '=', value)
