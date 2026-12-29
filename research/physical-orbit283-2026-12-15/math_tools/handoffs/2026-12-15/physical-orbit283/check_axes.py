"""Finite checks for O1--23. No production samples or external files."""
from collections import Counter
from itertools import product
from math import exp, log, pi, sqrt

import numpy as np


rng = np.random.default_rng(283)
counts = Counter()


def quaternion_mul(x, y):
    a, u = x[..., :1], x[..., 1:]
    b, v = y[..., :1], y[..., 1:]
    return np.concatenate((a*b-(u*v).sum(axis=-1, keepdims=True),
                           a*v+b*u+np.cross(u, v)), axis=-1)


def inverse(x):
    return x * [1, -1, -1, -1]


def mult(a, *args):
    for b in args:
        a = quaternion_mul(a, b)
    return a


def random_unit(*dims):
    x = rng.normal(size=dims)
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def finite_frames():
    # Integer coordinates of twice the binary tetrahedral group elements.
    x = np.vstack((2*np.eye(4, dtype=int), -2*np.eye(4, dtype=int),
                   list(product((-1, 1), repeat=4))))
    lookup = {tuple(q): i for i, q in enumerate(x)}
    raw = quaternion_mul(x[:, None], x[None])
    assert not (raw % 2).any()
    table = np.array([[lookup[tuple(t)] for t in row] for row in raw//2])
    inv = np.array([lookup[tuple(t)] for t in inverse(x)])
    antipode = np.array([lookup[tuple(-t)] for t in x])
    reps = sorted(set(np.minimum(np.arange(24), antipode)))
    assert len(reps) == 12
    code = np.array([reps.index(min(i, antipode[i])) for i in range(24)])
    lower, upper = np.indices((24, 24))
    for a, b in product(reps, repeat=2):
        upper_frame = table[upper, b]
        lower_frame = table[lower, a]
        relative = code[table[inv[lower_frame], upper_frame]]
        # Conditional on every lower rotation, the complete relative frame
        # has Haar law on the 12 rotations modulo the centre.
        assert (np.sort(relative, axis=-1) == np.repeat(np.arange(12), 2)).all()
        line_coordinate = table[table[inv[lower_frame], 1], lower_frame]
        pulled = table[table[inv[lower], 1], lower]
        assert (table[table[a, line_coordinate], inv[a]] == pulled).all()
        label = 12*code[line_coordinate] + code[upper_frame]
        # Given a projective line and the OTHER complete frame, both signs
        # occur equally. Giving the directed axis determines the sign.
        unique, label_flat = np.unique(label.ravel(), return_inverse=True)
        assert len(unique) == 3*12
        for coord in range(1, 4):
            assert np.all(np.bincount(label_flat.ravel(),
                                      weights=x[pulled, coord].ravel()) == 0)
        assert np.sum(x[pulled]**2) == 4*lower.size
        counts['frame states'] += lower.size
        counts['conditional frame cells'] += len(unique)


def geometry():
    for k in (4, 7, 16, 31, 64, 127):
        i, j = np.indices((k, k+1))
        for beta, t in product((1., 3., 50., 500.), (1e-6, 0.09, 1., pi)):
            patterns = [np.full_like(i, t, dtype=float),
                        t*((i == 1) & (j == 1)),
                        t*((i < k//2) & (j < k//2)),
                        t*((i+j) % 2), t*rng.random(i.shape),
                        t*np.maximum(0., 1-3*np.hypot(i/k-0.5, j/k-0.5)),
                        pi-t*rng.random(i.shape)]
            for theta in patterns:
                r, b = np.cos(theta), np.sin(theta)
                U = U2 = J = W = TV = 0.
                for ax in (0, 1):
                    r1, b1 = np.roll(r, 1, axis=ax), np.roll(b, 1, axis=ax)
                    dr2, db2 = (r-r1)**2, (b-b1)**2
                    u = dr2+b*b+b1*b1
                    U += u.sum()
                    U2 += (u*u).sum()
                    J += (dr2+db2).sum()
                    TV += np.abs(r-r1).sum()
                    W += beta*(dr2+db2).sum()+np.minimum(1, beta*u).sum()
                V = beta*U
                D = beta*min((theta**2).sum(), ((pi-theta)**2).sum())
                assert U2 <= 48*(U*J+U*U/k**2)+1e-22
                assert V*V <= W*(V+beta*beta*U2)*(1+1e-11)+1e-20
                assert beta*TV*TV <= 8*(V*W+W*W)/beta+1e-20
                assert D <= 40*(V+beta*TV*TV)+1e-20
                counts['angle geometries'] += 1


def log_average_exp(arr):
    maximum = np.max(arr, axis=-1)
    return maximum + np.log(np.exp(arr-maximum[..., None]).mean(axis=-1))


def sign_edge():
    t0 = 1.e-4
    lam = t0/2048.
    assert (1+16*2**1.5*lam)*(1+exp(-t0/4))/2 < 1
    for beta in (1.e4, 1.e5, 1.e7, 1.e9):
        m = 3200
        theta = np.exp(rng.uniform(-13, log(pi), (m, 2)))
        theta[::5, 1] = theta[::5, 0]
        theta[::7, 1] = pi - theta[::7, 0]
        theta[::11] = 0
        axis = random_unit(m, 2, 3)
        axis[::3, 1] = axis[::3, 0]
        v = random_unit(m, 4)
        v[::3] = [1, 0, 0, 0]
        p = random_unit(m, 4)
        p[::2] = random_unit(len(p[::2]), 4)*[0., 1., 1., 1.]
        p[::2, 0] = 1.
        p[::2, 1:] *= 1./sqrt(beta)
        p /= np.linalg.norm(p, axis=-1, keepdims=True)
        p[::23] = -p[::23]
        r, b = np.cos(theta), np.sin(theta)
        a2 = (r[:, 0]-r[:, 1])**2+(b[:, 0]-b[:, 1])**2
        u = a2+2*b[:, 0]*b[:, 1]
        loss = 1-p[:, 0]
        w = beta*loss
        T = lam*beta*u
        small = T <= t0
        large = ~small
        ds, src, dst = [], [], []
        for s, t in product((-1., 1.), repeat=2):
            gi = np.column_stack((r[:, 0], s*b[:, :1]*axis[:, 0]))
            gj = np.column_stack((r[:, 1], t*b[:, 1:]*axis[:, 1]))
            gt = mult(v, gj, inverse(v))
            h = mult(gi, inverse(gt))
            v0 = h-[1, 0, 0, 0]
            delta = np.sum(v0**2, axis=-1)
            p_new = mult(gi, p, inverse(gt))
            y0 = np.sum(v0*p, axis=-1)
            y1 = -np.sum(v0*p_new, axis=-1)
            v1 = mult(inverse(gi), gt)-[1, 0, 0, 0]
            assert np.allclose(y1, np.sum(v1*p, axis=-1), atol=4.e-15, rtol=0.)
            assert np.all((a2 <= delta+1.e-14) & (delta <= 2*u+1.e-14))
            for y in (y0, y1):
                assert np.all(abs(y+delta*p[:, 0]/2)
                              <= np.sqrt(2*delta*loss)+5.e-14)
            ds.append(delta)
            src.append(y0)
            dst.append(y1)
        assert np.allclose(np.mean(ds, axis=0), u, atol=1.e-14, rtol=0.)
        for yy in (src, dst):
            assert np.allclose(np.mean(yy, axis=0), -u*p[:, 0]/2,
                               atol=5.e-15, rtol=0.)
            actual = log_average_exp(lam*beta*np.array(yy).T)
            coeff = 50*(t0+lam+1./beta)
            cap = np.empty(m)
            cap[small] = np.logaddexp(np.log1p(-T[small]/2),
                                     np.log(np.maximum(1.e-299, coeff*T[small]))
                                     + w[small]/8)
            cap[large] = (4*lam*w[large]-lam*beta*a2[large]/8+
                          np.log((1+np.exp(-T[large]/4))/2))
            assert np.all(actual <= cap+5.e-12)
            counts['sign inequalities'] += 4*m
        assert np.all((1-T[small]/2)**2 + 2**1.5*3*coeff*T[small]
                      <= 1-T[small]/2+1.e-15)
        counts['small edge envelopes'] += int(small.sum())
        counts['large edge envelopes'] += int(large.sum())


def kernel_bridge():
    for size in (2, 3, 5, 9):
        for _ in range(8):
            gram = rng.random((size, size))
            gram = gram @ gram.T + np.diag(rng.uniform(0, 2., size))
            gram /= np.linalg.eigvalsh(gram)[-1]
            for d, u, b, w in ((1, 1, 1, 1), (2, 1, 4, 3), (4, 2, 1, 2)):
                mat = lambda j: np.linalg.matrix_power(gram, j)
                Z = lambda j: np.trace(mat(j))
                n = d+u+b+w
                B = sqrt(Z(2*d)*Z(2*u)*Z(2*w))/Z(n)
                assert B >= 1-1.e-12
                F = rng.exponential(1., (13, size, size))
                F *= rng.random(F.shape) < 0.2
                A = F*mat(d)
                v = np.max(np.sum(F**2 * mat(d)**2, axis=(1, 2))/Z(2*d))
                # For each outer endpoint pair choose the best entire test.
                value = np.sum(np.max(mat(w)@A@mat(u), axis=0)*mat(b).T)/Z(n)
                assert value <= B*sqrt(v)+1.e-12
                values = np.sum((mat(w)@A@mat(u))*mat(b).T,
                                axis=(1, 2))/Z(n)
                assert value+1.e-12 >= values.max()
                counts['heat bridge layouts'] += 1
                counts['heat bridge tests'] += F.shape[0]

    # Conditional selector information on a non-product finite law.
    for _ in range(100):
        mat = rng.dirichlet(np.ones(16), size=8)
        prior = rng.dirichlet(np.ones(8))
        law = prior[:, None]*mat
        alpha = rng.dirichlet(np.ones(10)*0.4, size=(8, 16))
        gamma = np.einsum('ij,ije->ie', mat, alpha)
        beta = 100
        losses = np.log1p(8*rng.random(alpha.shape))/beta
        chi = np.sum(law[..., None]*alpha*np.log(alpha/gamma[:, None]))
        mu = np.sum(law[..., None]*alpha*losses)
        moment = np.sum(law[..., None]*gamma[:, None]*np.exp(beta*losses/4))
        assert chi >= -1.e-13 and beta*mu/4 <= chi+log(moment)+1.e-13
        counts['conditional selector checks'] += 1


def cube_loop():
    for k in (5, 9, 17):
        n = k*k
        z = np.arange(n).reshape(k, k)
        ix = np.roll(z, -1, axis=0)
        iy = np.roll(z, -1, axis=1)
        ixy = np.roll(ix, -1, axis=1)
        for _ in range(10):
            v, w = random_unit(2, 2, n, 4)
            def wall(U):
                return mult(U[0, z], U[1, ix], inverse(U[0, iy]),
                            inverse(U[1, z]))
            gap = np.abs(wall(v)[..., 0]-wall(w)[..., 0])
            delta = 0.9
            flag = gap >= delta
            marked = np.zeros(n, bool)
            for coord in (z, ix, iy, ixy):
                marked[coord[flag]] = True
            assert flag.sum() <= marked.sum() <= 4*flag.sum()
            for _ in range(5):
                a = random_unit(n, 4)
                theta = marked*0.06
                r = np.cos(theta)
                loss, weights = [], []
                for ax, dest in enumerate((ix, iy)):
                    p = mult(a[z], w[ax, z], inverse(a[dest]),
                             inverse(v[ax, z]))
                    loss.append(1-p[..., 0])
                    weights.append(2-2*r[z]*r[dest])
                mass = np.sum(np.array(loss)*np.array(weights))
                sq = (loss[0]+loss[1]+np.roll(loss[0], -1, 1)
                      +np.roll(loss[1], -1, 0))
                assert np.all(8*sq+1.e-13 >= gap*gap)
                assert mass >= delta**2 * np.sum(weights)/512 - 1.e-13
                counts['cube loops'] += n


if __name__ == '__main__':
    finite_frames()
    geometry()
    sign_edge()
    kernel_bridge()
    cube_loop()
    for name, number in counts.items():
        print(f'{name} = {number}')
