"""Finite SU(2) checks of HC5-6 and HK6-7.  No posterior sampling."""
import numpy as np

rand = np.random.default_rng(47061221)
one = np.array([1., 0., 0., 0.])
sign = np.array([1., -1., -1., -1.])


def unit(shape):
    q = rand.normal(size=(*shape, 4))
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def mul(p, q):
    a, v = p[..., :1], p[..., 1:]
    b, w = q[..., :1], q[..., 1:]
    return np.concatenate([a*b - (v*w).sum(-1, keepdims=True), a*w+b*v+np.cross(v, w)], -1)


def turn(a, angle):
    u = np.zeros(np.shape(angle)+(4,))
    u[..., 0], u[..., 1+a] = np.cos(angle), np.sin(angle)
    return u


def hc(n):
    P = unit((n, 3))
    # Add nearly collinear triples, away from the singular locus.
    P[:n//2, :, 2:] *= .001
    P = P / np.linalg.norm(P, axis=-1, keepdims=True)
    v = P[..., 1:]
    G = v.swapaxes(1, 2) @ v
    eig = np.linalg.eigvalsh(G)
    cost = eig[:, 0]+eig[:, 1]
    ax = v / np.linalg.norm(v, axis=-1, keepdims=True)
    transverse = (np.cross(ax[:, :, None], v[:, None])**2).sum((-2, -1))
    assert np.all(1/cost <= 4*(1/transverse).sum(-1)+1.e-10)
    # Choose the first axis. Rotate variables 1 and 2 by left multiplication.
    def s(x):
        return (np.cross(ax[:, 0, None], x[..., 1:])**2).sum((-2, -1))
    q = P[:, 1:]
    base = s(q)
    lap, norm2 = np.zeros(n), np.zeros(n)
    eps = .0002
    for j in range(2):
        for a in range(3):
            delta = []
            for t in (+eps, -eps):
                y = q.copy()
                y[:, j] = mul(turn(a, t), q[:, j])
                delta.append(s(y))
            lap += (delta[0]+delta[1]-2*base)/eps**2
            norm2 += ((delta[0]-delta[1])/(2*eps))**2
    err = np.max(np.abs(lap-(8-8*base)))
    assert err < 2.e-6 and np.max(norm2-4*base) < 1.e-7
    return err


def ring(U, i, mid):
    p = one
    x = [0, 0, 0, mid]
    for k in range(U.shape[i]):
        x[i] = k
        p = mul(p, U[tuple(x)+(i,)])
    return p


def hk(L):
    shape = (4, 4, 4, 2*L+3)
    mid = L+1
    g = unit(shape)
    g[0, 0, 0, mid] = one
    coord = np.indices(shape)
    hat = np.maximum(0., 1-abs(coord[3]-mid)/L)
    # All three spatial seams carry the negative centre. Time is open.
    flat = np.stack([mul(g, sign*np.roll(g, -1, axis=i)) *
                     np.where((coord[i] == 0) & (i < 3), -1., 1.)[..., None]
                     for i in range(4)], axis=-2)
    U = unit((*shape, 4))
    for i in range(3):
        np.testing.assert_allclose(ring(flat, i, mid), -one, atol=2.e-14)
    max_error = 0.
    for i in range(3):
        for a in range(3):
            t = .013
            Z = mul(mul(g, turn(a, t*hat*(coord[i] == 0))), sign*g)
            # Arbitrary background. Check that only one loop changes.
            V = U.copy()
            V[..., i, :] = mul(Z, U[..., i, :])
            for j in range(3):
                expected = mul(turn(a, t*(i == j)), ring(U, j, mid))
                np.testing.assert_allclose(ring(V, j, mid), expected, atol=2.e-14)
            # Reference background. Only plaquettes involving i can change.
            A = mul(Z, flat[..., i, :])
            energy = 0.
            for j in range(4):
                if i == j:
                    continue
                B = flat[..., j, :]
                diff = mul(A, np.roll(B, -1, axis=i)) - mul(B, np.roll(A, -1, axis=j))
                if j == 3:
                    diff = diff[:, :, :, :-1]
                else:
                    assert np.max(np.abs(diff)) < 1.e-13
                energy += .5*np.sum(diff**2)
            # 16 edges per seam, 2L nonzero differences, rotation t/L.
            exact = 16*(2*L)*2*np.sin(t/(2*L))**2
            max_error = max(max_error, abs(energy/exact-1))
            assert abs(energy/exact-1) < 1.e-11
    return max_error


if __name__ == "__main__":
    print("HC5, six-direction HC6 Laplacian, 2000 triples, max FD error", hc(2000))
    print("HK6-7, 27 seam rotations, max relative energy error", max(hk(L) for L in (2, 4, 8)))
