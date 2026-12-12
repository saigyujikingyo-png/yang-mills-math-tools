"""Direct plaquette Hessian Taylor blocks for SU(2), independent of the continuum derivation."""
from itertools import combinations
from math import factorial
import numpy as np

DIRECTIONS = tuple(combinations(range(3), 2))
GEN = -1j*np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
ORDER = 5


def star(x):
    return np.swapaxes(x.conj(), -2, -1)


def prod(a, b):
    out = np.zeros((ORDER, a.shape[1], b.shape[2]), dtype=complex)
    for k in range(ORDER):
        out[k] = np.sum(a[:k+1]@b[k::-1], axis=0)
    return out


def chain(a, *rest):
    for b in rest:
        a = prod(a, b)
    return a


def inv(x):
    y = np.zeros_like(x)
    y[0] = np.linalg.inv(x[0])
    for j in range(1, ORDER):
        y[j] = -y[0]@np.sum(x[1:j+1]@y[j-1::-1], axis=0)
    return y


def exp_jets(q):
    # U(q), dU/dw, d^2 U/dw^2 at U=exp(t q + w), retaining powers of t.
    x = np.einsum("a,aij->ij", q, GEN)
    u = np.zeros((ORDER, 2, 2), dtype=complex)
    g = np.zeros((3, ORDER, 2, 2), dtype=complex)
    H = np.zeros((3, 3, ORDER, 2, 2), dtype=complex)
    u[0] = np.eye(2)
    for k in range(ORDER):
        if k:
            u[k] = x@u[k-1]/k
        g[:, k] = (GEN@u[k] + x@g[:, k-1])/(k+1)
        tmp = GEN[:, None, :, :]@g[None, :, k]
        H[:, :, k] = (tmp + tmp.swapaxes(0, 1) + x@H[:, :, k-1])/(k+2)
    return u, g, H


def face_hessians(q):
    jets = [exp_jets(x) for x in q]
    hessians = []
    for i, j in DIRECTIONS:
        u, g, H = zip(jets[i], jets[j],
                      tuple(star(t) for t in jets[i]), tuple(star(t) for t in jets[j]))
        D = np.zeros((ORDER, 12, 12))
        for a in range(12):
            ia, ca = divmod(a, 3)
            for b in range(a+1):
                ib, cb = divmod(b, 3)
                factors = list(u)
                if ia == ib:
                    factors[ia] = H[ia][ca, cb]
                else:
                    factors[ia], factors[ib] = g[ia][ca], g[ib][cb]
                val = -.5*np.trace(chain(*factors), axis1=1, axis2=2).real
                D[:, a, b] = D[:, b, a] = val
        hessians.append(D)
    return hessians


def cross(q):
    a, b, c = q
    return 2*np.array([[0., -c, b], [c, 0, -a], [-b, a, 0.]])


def group(q):
    ad = np.array([cross(x) for x in q])
    R = np.zeros((ORDER, 3, 3, 3), dtype=complex)
    R[0] = np.eye(3)
    for k in range(1, ORDER):
        R[k] = ad @ R[k-1] / k
    J = np.zeros((ORDER, 9, 9), dtype=complex)
    for k in range(ORDER):
        for j in range(3):
            sl = slice(3*j, 3*j+3)
            J[k, sl, sl] = R[k, j]/(k+1)
    return R, J


def kinetic_blocks(q, p, faces, rotations):
    d = 1-np.exp(1j*p)
    s = np.vdot(d, d).real
    frames = np.linalg.qr(d[:, None], mode="complete")[0][:, 1:]
    P = np.kron(frames, np.eye(3))
    R, J = rotations
    gauge = (-np.exp(1j*p)[None, :, None, None]*R).reshape(ORDER, 9, 3)
    gauge[0] += np.tile(np.eye(3), (3, 1))
    tangent = J@P
    C = prod(star(gauge), tangent)
    assert np.max(np.abs(C[0])) < 1.e-13
    C[0] = 0.
    g = prod(star(tangent), tangent)-chain(star(C), inv(prod(star(gauge), gauge)), C)
    assert np.max(np.abs(g[1])) < 1.e-12
    D = np.zeros_like(g)
    for (i, j), F in zip(DIRECTIONS, faces):
        coeff = np.zeros((4, 3), dtype=complex)
        coeff[0, i], coeff[1, j] = 1., np.exp(1j*p[i])
        coeff[2, i], coeff[3, j] = np.exp(1j*p[j]), 1.
        T = np.kron(coeff, np.eye(3))@P
        D += star(T)@F@T
    assert np.max(np.abs(D[0]-s*np.eye(6))) < 2.e-13
    assert np.max(np.abs(D-star(D))) < 1.e-12
    expected = -2j*np.kron(np.eye(2), cross(np.sin(p)@q))
    assert np.max(np.abs(D[1]-expected)) < 1.e-12
    # The non-Hermitian g^{-1}D is similar to the symmetric precision.
    W = prod(inv(g), D)
    assert np.max(np.abs(W[0]-s*np.eye(6))) < 2.e-13
    W[0] = 0.
    T = s+2
    V = s*(s+4)
    deriv = [V**(-.5), -T*V**(-1.5),
             (2*T*T+4)*V**(-2.5), -6*T*(T*T+6)*V**(-3.5)]
    result = np.zeros(ORDER, dtype=complex)
    power = W
    for k in range(4):
        result += .5*deriv[k]*np.trace(power, axis1=1, axis2=2)/factorial(k+1)
        power = prod(power, W)
    assert abs(result[1]) < 2.e-11
    assert abs(result[2].imag) < 1.e-10*(1+abs(result[2]))
    assert abs(result[4].imag) < 1.e-10*(1+abs(result[4]))
    expected = 8*(deriv[0]*np.sum(np.cos(p)*np.sum(q*q, axis=1))
                  +2*deriv[1]*np.linalg.norm(np.sin(p)@q)**2)
    assert abs(result[2]-expected) < 1.e-9*(1+abs(expected))
    return result.real


def bracket(a, b):
    return a@b-b@a


def principal(q, theta):
    X = -1j*np.array([cross(x) for x in q])
    Y = np.sum(X@X, axis=0)
    Z = np.einsum("i,ijk->jk", theta, X)
    scalar = np.trace(-Y@Y/8 + .75*Z@Z@Y - 5*Z@Z@Z@Z/8).real
    extra = .25*sum(np.linalg.norm(bracket(Z, x))**2 for x in X)
    C = sum(np.linalg.norm(bracket(X[i], X[j]))**2 for i, j in DIRECTIONS)
    return np.array([scalar, extra, C])


def check():
    q = np.array([[.75, -.21, .27], [.1, .53, .16], [-.3, -.25, -.41]])
    assert np.max(np.abs(-.5*np.trace(GEN[:, None]@GEN[None, :],
                                      axis1=2, axis2=3)-np.eye(3))) < 1.e-13
    R = group(q)
    faces = face_hessians(q)
    rng = np.random.default_rng(73)
    for _ in range(10):
        p = rng.uniform(-np.pi, np.pi, 3)
        forward = kinetic_blocks(q, p, faces, R)
        backward = kinetic_blocks(q, -p, faces, R)
        assert np.max(np.abs(forward-backward)) < 1.e-11
    # Tensor product sphere cubature is exact for polynomials through degree 4.
    mu, weights = np.polynomial.legendre.leggauss(3)
    mean = np.zeros(3)
    errors = np.zeros(4)
    all_values = np.zeros(4)
    for c, w in zip(mu, weights):
        for phi in 2*np.pi*np.arange(8)/8:
            theta = np.array([np.cos(phi)*np.sqrt(1-c*c), np.sin(phi)*np.sqrt(1-c*c), c])
            lead = principal(q, theta)
            mean += w*lead/16
            for j, r in enumerate((.2, .1, .05, .025)):
                val = kinetic_blocks(q, r*theta, faces, R)[4]*r**3
                all_values[j] += w*val/16
                errors[j] = max(errors[j], abs(val-lead[0]-lead[1]))
    assert abs(mean[0]/mean[2]-1/24) < 1.e-12
    assert abs(mean[1]/mean[2]-1/6) < 1.e-12
    assert errors[-1] < .001*mean[2], errors
    assert np.max(errors[1:]/errors[:-1]) < .45, errors
    assert abs(all_values[-1]/mean[2]-5/24) < .001
    print("Wilson magnetic angular mean / curvature", np.round(all_values/mean[2], 8))
    print("Wilson magnetic maximal errors", np.round(errors, 8))


if __name__ == "__main__":
    check()
