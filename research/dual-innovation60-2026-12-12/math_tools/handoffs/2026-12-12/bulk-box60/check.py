"""Finite checks for bulk-box60. Run with python3 -B check.py and NumPy.

The finite calculations check identities, signs and power counting. They do
not certify the estimates uniform in beta or the continuum limit.
"""

from fractions import Fraction as Fr
from itertools import combinations

import numpy as np


rng = np.random.default_rng(601212)
pairs = list(combinations(range(4), 2))


def maximum(array):
    return float(np.max(np.abs(array)))


def scalar_green(field):
    n = field.shape[0]
    laplace = np.zeros(field.shape[:4])
    for axis in range(4):
        shape = [1]*4
        shape[axis] = n
        laplace += (4*np.sin(np.pi*np.arange(n)/n)**2).reshape(shape)
    laplace[(0,)*4] = np.inf
    operated = np.fft.fftn(field, axes=(0, 1, 2, 3))
    operated /= laplace.reshape(field.shape[:4]+(1,)*(field.ndim-4))
    return np.fft.ifftn(operated, axes=(0, 1, 2, 3)).real


def reflected(field, directions):
    result = field
    n = field.shape[0]
    for axis in range(4):
        if axis in directions:
            # Positive edges at n-1 and 2n-1 are fixed under reflection.
            valid = np.take(result, range(n-1), axis=axis)
            zeros = np.take(result, [n-1], axis=axis)*0
            result = np.concatenate([valid, zeros, -np.flip(valid, axis), zeros],
                                    axis=axis)
        else:
            result = np.concatenate([result, np.flip(result, axis)], axis=axis)
    return result


def mask(n, directions):
    result = np.ones((n,)*4)
    for axis in directions:
        section = [slice(None)]*4
        section[axis] = -1
        result[tuple(section)] = 0
    return result


def forward(v, axis):
    return np.roll(v, -1, axis=axis)-v


def adjoint(v, axis):
    return np.roll(v, 1, axis=axis)-v


def divergence(v):
    return sum(adjoint(v[..., i, :], i) for i in range(4))


def curl(v):
    n = v.shape[0]
    return np.stack([(forward(v[..., j, :], i)-forward(v[..., i, :], j))
                     * mask(n, (i, j))[..., None] for i, j in pairs], axis=-2)


def cocurl(v):
    out = np.zeros(v.shape[:4]+(4, v.shape[-1]))
    for a, (i, j) in enumerate(pairs):
        out[..., j, :] += adjoint(v[..., a, :], i)
        out[..., i, :] -= adjoint(v[..., a, :], j)
    return out


def vertex_solve(v):
    n = v.shape[0]
    return scalar_green(reflected(divergence(v), ()))[:n, :n, :n, :n]


def edge_solve(v):
    n = v.shape[0]
    return np.stack([scalar_green(reflected(v[..., j, :], (j,)))[:n, :n, :n, :n]
                     for j in range(4)], axis=-2)


def check_reflection():
    errors = []
    diagonal = []
    for n in (3, 4, 6, 8):
        values = rng.normal(size=(n,)*4+(6, 1))
        for b, directions in enumerate(pairs):
            values[..., b, 0] *= mask(n, directions)
        h = edge_solve(cocurl(values))
        errors.extend([maximum(divergence(h)), maximum(cocurl(values-curl(h)))])
        point = (n//2-1, n//2-1, n//2, n//2, 0, 0)
        source = 0*values
        source[point] = 1.
        h = edge_solve(cocurl(source))
        p = curl(h)
        errors.append(abs(float(np.sum(p*p))-p[point]))
        diagonal.append((n, n**4*(0.5-p[point])))
        assert abs(diagonal[-1][1]) < 3.
    assert max(errors) < 1.e-12
    return max(errors), diagonal


def qprod(p, q):
    v, w = p[..., 1:], q[..., 1:]
    r, s = p[..., :1], q[..., :1]
    scalar = r*s-np.sum(v*w, axis=-1, keepdims=True)
    return np.concatenate([scalar, r*w+s*v+np.cross(v, w)], axis=-1)


def inv(p):
    return p*np.array([1., -1., -1., -1.])


def qexp(v):
    t = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.concatenate([np.cos(t), np.sinc(t/np.pi)*v], axis=-1)


def rotate(p, v):
    u = np.concatenate([np.zeros_like(v[..., :1]), v], axis=-1)
    return qprod(qprod(p, u), inv(p))[..., 1:]


def gauge(u, w):
    result = np.zeros_like(u)
    n = u.shape[0]
    for j in range(4):
        y = np.roll(w, -1, axis=j)
        result[..., j, :] = qprod(qprod(w, u[..., j, :]), inv(y))
        result[..., j, :] *= mask(n, (j,))[..., None]
    return result


def coulomb(u, anchor):
    n = u.shape[0]
    w = np.zeros((n,)*4+(4,))
    w[..., 0] = 1.
    for _ in range(40):
        v = gauge(u, w)
        residual = divergence(v[..., 1:])
        if maximum(residual) < 3.e-14:
            break
        phi = vertex_solve(v[..., 1:])
        w = qprod(qexp(phi), w)
    else:
        raise AssertionError("iteration did not converge")
    w = qprod(inv(w[anchor]), w)
    return w, gauge(u, w)


def check_gauge():
    n, anchor = 4, (1, 1, 1, 1)
    edge = (1, 2, 1, 1, 0)
    direction = np.array([0., 0., 1.])
    v = rng.normal(size=(n,)*4+(4, 3))
    unit = np.zeros_like(v)
    unit[edge] = direction
    c = vertex_solve(unit)[..., 2]
    c -= c[anchor]
    errors = []
    angular = []
    for amp in (0.0, 0.0001, 0.0002, 0.01):
        u = qexp(amp*v)
        w, links = coulomb(u, anchor)
        errors.extend([maximum(divergence(links[..., 1:])),
                       maximum(w[anchor]-[1., 0., 0., 0.])])
        dt = 1.e-5
        derivatives = []
        for sign in (-1, 1):
            perturbed = u.copy()
            perturbed[edge] = qprod(qexp(sign*dt*direction), u[edge])
            derivatives.append(coulomb(perturbed, anchor)[0])
        dw = qprod((derivatives[1]-derivatives[0])/(2*dt), inv(w))[..., 1:]
        leading = c[..., None]*rotate(w[edge[:4]], direction)
        angular.append(maximum(dw-leading))
        # Re-root a fixed Coulomb connection. All links are conjugated
        # by the same left rotation.
        q = (2, 2, 1, 1)
        other, new = coulomb(u, q)
        errors.extend([maximum(other-qprod(inv(w[q]), w)),
                       maximum(new-qprod(qprod(inv(w[q]), links), w[q]))])
    assert max(errors) < 1.e-11
    assert angular[0] < 1.e-8 and abs(angular[2]/angular[1]-2.) < 0.01
    return max(errors), angular[0], angular[2]/angular[1]


def force(u, h):
    n = u.shape[0]
    products = []
    response = []
    for i, j in pairs:
        paths = [(u[..., i, :], h[..., i, :], 1),
                 (np.roll(u[..., j, :], -1, axis=i),
                  np.roll(h[..., j, :], -1, axis=i), 1),
                 (np.roll(u[..., i, :], -1, axis=j),
                  np.roll(h[..., i, :], -1, axis=j), -1),
                 (u[..., j, :], h[..., j, :], -1)]
        prefix = np.zeros((n,)*4+(4,))
        prefix[..., 0] = 1.
        diff = np.zeros((n,)*4+(3,))
        for link, color, sign in paths:
            if sign == -1:
                prefix = qprod(prefix, inv(link))
            diff += sign*rotate(prefix, color)
            if sign == 1:
                prefix = qprod(prefix, link)
        products.append(prefix*mask(n, (i, j))[..., None])
        response.append(diff*mask(n, (i, j))[..., None])
    return np.stack(products, axis=-2), np.stack(response, axis=-2)


def check_correction():
    n = 7
    h0 = np.zeros((n,)*4+(4, 3))
    h0[(3, 3, 3, 3, 0)] = [0.2, -0.1, 0.7]
    u = qexp(0.03*rng.normal(size=h0.shape))
    p, response = force(u, h0)
    b = curl(h0)-response
    h1 = edge_solve(cocurl(b))
    # Cut off all boundary edges. The cocurl defect must be supported
    # near the new boundary, including edges at distance one.
    coords = np.indices((n,)*4)
    dist = np.min(np.minimum(coords, n-1-coords), axis=0)
    h1 *= (dist >= 1)[..., None, None]
    defect = cocurl(b-curl(h1))
    assert maximum(defect[dist > 1]) < 1.e-12
    assert maximum(defect[dist == 1]) > 1.e-7
    _, response1 = force(u, h1)
    b1 = curl(h1)-response1
    exact = np.sum((curl(h0)-(b-curl(h1))-b1)*p[..., 1:])
    dt = 1.e-5
    plus, _ = force(qprod(qexp(dt*(h0+h1)), u), h0)
    minus, _ = force(qprod(qexp(-dt*(h0+h1)), u), h0)
    computed = np.sum(minus[..., 0]-plus[..., 0])/(2*dt)
    assert abs(computed-exact) < 2.e-8
    return maximum(defect[dist > 1]), abs(computed-exact)


def check_score_formula():
    # S^3, S=1-q_0. Direct Haar quadrature for the sign of the Lie bracket
    # in (160). D_i is generated by exp(t e_i)q, so [D_i,D_j]=-2 eps_ijk D_k.
    x, weights = np.polynomial.legendre.leggauss(10)
    n, m = 50, 24
    theta, z, angle = np.meshgrid(np.arange(1, n)*np.pi/n, x,
                                  np.arange(m)*2*np.pi/m, indexing="ij")
    r = np.sqrt(1-z*z)
    q = np.stack([np.cos(theta), np.sin(theta)*r*np.cos(angle),
                  np.sin(theta)*r*np.sin(angle), np.sin(theta)*z], axis=-1)
    haar = np.sin(theta)**2*weights[None, :, None]/(n*m)
    q, haar = q.reshape(-1, 4), haar.ravel()
    basis = np.eye(4)[1:]
    dq = np.stack([qprod(b, q) for b in basis], axis=1)
    f_vector = rng.normal(size=4)
    field = rng.normal(size=(4, 3))
    y = q @ field
    dy = dq @ field
    divergence_y = np.trace(dy, axis1=1, axis2=2)
    lie = np.zeros(len(q))
    for i, j in product_indices(3):
        commutator = -2*np.cross(np.eye(3)[i], np.eye(3)[j])
        lie += y[:, j]*(dy[:, :, i] @ commutator)
    trace = np.einsum("nij,nji->n", dy, dy)
    f = q @ f_vector
    yf = np.sum(y*(dq @ f_vector), axis=1)
    gradient_s = q[:, 1:]
    hessian = np.sum(y*y, axis=1)*q[:, 0]
    errors, bracket = [], []
    for beta in (0.6, 2.7, 8.1):
        weight = haar*np.exp(beta*(q[:, 0]-1))
        weight /= np.sum(weight)
        score = np.sum(gradient_s*y, axis=1)-divergence_y/beta
        integrand = beta*f*f-2*yf+hessian+(trace+lie)/beta-beta*(f-score)**2
        errors.append(abs(weight @ integrand))
        bracket.append(abs(weight @ lie)/beta)
    assert max(errors) < 2.e-12 and min(bracket) > 0.01
    return max(errors), min(bracket)


def product_indices(count):
    for i in range(count):
        for j in range(count):
            yield i, j


def check_scales():
    for k in range(2, 10):
        epsilon = Fr(1, 2**k)
        alpha = Fr(1, 2)-epsilon/8
        s = epsilon/32
        a = s-Fr(1, 2)
        assert alpha+2*s < Fr(1, 2)
        exponents = [-4*alpha, 2*a, a-3*alpha, -Fr(1),
                     1+2*a-2*alpha, 1+4*a, 2*a+2*alpha-1]
        assert max(exponents) < -1+epsilon
        segments = int(4*alpha/(Fr(1, 2)-alpha))+1
        step = alpha/segments
        s = (Fr(1, 2)-alpha)/3
        delta = (s-step)/2
        assert 0 < delta < s-step
        assert -1+2*s+alpha < -Fr(1, 2)
        assert -Fr(1, 2)+s+2*alpha < Fr(1, 2)
    return segments


if __name__ == "__main__":
    print("Reflected Hodge residual and scaled central defects", check_reflection())
    print("Coulomb residual, flat derivative and first-order ratio", check_gauge())
    print("Cutoff cocurl defect in core and force residual", check_correction())
    print("Square formula residual and nonzero bracket effect", check_score_formula())
    print("Rational exponent tests, final partition size", check_scales())
