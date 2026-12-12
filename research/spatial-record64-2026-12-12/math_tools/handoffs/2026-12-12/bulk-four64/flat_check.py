"""Check (481)–(483) by SU(2) plaquette and vertex derivatives.

The raw tests use unit quaternions. The determinant test uses independent
complex Fourier coordinates on the transverse subspace.
"""
from itertools import combinations
import numpy as np


def exp_quat(a):
    a = np.asarray(a, dtype=float)
    r = np.linalg.norm(a, axis=-1, keepdims=True)
    return np.concatenate((np.cos(r), a*np.sinc(r/np.pi)), axis=-1)


def mul(p, q):
    t, x = p[..., :1], p[..., 1:]
    s, y = q[..., :1], q[..., 1:]
    return np.concatenate((s*t-(x*y).sum(axis=-1, keepdims=True),
                           t*y+s*x+np.cross(x, y)), axis=-1)


def inv(p):
    return p*np.array([1., -1., -1., -1.])


def log_quat(p):
    y = p[..., 1:]
    h = np.linalg.norm(y, axis=-1, keepdims=True)
    return y*(np.arctan2(h, p[..., :1])/np.maximum(h, 1.e-250))


def basis(gamma):
    # [e3, e1 - i e2] = 2i (e1 - i e2) with unit quaternions.
    if gamma == 0:
        return np.array([0., 0., 1.], complex)
    assert gamma in (-2, 2)
    return np.array([1., -1j*(gamma/2), 0.])/np.sqrt(2.)


def symbols(theta, t, gamma, axis):
    theta = np.asarray(theta)
    angle = np.zeros(4)
    angle[axis] = t*gamma
    d0 = np.exp(1j*theta)-1
    d1 = np.exp(1j*(theta+angle))-1
    j = np.exp(.5j*angle)*np.sinc(angle/(2*np.pi))
    p = d1/j
    mass = d0.real @ d0.real + d0.imag @ d0.imag
    mass1 = float(np.vdot(d1, d1).real)
    e = np.linalg.qr(d0[:, None], mode="complete")[0][:, 1:]
    n = np.vdot(d0, p)/mass
    h = np.diag(j.conj()) @ (mass1*np.eye(4)-np.outer(d1, d1.conj())) @ np.diag(j)
    return d0, d1, j, p, mass, mass1, e, n, h


def raw_quadratic(theta, t, gamma, axis, vec):
    """Second derivative of real Wilson price, summed over two phases."""
    mode = basis(gamma)
    a = np.zeros((4, 3))
    a[axis, 2] = t
    e, f = np.array(list(combinations(range(4), 2))).T
    phase = np.exp(1j*theta)
    # Positive logs around p=(x, x+e, x+f, x); the last two are
    # stored with the positive orientation and inverted in multiplication.
    logs = np.stack([a[e], a[f], a[e], a[f]], axis=1)
    perturb = np.stack([vec[e], phase[e]*vec[f], phase[f]*vec[e], vec[f]], 1)
    perturb = perturb[..., None]*mode
    h = 2.e-5
    prices = []
    for side in (-h, h):
        for v in (perturb.real, perturb.imag):
            w = exp_quat(logs+side*v)
            z = mul(mul(w[:, 0], w[:, 1]), mul(inv(w[:, 2]), inv(w[:, 3])))
            prices.append(.5*np.sum((z-np.array([1., 0., 0., 0.]))**2))
    return sum(prices)/h**2


def raw_p(theta, t, gamma, axis):
    """Independently obtain d/ds log(exp(-s u) exp(A) exp(s v))."""
    h = 1.e-5
    color = basis(gamma)
    a = np.zeros((4, 3))
    a[axis, 2] = t
    end = np.exp(1j*theta)[:, None]*color
    result = 0.
    for side in (-h, h):
        for start, stop, factor in ((color.real, end.real, 1.),
                                    (color.imag, end.imag, 1j)):
            u = mul(exp_quat(-side*start), exp_quat(a))
            v = log_quat(mul(u, exp_quat(side*stop)))
            result = result+(.5/side)*factor*(v @ color.conj())
    return result


def log_components(theta, t, gamma, axis):
    _, _, j, _, m0, m1, e, n, h = symbols(theta, t, gamma, axis)
    sign, logdet = np.linalg.slogdet(e.conj().T @ h @ e)
    assert abs(sign-1) < 5.e-12
    return np.array([.5*logdet, np.sum(np.log(abs(j))), np.log(abs(n)),
                     np.log(m1)+.5*np.log(m0)])


def determinant():
    rng = np.random.default_rng(6476)
    errors = []
    for trial in range(18):
        theta = rng.uniform(-2.9, 2.9, size=4)
        t = rng.uniform(-.65, .65)
        axis = trial % 4
        for gamma in (-2, 0, 2):
            vec = rng.normal(size=4)+1j*rng.normal(size=4)
            vec /= np.linalg.norm(vec)
            d0, d1, j, p, m0, m1, e, n, h = symbols(theta, t, gamma, axis)
            observed = raw_quadratic(theta, t, gamma, axis, vec)
            error1 = abs(observed-np.vdot(vec, h @ vec))
            error2 = np.max(abs(p-raw_p(theta, t, gamma, axis)))
            values = log_components(theta, t, gamma, axis)
            error3 = abs(values[0]-values[1]-values[2]-values[3])
            error4 = max(abs(e.conj().T @ d0).max(), abs(j*p-d1).max(),
                         abs(h @ p).max())
            errors.append([error1, error2, error3, error4])
    worst = np.max(errors, axis=0)
    assert np.all(worst < [2.e-8, 2.e-8, 3.e-13, 3.e-13]), worst
    print("SU(2) errors: plaquette, vertex, determinant and null direction", worst)

    # A local second derivative. The last term is the continuum-integrable
    # frequency derivative. Dropping either volume factor must be detected.
    theta = np.array([.7, -.33, 1.2, -.6])
    axis, gamma = 0, 2
    u = 2.e-3
    def coeff(t):
        return log_components(theta, t, gamma, axis)
    d2 = (-coeff(2*u)+16*coeff(u)-30*coeff(0)+16*coeff(-u)-coeff(-2*u))/(12*u*u)
    den = np.sum(abs(np.exp(1j*theta)-1)**2)
    exact = gamma**2*(2*np.cos(theta[axis])/den-4*np.sin(theta[axis])**2/den**2)
    assert abs(d2[3]-exact) < 1.e-7
    complete = d2[0]-d2[1]-d2[2]
    wrong = np.array([d2[0]-d2[2], d2[0]-d2[1]])
    assert abs(complete-exact) < 1.e-7
    assert np.min(abs(wrong-exact)) > .05
    print("second derivative and errors without Haar or slice volume",
          complete, abs(wrong-exact))


def torus():
    # Four-dimensional integral of d^2 log(lambda) with midpoint quadrature.
    # The first momentum is unpaired so exchanges with the remaining
    # coordinates are not used to force cancellation.
    values = []
    for n in (8, 16, 32, 64):
        phase = (np.arange(n)+.5)*(2*np.pi/n)-np.pi
        l = 2-2*np.cos(phase)
        l3 = l[:, None, None]+l[None, :, None]+l[None, None, :]
        value = 0.
        for t, first in zip(phase, l):
            d = l3+first
            value += np.mean((2*np.cos(t))/d-(4*np.sin(t)**2)/d**2)/n
        values.append(value)
    values = np.abs(values)
    assert np.max(values[1:]/values[:-1]) < .31, values
    assert values[-1] < .0001, values
    print("4D midpoint integral residuals", values)


def main():
    determinant()
    torus()


if __name__ == "__main__":
    main()
