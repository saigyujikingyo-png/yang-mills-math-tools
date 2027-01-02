"""ETD52. Reproducible diagnostics, not interval or asymptotic certification."""
from itertools import product
from math import pi, exp, factorial, log1p, sin, sinh
import numpy as np


def projector(m, w, alpha, step):
    theta = (2*pi*np.arange(m) + alpha)/m
    v = np.array([np.full(m, 2*sinh(w/2)), np.expm1(1j*theta)])
    v /= np.linalg.norm(v, axis=0)
    return (v * np.exp(1j*step*theta)) @ v.conj().T/m


def twist():
    count = 0
    for m, z, alpha in product((4, 5, 8, 17, 64), (.0001, .1, .99, 1, 1.01, 3, 7), (.0001, .3, 1.2, pi)):
        w = z/m
        fee = .5*log1p((sin(alpha/2)/sinh(z/2))**2)
        charge = m*sum(np.linalg.norm(projector(m, w, alpha, a)
                                      -projector(m, w, 0., a))**2
                       for a in (-1, 0, 1))
        assert charge <= 100*fee
        count += 1
    print("SH5: tested", count, "single-mode twist deficit comparisons")


def change():
    # A genuine quadratic cross product on a finite real test space.
    # T is a toy reading matrix. Low-to-high derivative is not set to zero.
    rng = np.random.default_rng(2152)
    n = 12
    u, _, v = np.linalg.svd(rng.normal(size=(n, n)))
    T = u @ np.diag([75., 19., 8.] + [1.]*9) @ v
    low = v[3:].T
    P = low@low.T
    eps = .001

    def clip(x):
        return x/np.sqrt(1 + np.dot(x, x))

    def Q(d):
        x = np.array([clip(y) for y in (T@d).reshape(-1, 3)])
        return np.cross(x, np.roll(x, 1, 0)).ravel()

    def F(d):
        return d + 2*eps*P@Q(d)

    delta = 1e-6
    for d in rng.normal(size=(20, n))*.2:
        y = F(d)
        x = y.copy()
        for _ in range(15):
            x = y-2*eps*P@Q(x)
        assert np.linalg.norm(x-d)<1e-12
        jac = np.column_stack([(F(d+z)-F(d-z))/(2*delta)
                               for z in delta*np.eye(n)])
        jsmall = low.T@jac@low
        b = jsmall-np.eye(jsmall.shape[0])
        assert np.linalg.norm(b, 2)<.5
        sign, logdet = np.linalg.slogdet(jac)
        assert sign==1 and abs(logdet-np.linalg.slogdet(jsmall)[1])<1e-9
        assert abs(logdet-b.trace())<=np.linalg.norm(b)**2+1e-9
    print("SH8: 20 inverses, compressed Jacobians and quadratic remainders")


def lattice(j, nodes=64):
    # Square substitution near the integrable singularity. Truncate the
    # scaled integration cube for high j. This is ordinary quadrature only.
    t, w = np.polynomial.legendre.leggauss(nodes)
    t = .5*(t+1)
    top = min(pi*j, 60.)
    p = top*t**2/j
    w = w*top*t
    s = np.sin(p/2)**2
    v = np.sqrt(s[:,None,None] + s[None,:,None] + s[None,None,:])
    f = np.log1p(2/np.expm1(2*j*np.arcsinh(v)))
    return 6/pi**3*np.einsum('ijk,i,j,k', f, w, w, w)


def sign():
    inner = 3/(50*pi**2)*120*(1-exp(-8)*sum(8**k/factorial(k) for k in range(6)))
    outer = 6*2.01*3*2*pi*4**3*exp(-4*2.63)
    assert inner>.58 and outer<.40
    assert 2*(.47*(23/24)**3/4-1/24)*(2/3)/8>.01
    for j in (4, 5, 6, 8, 12, 16, 24, 32, 64, 128):
        aj = lattice(j)
        assert j*j*(aj-lattice(2*j))>.15
        assert abs(aj-lattice(j, 52))<5e-7
    assert abs(128**2*(lattice(128)-pi*pi/8)-pi**4/20)<.01
    print("DY3: 10 lattice comparisons and DY4 coefficient at j=128")


if __name__ == "__main__":
    twist()
    change()
    sign()
