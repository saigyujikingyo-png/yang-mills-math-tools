"""Check WS492-494, 505. Finite angular identities only, no posterior sampling."""
from itertools import combinations, product
from math import pi
import numpy as np


def design():
    # In dimension four the 24 roots have the required second and fourth moments.
    roots = []
    for i, j in combinations(range(4), 2):
        for a, b in product((-1., 1.), repeat=2):
            x = np.zeros(4)
            x[i], x[j] = a, b
            roots.append(x/np.sqrt(2.))
    return np.array(roots)


def trial(rng):
    u = rng.normal(size=(4, 3))
    u /= np.linalg.norm(u)
    c = rng.normal(size=4)
    c /= np.linalg.norm(c)
    n = design() @ np.linalg.qr(rng.normal(size=(4, 4)))[0]
    q = n @ u
    x = n[:, None, :, None]*u[None, :, None, :]
    modes = x + x.swapaxes(1, 2) - np.eye(4)[None, :, :, None] * q[:, None, None, :]
    density = (modes*modes).sum(axis=(1, 2, 3))
    radial = 4*density.mean()
    proj = 4*np.average((n @ c)**2*density)
    diag44 = 4*np.average(n[:, 3]**2 * (modes[:, 3, 3]**2).sum(axis=1))
    err = [radial-10, proj-(7+2*np.linalg.norm(c @ u)**2)/3,
           diag44-(1+2*np.linalg.norm(u[3])**2)/6]
    # Start-aligned K_cc, computed once by the six faces and once by divergence.
    k = rng.uniform(-pi, pi, 4)
    g = np.exp(-1j*k)-1
    face = sum(abs(c[j]*g[i]-c[i]*g[j])**2 for i,j in combinations(range(4), 2))
    err.append(face - (np.linalg.norm(g)**2-abs(g @ c)**2))
    return max(abs(t) for t in err)


def regularized(eps, m):
    # Gauss-Chebyshev quadrature of the second kind for one coordinate of S^3.
    theta = np.arange(1, m+1)*pi/(m+1)
    t = np.cos(theta)
    a = np.sin(theta)**2
    mass = 2*a/(m+1)
    b = eps + a
    weights = np.array([a/3, t*t])
    numerator = (weights*(mass/b)).sum(axis=1)
    denominator = (weights*(mass*a/b**2)).sum(axis=1)
    assert np.all(denominator > 0) and np.all(denominator <= numerator)
    # E 1/(1+eps-t^2) = 2*(1-sqrt(eps/(1+eps))).
    inv = 2*(1-np.sqrt(eps/(1+eps)))
    closed = np.array([(1-eps*inv)/3, (1+eps)*inv-1])
    return numerator, max(abs(numerator-closed))


if __name__ == "__main__":
    rng = np.random.default_rng(20261221)
    err = max(trial(rng) for _ in range(512))
    print("WS492-493 and projected curl, 512 directions, maximum error",err)
    assert err < 1e-11
    for eps in [0.5, 1e-1, 1e-2, 1e-4, 1e-6, 1e-8]:
        val, diff = regularized(eps, 200000)
        assert diff < 1e-11
        print("WS505 eps", eps, "pi^2 x angular coefficients",val, "error",diff)
    assert np.max(abs(val-np.array([1/3, 1.]))) < 2.1e-4
    print("No Wilson samples, large-volume estimates or mass-gap claims are tested.")
