"""Independent WD15, WD19 and WD56 checks on a conjugation-invariant SU(2) loop.

Run with python3 -I -B bridge.py. This toy loop has one link and magnetic
potential 1 - Re X. It tests the conditioning on the two temporal links.
"""
import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigvalsh


def close(actual, expected, name):
    np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=2e-11, err_msg=name)


def gram(left, weights, right=None):
    if right is None:
        right = left
    return left.T @ (weights[:, None] * right)


def angular_moments(a):
    """Mean and variance of a*w with density proportional to exp(a*w) on [-1,1]."""
    mean = a / np.tanh(a) - 1
    return mean, a*a - 2*mean - mean*mean


def check_loop(n, beta=2., k=5):
    # Chebyshev II for all real parts, Legendre for the relative orientation.
    angle = np.pi*np.arange(1, n+1)/(n+1)
    x = np.cos(angle)
    s = 1-x*x
    t = np.sqrt(s)
    haar = 2*s/(n+1)
    v, legendre = leggauss(n)
    a = beta*np.outer(t, t)
    T = (np.sqrt(np.outer(haar, haar)) * np.sinh(a)/a *
         np.exp(beta*(np.outer(x, x)+(x[:, None]+x)/2)))
    T /= eigvalsh(T)[-1]
    outside = np.linalg.matrix_power(T, k-2)
    diag = np.diag(T @ outside @ T)
    p = diag/diag.sum()
    pair = (T @ T)*outside/diag.sum()

    # Derivatives of the closed-circle density with respect to Haar.
    # Differentiate both ends of T^k(x,x), keeping quadrature weights fixed.
    mean, var = angular_moments(a)
    dlog = beta*(x+.5) - (x/s)[:, None]*mean
    ddlog = (x[:, None]**2*var-mean)/s[:, None]**2
    dT = T*dlog
    ddT = T*(ddlog+dlog*dlog)
    dl = 2*np.diag(dT @ outside @ T)/diag
    ddl = 2*np.diag(ddT @ outside @ T + dT @ outside @ dT.T)/diag - dl**2
    h = np.column_stack((x, x*x, x**3))
    h -= p @ h
    dh = np.column_stack((np.ones(n), 2*x, 3*x*x))
    ddh = np.column_stack((np.zeros(n), np.full(n, 2.), 6*x))
    lap = 3*x[:, None]*dh - s[:, None]*ddh
    L = lap - (s*dl)[:, None]*dh
    cov = gram(h, p)
    M = gram(h, p, L)
    close(M, gram(dh, p*s), "marginal integration by parts")

    # Given the real parts y,z of the neighbours, retain the cosine v of
    # their transported imaginary directions. Process one y at a time.
    R, Ro = cov.copy(), cov.copy()
    marginal, first, second, radial = np.zeros((4, n))
    z = x[:, None]
    for i, y in enumerate(x):
        r0 = beta*(1+y+z)
        q = beta*np.sqrt(s[i]+s[:, None]+2*t[i]*t[:, None]*v)
        a = q[..., None]*t
        joint = (np.exp(r0[..., None]*x)*np.sinh(a)/a *
                 haar * legendre[None, :, None]/2)
        mass = joint.sum(axis=-1)
        given_v = joint/mass[..., None]
        v_prob = mass/mass.sum(axis=-1, keepdims=True)
        weights = pair[i, :, None]*v_prob
        conditional = given_v @ h
        R -= gram(conditional.reshape(-1, 3), weights.ravel())
        Ro -= gram((conditional*v_prob[..., None]).sum(axis=1), pair[i])

        # L_Z h = lap - m*h', m = r0*s - x*a*w.  w is the angle cosine
        # between Im X and the total transported imaginary field.
        mean, var = angular_moments(a)
        m = r0[..., None]*s-x*mean
        prob = weights[..., None]*given_v
        marginal += prob.sum(axis=(0, 1))
        first += (prob*m).sum(axis=(0, 1))
        second += (prob*(m*m+x*x*var)).sum(axis=(0, 1))
        radial += (prob*(r0[..., None]*x+mean)).sum(axis=(0, 1))

    close(marginal, p, "integrating the temporal links recovers the slice")
    close(first, p*s*dl, "posterior score")
    direct = np.stack([(T*col) @ T/(T @ T) for col in h.T], axis=-1)
    close(Ro, cov-gram(direct.reshape(-1, 3), pair.ravel()), "two-neighbour regression")

    # H from the conditional generator squared. Independently use the
    # Bochner identity, whose potential term is the radial moment above.
    H = (gram(lap, marginal)-gram(lap, first, dh)-gram(dh, first, lap)
         + gram(dh, second))
    C = gram(dh, second-first**2/marginal)
    H_bochner = (gram(ddh, p*s*s)-gram(ddh, p*x*s, dh)-gram(dh, p*x*s, ddh)
                + gram(dh, p*(3*x*x+2*s)+s*radial))
    C_log = gram(dh, p*(s*s*ddl-x*s*dl)+s*radial)
    close(H, H_bochner, "WD19 conditional Hessian")
    close(C, C_log, "score covariance from log density")
    close(H-C, gram(L, p), "WD15 variance decomposition")
    dual = M @ np.linalg.solve(H, M.T)
    roots = np.array([eigvalsh(matrix, cov)[0]
                      for matrix in (dual, R, Ro, R-dual, Ro-R)])
    if not np.all(roots > 1e-6):
        raise AssertionError(("WD56 or strict conditional ordering", roots))
    return roots, np.max(np.abs(H-H_bochner)), np.max(np.abs(H-C-gram(L, p)))


def run():
    results = [check_loop(n) for n in (14, 24, 36)]
    for roots, _, _ in results[:-1]:
        close(roots, results[-1][0], "quadrature orders")
    dual, raw, pair, diff, extra = results[-1][0]
    print(f"SU2 single loop beta=2 k=5, dual/R/R_o on three columns "
          f"{dual:.12g} / {raw:.12g} / {pair:.12g}, "
          f"minimum of R-dual and R_o-R = {diff:.8g} / {extra:.8g}")
    print(f"bridge checks passed, max WD19/WD15 residuals "
          f"{max(r[1] for r in results):.3g} / {max(r[2] for r in results):.3g}")


if __name__ == "__main__":
    run()
