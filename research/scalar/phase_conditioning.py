"""Deterministic checks for phase localization, vacuum compression and time limits."""

from math import exp, expm1, log, log1p, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import betainc, betaln


def posterior_energy(s, ell, m, polynomial=False):
    """Same m at both times; center and scale quadrature at the posterior maximum."""
    if polynomial:
        ratio = m / s
        z = min(1., 18 / (sqrt(ratio*ratio + 36) + ratio))
    else:
        z = min(1., s / m) if m > 0 else 1.
    mode = 1 - z
    if polynomial:
        a = max(0., 2*s - 2*m*z/(9-z*z))
        curvature = m*(9+z*z)/(9-z*z)**2
        def exponent(u):
            return m*log1p(u*(2*z-u)/(9-z*z)) - 2*s*u
    else:
        a = max(0., 2*s - 2*m*z)
        curvature = m
        def exponent(u):
            return -m*u*u + (2*m*z-2*s)*u
    scale = max(1., a, sqrt(curvature))
    low, high = max(-110., -mode*scale), min(110., z*scale)

    def integral(extra):
        def density(v):
            u = v / scale
            return exp(exponent(u) - 2*extra*(u+mode))
        return (quad(density, low, 0., epsabs=1e-13)[0]
                + quad(density, 0., high, epsabs=1e-13)[0])

    log_x_ratio = log(-expm1(-2*(s+ell))) - log(-expm1(-2*s)) - log1p(ell/s)
    return -(log_x_ratio + log(integral(ell)/integral(0.))) / (2*ell)


def direct_energy(s, ell, m, polynomial):
    """Unscaled positive integrals, used only for small times and exponents."""
    def pair(t):
        def point(xi):
            if polynomial:
                return (1-(1-xi)**2/9)**m * exp(-2*t*xi)
            return exp(-m*(1-xi)**2-2*t*xi)
        return quad(point, 0., 1., epsabs=1e-14)[0] * (-expm1(-2*t))/(2*t)
    return -log(pair(s+ell)/pair(s))/(2*ell)


def verify_trains():
    weights = (.3, .7)
    energies = (.31, 1.25)
    operators = (np.array([[-.9+.2j, .7j], [1.4, .1]]),
                 np.array([[.8-.3j, .4], [-.6j, .3]]))
    probes = (np.array([[.3, -.5j], [.7, -.2]]), np.array([[.5j, 1.], [1.3, .2j]]))
    f = np.array([a[0, 0] for a in operators])
    divider = 1 + 2*max(abs(f))
    vacuum = np.array([1., 0.])
    power, s, step = 4, .8, .6
    w = (1 - abs(f - f[1])**2/divider**2)**(2*power)
    truth = sum(p*v*abs(b[1, 0])**2*exp(-2*s*e)*(-expm1(-step*e))**2
                for p, v, e, b in zip(weights, w, energies, probes)) / np.dot(weights, w)

    def with_blank(t):
        norm, gram = 0., 0.
        for p, e, a, b in zip(weights, energies, operators, probes):
            blank = np.diag([1., exp(-t*e)])
            c = (blank @ a @ blank - f[1]*np.eye(2)) / divider
            v = np.linalg.matrix_power(np.eye(2) - c.conj().T @ c, power) @ vacuum
            norm += p*np.vdot(v, v).real
            gram += p*abs((b @ v)[1])**2*exp(-2*s*e)*(-expm1(-step*e))**2
        return gram/norm

    measured = [with_blank(t) for t in (1., 4., 20., 120.)]
    print("two-phase reflected Gram", *(f"{z:.10f}" for z in measured), "limit", f"{truth:.10f}")
    np.testing.assert_allclose(measured[-1], truth, atol=5e-15)


def verify_stopping():
    """Repeated coordinate xi gives c=(1-xi)^2/9 for every list length."""
    def z(m):
        return 1.5*exp(betaln(.5, m+1))*betainc(.5, m+1, 1/9)

    def mean_cost(m):
        return betainc(1.5, m+1, 1/9)/((2*m+3)*betainc(.5, m+1, 1/9))

    for m in (0, 8, 250):
        np.testing.assert_allclose(mean_cost(m), 1-z(m+1)/z(m), atol=2e-12)
    for length in (2, 4, 8, 16):
        threshold = (length+1)**-4
        lo, hi = -1, 1
        while mean_cost(2*hi) >= threshold:
            hi *= 2
        while hi-lo > 1:
            mid = (lo+hi)//2
            if mean_cost(2*mid) < threshold:
                hi = mid
            else:
                lo = mid
        print(f"stopping L={length}, first even M={2*hi}, Z={z(2*hi):.8f}")


def main():
    verify_trains()
    verify_stopping()
    for polynomial in (False, True):
        for m in (0, 2, 14):
            np.testing.assert_allclose(posterior_energy(1.3, .7, m, polynomial),
                                       direct_energy(1.3, .7, m, polynomial), atol=2e-13)
    print("filter, schedule, energy at s=25,250,2500,25000, limiting energy (ell=1)")
    for polynomial, lambdas in ((False, (0., .5, 1., 2., 4., np.inf)),
                                (True, (8., 12., 20.))):
        for ratio in lambdas:
            if ratio == 0:
                schedule, target = "M=9", 0.
            elif np.isinf(ratio):
                schedule, target = "M=s^2", 1.
            else:
                schedule = f"M={ratio:g}s"
                target = max(0., 1-18/(sqrt(ratio**2+36)+ratio)) if polynomial else max(0., 1-1/ratio)
            results = []
            for s in (25, 250, 2500, 25000):
                m = 9 if ratio == 0 else (s*s if np.isinf(ratio) else ratio*s)
                results.append(posterior_energy(s, 1., m, polynomial))
            print("polynomial" if polynomial else "exponential", schedule,
                  *(f"{v:.7f}" for v in results), f"{target:.7f}")
            assert abs(results[-1]-target) < .005


if __name__ == "__main__":
    main()
