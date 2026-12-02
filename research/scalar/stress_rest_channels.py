"""Numerical boosts, extremal mass polynomials, and an exact charge moment check."""

from fractions import Fraction
from math import comb, factorial

import numpy as np
from numpy.polynomial import Polynomial
from scipy.special import kv, roots_legendre


def spin_checks():
    metric = np.diag((1., -1., -1., -1.))
    shear = np.array([[.8, -.2, .5], [-.2, -.3, .4], [.5, .4, -.5]])
    rest = np.zeros((4, 4))
    rest[1:, 1:] = shear
    scalar = np.diag([0., .63, .63, .63])
    tests = 0
    for mass in (.27, 1., 2.3):
        for k in (.19, .8, 2.8):
            energy = np.hypot(k, mass)
            p = np.array([energy, 0., 0., k])
            boost = np.eye(4)
            boost[0, 0] = boost[3, 3] = energy/mass
            boost[0, 3] = boost[3, 0] = k/mass
            tensor = boost @ (rest+scalar) @ boost.T
            trace = np.trace(metric @ tensor)
            projected = mass**2*tensor - (mass**2*metric - np.outer(p, p))*trace/3
            assert np.allclose(projected, mass**2*boost @ rest @ boost.T)
            assert np.allclose(projected[[0, 0, 3], [0, 3, 3]],
                               shear[2, 2]*np.array([k*k, k*energy, energy**2]))
            assert np.allclose(projected[0, 1:3], mass*k*shear[2, :2])
            assert np.allclose(projected[3, 1:3], mass*energy*shear[2, :2])
            assert np.isclose(projected[1, 2], mass**2*shear[0, 1])
            scalar_b = boost @ scalar @ boost.T - metric*np.trace(metric @ scalar)/3
            for a in range(4):
                for b in range(4):
                    assert np.allclose(p[a]*scalar_b[b], p[b]*scalar_b[a])
            tests += 1
    null_p = np.array([1., 0., 0., 1.])
    null_tensor = np.outer(null_p, null_p)
    assert np.trace(metric @ null_tensor) == 0
    for a in range(4):
        for b in range(4):
            assert np.allclose(null_p[a]*null_tensor[b], null_p[b]*null_tensor[a])
    return tests


def extremal_polynomial(nodes, weights, values, degree):
    midpoint = (nodes[0]+nodes[-1])/2
    width = (nodes[-1]-nodes[0])/2
    vander = np.vander((nodes-midpoint)/width, N=degree+1, increasing=True)
    q, r = np.linalg.qr(np.sqrt(weights)[:, None]*vander)
    eigenvalues, eigenvectors = np.linalg.eigh(q.T @ (values[:, None]*q))
    coeffs = np.linalg.solve(r, eigenvectors[:, -1])
    roots = midpoint + width*Polynomial(coeffs).roots()
    return eigenvalues[-1], roots


def moving_comparisons():
    mass = np.array([.13, .22, .41, .83, 1.36, 2.4, 3.9, 6., 8.5, 12., 16.])
    shear = np.array([.4, .2, 1., .8, .9, 1.8, .55, 2.1, .8, 1.2, 1.])
    h, tau = .85, 1.2
    values = (tau*mass)**2*kv(2, tau*mass)/2
    static_weights = shear*np.exp(-h*mass)/(2*mass)
    tests = 0
    for d in range(3):
        size = 2*d+2
        sharp, _ = extremal_polynomial(mass, static_weights, values, size)
        for k in (1.e-5, .1, .7, 2.2, 12.):
            energy = np.hypot(k, mass)
            weights = shear*np.exp(-h*energy)/(2*energy)
            moving, roots = extremal_polynomial(energy, weights, values, size)
            assert np.all(np.abs(roots.imag) < 1e-7)
            assert np.all(roots.real >= k)
            shell_roots = np.sqrt(roots.real**2-k*k)
            surrogate = np.prod(mass[:, None]-shell_roots, axis=1)
            reweighted = static_weights*surrogate**2
            root_comparison = np.dot(reweighted, values)/reweighted.sum()
            vector, _ = extremal_polynomial(energy, mass**2*weights, values, size-1)
            tensor, _ = extremal_polynomial(mass**2, mass**4*weights, values, d)
            assert moving <= root_comparison + 2e-11
            assert max(root_comparison, vector, tensor) <= sharp + 2e-11
            if k < 1.e-4:
                assert abs(moving-sharp) < 1e-8
            tests += 1
        print(f"Illustrative sharp rest residual for d={d}: {sharp:.10f}")
    return tests


def derivative_moment(power, derivatives, weight_power):
    """Integral of x^weight_power d^derivatives[x^power(1-x²)^8] on [-1,1]."""
    total = Fraction(0)
    for j in range(9):
        degree = power+2*j
        if degree < derivatives:
            continue
        exponent = degree-derivatives+weight_power
        if exponent % 2:
            continue
        coefficient = (-1)**j*comb(8, j)*factorial(degree)//factorial(degree-derivatives)
        total += Fraction(2*coefficient, exponent+1)
    return total


def charge_moment_checks():
    # i=x, j=y. Each component is an independent product of two bump polynomials.
    tests = 0
    for ax, ay, bx, by in ((0, 2, 1, 3), (4, 0, 2, 2), (1, 3, 0, 2), (2, 4, 3, 1)):
        for n in range(4):
            moment = Fraction(0)
            for j in range(n+1):
                dx, dy = 2*j, 2*(n-j)
                from_x = derivative_moment(ax, dx, 0)*derivative_moment(ay, dy+1, 1)
                from_y = derivative_moment(bx, dx+1, 0)*derivative_moment(by, dy, 1)
                moment += comb(n, j)*(from_x-from_y)
            expected = -derivative_moment(ax, 0, 0)*derivative_moment(ay, 0, 0) if n == 0 else 0
            assert moment == expected
            tests += 1
    return tests


def mass_notch_checks():
    # The first factor is the Fourier transform of two uniforms on [-2,2].
    u = np.concatenate(([0.], np.geomspace(1e-7, 1e2, 400)))
    triangle = np.sinc(2*u/np.pi)**2
    assert np.all(triangle*(1+u*u) <= 1+5e-15)
    tested = 0
    for notch in (np.array([.4, .8, 1.7]), np.array([1., 2., 4., 8.])):
        for m in (.09, .4, 1., 3., 12.):
            for k in (0., .5, 8.):
                energy = np.hypot(k, m)
                multiplier = np.prod((1-(m/notch)**2)*np.sinc(2*energy/(np.pi*notch))**2)
                bound = np.prod(np.abs((notch*notch-m*m)/(notch*notch+m*m)))
                assert abs(multiplier) <= bound + 1e-13
                tested += 1
    return tested


def boost_pair_checks():
    """Quarter-boost contour and spatial derivative on one massive rapidity orbit."""
    mass = 1.2
    nodes, weights = roots_legendre(720)

    def packet(z):
        return np.exp(-.55*z*z-.17j*mass*np.sinh(z))

    def integral(fn):
        return 7*np.dot(weights, fn(7*nodes))

    tested = 0
    for x in (.2, 1., 2.):
        def spatial(t):
            return np.conj(packet(t-1j*np.pi))*np.exp(-1j*x*mass*np.sinh(t))*packet(t)

        def thermal(t):
            return abs(packet(t-1j*np.pi/2))**2*np.exp(-x*mass*np.cosh(t))

        assert abs(integral(spatial)-integral(thermal)) < 1e-8
        spatial_derivative = integral(lambda t: -1j*mass*np.sinh(t)*spatial(t))
        heat_derivative = integral(lambda t: -mass*np.cosh(t)*thermal(t))
        assert abs(spatial_derivative-heat_derivative) < 1e-8
        tested += 2
    return tested


if __name__ == "__main__":
    print(f"Massive spin/polarization checks: {spin_checks()} (and one null ray)")
    print(f"Finite-degree moving/rest problems checked: {moving_comparisons()}")
    print(f"Exact compactly supported charge moment checks: {charge_moment_checks()}")
    print(f"Finite spectral notch comparisons: {mass_notch_checks()}")
    print(f"Rapidity-orbit quarter-boost and derivative tests: {boost_pair_checks()}")
