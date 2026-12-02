"""Fixed energy-window inequalities for the point stress and its scalar Gram residual."""

from fractions import Fraction
from math import ceil, exp, factorial, isqrt, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import gammainc, kv


def exp_step(mesh, scale):
    """Directed fixed-point endpoints for exp(-1/mesh), by alternating Taylor terms."""
    term = partial = Fraction(1)
    upper_step = None
    for j in range(1, 8):
        term *= Fraction(-1, mesh*j)
        partial += term
        if j == 6:
            upper_step = ceil(scale * partial)
    return (scale*partial).__floor__(), upper_step


def certified_denominator(mesh=4096, end=28):
    """A rational lower bound for D(1) from monotone upper/lower rectangle factors."""
    scale = 1 << 88
    lower_step, upper_step = exp_step(mesh, scale)
    lower_exp = upper_exp = scale
    sums = [0, 0, 0]
    for k in range(end*mesh):
        next_lower = lower_exp * lower_step // scale
        next_upper = (upper_exp * upper_step + scale-1) // scale
        if k >= mesh:
            left = k*k - mesh*mesh
            right = (k+1)**2 - mesh*mesh
            root_left = isqrt(left * scale**2) // mesh
            root_right = isqrt(right * scale**2) // mesh + 1
            sums[0] += next_lower * root_left
            sums[1] += upper_exp * root_right * right
            sums[2] += next_lower * root_left * left**2
        lower_exp, upper_exp = next_lower, next_upper
    j0, j1, j2 = (Fraction(value, scale**2 * mesh**(2*j+1))
                  for j, value in enumerate(sums))
    j1 += Fraction(upper_exp * (end**3 + 3*end**2 + 6*end + 6), scale)
    return j2 - j1*j1/j0


def certified_numerator(mesh=256):
    """Enclose 9*z^4*N(z,1) on every mass subinterval and every energy cell."""
    scale = 1 << 64
    _, upper_step = exp_step(mesh, scale)
    upper_exp = [scale]
    for _ in range(mesh):
        upper_exp.append((upper_exp[-1]*upper_step + scale - 1)//scale)
    largest = 0
    for j in range(mesh):
        # z <= (j+1)/mesh; N(z,1) <= N(j/mesh,1).
        cell_sum = 0
        for k in range(j, mesh):
            root_hi = isqrt(((k+1)**2-j*j) * scale**2)//mesh + 1
            cell_sum += upper_exp[k] * root_hi
        largest = max(largest, 9*(j+1)**4 * cell_sum)
    return Fraction(largest, mesh**5 * scale**2)


def moment(j, z):
    if z == 0:
        return float(factorial(2*j+1))
    coefficient = (1, 3, 15)[j]
    return coefficient * z**(j+1) * kv(j+1, z)


def truncated(j, z, x):
    if z >= x:
        return 0.
    return quad(lambda y: exp(-y) * (y*y-z*z)**(j+.5), z, x,
                epsabs=2e-13, epsrel=2e-12)[0]


def matrix_fraction(degrees, shifts):
    full = np.zeros((len(shifts), len(shifts)))
    low = np.zeros_like(full)
    for i, (u, t) in enumerate(zip(degrees, shifts)):
        for j, (v, h) in enumerate(zip(degrees, shifts)):
            shape, rate = 2+u+v, 1+t+h
            full[i, j] = factorial(shape-1) / rate**shape
            low[i, j] = full[i, j] * gammainc(shape, rate)
    return eigvalsh(low, full)[-1]


def multi_shell_checks():
    masses_squared = (.04, .5, 1.8, 6.)
    trace = (.3, .5, .2, .45)
    shear = (.01, 0., .15, .08)
    null = .08
    tests = 0
    for r in (.4, 1., 2.):
        for x in (.5, 1., 2.):
            # All Gram entries below carry a common omitted 1/(4*pi^2*r^2).
            trace_full = cross = trace_low = 0.
            energy_full = null*120/r**4
            energy_low = energy_full * gammainc(6, x)
            masswise_residual = 0.
            for s, rho, spin_two in zip(masses_squared, trace, shear):
                z = r*sqrt(s)
                j0, j1, j2 = (moment(j, z) for j in range(3))
                for j, expected in enumerate((j0, j1, j2)):
                    direct = quad(lambda y: exp(-y)*(y*y-z*z)**(j+.5),
                                  z, np.inf, epsabs=2e-12)[0]
                    assert abs(direct/expected - 1.) < 2e-9
                beta = rho/9 + 4*spin_two/3
                trace_full += rho*j0
                trace_low += rho*truncated(0, z, x)
                cross -= rho*j1/(3*z**2)
                energy_full += beta*j2/z**4
                energy_low += beta*truncated(2, z, x)/z**4
                masswise_residual += rho*(j2 - j1*j1/j0)/(9*z**4)
            residual = energy_full - cross**2/trace_full
            d = moment(2, x) - moment(1, x)**2 / moment(0, x)
            assert energy_low < gammainc(6, x)*energy_full
            assert trace_low < gammainc(2, x)*trace_full
            assert masswise_residual <= residual
            assert trace_low <= 2*x**6/(3*d) * masswise_residual
            tests += 1
    return tests


def descendant_projection_checks():
    masses_squared = np.array([.04, .5, 1.8, 6.])
    trace = np.array([.3, .5, .2, .45])
    powers = np.vander(masses_squared / max(masses_squared), increasing=True)
    tests = 0
    for r in (.4, 1., 2.):
        z = r*np.sqrt(masses_squared)
        j0 = np.array([moment(0, value) for value in z])
        j1 = np.array([moment(1, value) for value in z])
        weights = trace*j0
        shell_mean = -j1/(3*z**2*j0)
        # Orthogonalize the descendant functions for the shell-weighted inner product.
        q, _ = np.linalg.qr(np.sqrt(weights)[:, None]*powers)
        shell_target = np.sqrt(weights)*shell_mean
        predicted = np.cumsum((q.T @ shell_target)**2)
        assert np.all(np.diff(predicted) >= 0)
        assert np.isclose(predicted[-1], np.dot(shell_target, shell_target), rtol=1e-12)
        tests += 1
    return tests


if __name__ == "__main__":
    bound = certified_denominator()
    assert bound > Fraction(200, 3)
    ratio_bound = certified_numerator()/bound
    assert ratio_bound < Fraction(1, 500)
    e_partial = sum(Fraction(1, factorial(j)) for j in range(16))
    e_upper = e_partial + Fraction(17, 16*factorial(16))
    assert 1-Fraction(163, 60)/e_upper < Fraction(595, 1_000_000)
    print(f"Rational lower bound for D(1), rounded down to six decimals: "
          f"{(bound*1_000_000).__floor__()/1_000_000:.6f}")
    print(f"Rational upper bound for K(1), rounded up to seven decimals: "
          f"{ceil(ratio_bound*10_000_000)/10_000_000:.7f}")
    print(f"Stress fraction at rU=1 is bounded by {gammainc(6, 1):.10f}")
    print(f"Multi-shell Gram/variance checks: {multi_shell_checks()}")
    print(f"Trace-descendant projection checks: {descendant_projection_checks()}")
    print("Two time shifts at r=U=1, upper fractions for scalar, energy, joint Gram:")
    print(*(f"{matrix_fraction(p, t):.8f}"
            for p, t in (([0, 0], [0, 1]), ([2, 2], [0, 1]),
                         ([0, 0, 2, 2], [0, 1, 0, 1]))))
