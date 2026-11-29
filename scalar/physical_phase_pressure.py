"""确定性检查横向四块、两壳卷积、单点质量检验和偶 Fock 空间的盒压。"""

from math import exp, log, log1p, pi, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def shell_kernel(total_mass, s, u):
    m, n = sqrt(s), sqrt(u)
    if m + n >= total_mass:
        return 0.0
    return sqrt((1 - ((m+n)/total_mass)**2) * (1 - ((m-n)/total_mass)**2))


def verify_radial_measure(m, n, lower, upper):
    def energy(p):
        return sqrt(p*p + m*m) + sqrt(p*p + n*n)

    def radius(value):
        return 0.0 if value <= m+n else brentq(lambda p: energy(p) - value, 0, value)

    def radial(p):
        return pi*p*p/(sqrt(p*p+m*m)*sqrt(p*p+n*n))

    radial_mass = quad(radial, radius(lower), radius(upper), epsabs=1e-12)[0]
    positive_lower = max(lower, m+n)
    spectral_mass = 0.0
    if positive_lower < upper:
        spectral_mass = pi/2 * quad(lambda x: shell_kernel(x, m*m, n*n),
                                    positive_lower, upper, epsabs=1e-12)[0]
    assert abs(radial_mass-spectral_mass) < 2e-11
    return radial_mass


def scalar_pair_test(total_mass, masses, weights):
    return sum(wa*wb*shell_kernel(total_mass, a*a, b*b)
               for a, wa in zip(masses, weights) for b, wb in zip(masses, weights))


def inverse_moment_check(masses, weights):
    # v=1/M keeps the integration range finite, even when M is unbounded.
    def integrand(v):
        return v**7 * scalar_pair_test(1/v, masses, weights)

    thresholds = sorted({1/(m+n) for m in masses for n in masses})
    integral = quad(integrand, 0, thresholds[-1], points=thresholds[:-1],
                    epsabs=1e-12, epsrel=1e-11)[0]
    bound = sum(w/m**4 for m, w in zip(masses, weights))**2 / 5040
    assert integral <= bound*(1+1e-11)
    return integral/bound


def free_four_point(r, a=.6, b=.9, time=.5, offset=.35):
    def delta(t, x):
        return 1/(4*pi*pi*(t*t+x*x))

    factored = delta(2*a+time, offset) * delta(2*b+time, offset)
    four = (factored + delta(a-b, r)**2
            + delta(a+b+time, r+offset) * delta(a+b+time, r-offset))
    return factored, four


def even_box_vacuum(cutoff=16):
    coords = np.arange(1, cutoff+1, dtype=float)
    squared = coords[:, None]**2 + coords[None, :]**2
    log_z = log_twisted = 0.
    for x in coords:
        q = np.exp(-pi*np.sqrt(x*x+squared))  # beta/L = 1, Dirichlet box
        log_z -= np.log1p(-q).sum()
        log_twisted -= np.log1p(q).sum()
    log_even = np.logaddexp(log_z, log_twisted) - log(2)
    z_min = exp(-pi*sqrt(3))
    r = exp(-pi/sqrt(3))
    tail = 3*r**(cutoff+3)/(1-r)**3/(1-z_min)
    return exp(-log_even), tail


if __name__ == "__main__":
    for pair in ((0., 0.), (0., .7), (.4, .9)):
        print(f"two-shell radial mass, m={pair[0]}, n={pair[1]}: "
              f"{verify_radial_measure(*pair, .8, 2.5):.12g}")
    for r in (4., 16., 64.):
        target, raw = free_four_point(r)
        print(f"R={r:2g}, Gaussian four-block excess times R^4 = {(raw-target)*r**4:.12g}")
    target, raw = free_four_point(64)
    assert abs((raw-target)*64**4 - 1/(8*pi**4)) < 3e-6
    masses = [1.] + [2.**(-j) for j in range(1, 65)]
    weights = [1-1e-6] + [1e-6*2.**(-j) for j in range(1, 65)]
    m_probe, lower = .4, .12
    value = scalar_pair_test(m_probe, masses, weights)
    small_weight = sum(w for m, w in zip(masses, weights) if m <= lower)
    bound = sqrt(1-4*lower**2/m_probe**2) * small_weight**2
    assert 0 < bound <= value < 1e-12
    print(f"weak soft spectrum: bound={bound:.12g}, J({m_probe:g})={value:.12g}")
    assert scalar_pair_test(.8, [.4, 1.], [.9, .1]) == 0
    physical_bound = sqrt(3)/(2*1023**2)
    print(f"UV trace test lower bound at 4L: {physical_bound:.12g}")
    atom_ratio = inverse_moment_check([.7], [1.])
    mixed_ratio = inverse_moment_check([.45, .8, 1.4], [.2, .3, .5])
    assert abs(atom_ratio-1) < 2e-11 and mixed_ratio < 1
    print(f"inverse moment / sharp bound: single mass={atom_ratio:.12g}, "
          f"three masses={mixed_ratio:.12g}")
    p0, error = even_box_vacuum()
    assert error < 1e-14 and .999 < p0 < 1
    thermal = quad(lambda x: -x*x*log1p(-exp(-x)), 0, 90)[0] / (2*pi*pi)
    assert abs(thermal-pi*pi/90) < 3e-12
    print(f"even massless box, beta/L=1: p0={p0:.12g}, truncation bound={error:.3g}")
    print(f"infinite-volume beta^4 pressure={thermal:.12g}")
