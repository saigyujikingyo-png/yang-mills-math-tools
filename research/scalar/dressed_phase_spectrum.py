"""Check localized angular sources and finite-momentum scalar spectral thresholds."""

from math import comb, factorial, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.special import gammaln, jv, logsumexp, roots_legendre


def angular_sources():
    angles = 2*np.pi*np.arange(160)/160
    radii = np.array([.13, .7, 1.9, 3.5])
    cosine = np.cos(angles[:, None]-angles[None, :])
    phases = np.exp(1j*radii[:, None, None]*cosine[None, :, :])
    sources = [
        (.3+.2j)*np.exp(1j*angles) + .8*np.exp(-2j*angles),
        .7j + (.9-.1j)*np.exp(2j*angles),
    ]
    pieces = []
    for output, (source, incoming) in enumerate(((0, -1), (0, 2), (1, 0), (1, -2)), start=1):
        projected = sum(np.exp(-1j*incoming*theta)*np.roll(sources[source], shift)
                        for shift, theta in enumerate(angles)) / len(angles)
        q = output-incoming
        multiplier = np.mean(phases*np.exp(-1j*q*angles)[None, None, :], axis=2)
        expected = (1j)**q*jv(q, radii[:, None])*np.exp(-1j*q*angles)[None, :]
        np.testing.assert_allclose(multiplier, expected, atol=2.e-15)
        component = multiplier*projected[None, :]
        rotated = np.roll(component, 9, axis=1)
        np.testing.assert_allclose(rotated, np.exp(1j*output*angles[9])*component, atol=2.e-15)
        pieces.append(component)
    pieces = np.stack(pieces)
    energy = np.sqrt(.47**2+radii**2)
    weight = (.5+radii)*np.exp(-.8*energy)
    gram = np.einsum('ira,jra,r->ij', np.conj(pieces), pieces, weight) / len(angles)
    off_diagonal = gram - np.diag(np.diag(gram))
    assert np.max(np.abs(off_diagonal)) < 1.e-15
    assert np.min(np.diag(gram).real) > 1.e-7
    coefficients = np.array([.5, .25j, .125, -.0625])
    combined = np.einsum('i,ira->ra', coefficients, pieces)
    direct = np.sum(np.abs(combined)**2*weight[:, None]) / len(angles)
    orthogonal = np.sum(np.diag(gram).real*np.abs(coefficients)**2)
    np.testing.assert_allclose(direct, orthogonal, rtol=1.e-12)
    z = np.linspace(.01, 1., 80)
    for q in range(-10, 11):
        lower = .75*(z/2.)**abs(q)/factorial(abs(q))
        assert np.all(abs(jv(q, z)) >= lower)
    print(f"Four tagged components: maximum off-diagonal Gram={np.max(abs(off_diagonal)):.2e}, "
          f"two evaluations of the positive-time norm={direct:.9f}, {orthogonal:.9f}")


def positive_nodes(low, high, order):
    nodes, weights = roots_legendre(order)
    return (low+high)/2 + (high-low)*nodes/2, weights*(high-low)/2


def radial_log_reading(times, edge, mass):
    """Positive radial shell measure in an open smooth momentum window."""
    width = .7
    x, dx = positive_nodes(0., sqrt(width), 200)
    p = edge+x**2
    upper = edge+width
    if edge:
        log_window = -.015/(p-edge) - .015/(upper-p)
    else:
        log_window = -.015/(upper**2-p**2)
    if mass is None:
        masses, dm = positive_nodes(0., 1., 180)
        mass_weights = dm*masses**2
    else:
        masses = np.array([mass, mass+.4, mass+1.2])
        mass_weights = np.array([1., .7, .3])
    energy = np.hypot(masses[:, None], p[None, :])
    log_spatial = np.log(dx*2*x*p**2) + log_window
    # A finite Euclidean time difference removes the vacuum and preserves spatial rotations.
    log_weights = (np.log(mass_weights)[:, None] + log_spatial[None, :]
                   - np.log(2*energy) + 2*np.log(-np.expm1(-energy)))
    return np.array([logsumexp(log_weights-t*energy) for t in times])


def thresholds():
    edge = .7
    times = np.array([1000., 2000., 4000., 8000.])
    for mass in (.47, None):
        low = radial_log_reading(times, 0., mass)
        high = radial_log_reading(times, edge, mass)
        slopes = -np.diff(high-low)/np.diff(times)
        threshold = 0. if mass is None else mass
        exact_slope = np.hypot(threshold, edge) - threshold
        recovered = (edge**2-slopes[-1]**2)/(2*slopes[-1])
        assert abs(slopes[-1]-exact_slope) < .002
        assert abs(recovered-threshold) < .004
        print(f"Two low-momentum windows, mass edge={threshold:g}: "
              f"last log-ratio slope={slopes[-1]:.7f}, limit={exact_slope:.7f}, "
              f"inverted estimate={recovered:.7f}")


def scalar_ratio():
    p, q = .31, .84
    mass, weights = positive_nodes(0., 1., 180)
    weights *= mass**2
    time = np.array([.2, 1.1, 6.5, 18.])

    def reading(momentum):
        energy = np.hypot(mass, momentum)
        return np.array([np.sum(weights*np.exp(-t*energy)/(2*energy)) for t in time])

    ratio = reading(q)/reading(p)
    bound = p/q*np.exp(-(q-p)*time)
    assert np.all((bound < ratio) & (ratio <= 1.))
    print(f"Gapless scalar spectral density, t={time[-1]:g}: "
          f"finite-time lower bound={bound[-1]:.8g}, actual ratio={ratio[-1]:.8g}")


def static_threshold():
    """Use the positive integral at high order and the alternating sum at low order."""
    time, u0, width = 1.2, .5, .4
    intervals = (0., .1, .5, 1., 2., 4., 9., 20., 60.)
    rules = [positive_nodes(a, b, 150) for a, b in zip(intervals, intervals[1:])]
    x = np.concatenate([nodes for nodes, _ in rules])
    dx = np.concatenate([weights for _, weights in rules])

    def log_coefficient(n, log_spectral_laplace):
        y = n*x
        positive_weight = .5*np.sqrt(n/(np.pi*x))*dx
        log_integrand = (np.log(positive_weight) - time**2/(4*y)
                         + log_spectral_laplace(y)
                         + n*(np.log(-np.expm1(-width*x))-u0*x))
        return n*np.log(n/width) - gammaln(n+1) + logsumexp(log_integrand)

    def predicted(mass):
        lam = u0 + mass**2
        return np.exp(1.-lam*np.log1p(width/lam)/width)/(lam+width)

    mass = .47
    atoms = np.array([mass**2, mass**2+.9])
    weights = np.array([1., .2])

    def massive_log_laplace(y):
        return -atoms[0]*y + np.log1p(weights[1]*np.exp(-(atoms[1]-atoms[0])*y))

    def atom_g(u):
        energy = np.sqrt(u+atoms)
        return np.sum(weights*np.exp(-time*energy)/(2*energy))

    for n in (1, 2, 3, 4):
        step = width/n
        numerator = sum((-1)**j*comb(n, j)*atom_g(u0+j*step) for j in range(n+1))
        alternating = numerator/(factorial(n)*step**n)
        np.testing.assert_allclose(alternating, np.exp(log_coefficient(n, massive_log_laplace)),
                                   rtol=1.e-10, atol=2.e-12)
        def atom_response(s):
            def single_kernel(u):
                energy = np.sqrt(u+s)
                return np.exp(-time*energy)/(2*energy)
            return (sum((-1)**j*comb(n, j)*single_kernel(u0+j*step) for j in range(n+1))
                    / single_kernel(u0))
        cutoff = mass**2 + .3
        measured = numerator/atom_g(u0)
        response_at_cut = atom_response(cutoff)
        lower = max(0., measured-response_at_cut)/(atom_response(0.)-response_at_cut)
        upper = min(1., measured/response_at_cut)
        light_weight = (weights[0]*np.exp(-time*np.sqrt(u0+atoms[0]))
                        /(2*np.sqrt(u0+atoms[0])*atom_g(u0)))
        assert lower <= light_weight <= upper

    # The last Laplace transform is from a positive density proportional to
    # s^(-3/2) exp[-1/(4s)-s]. It has spectral weight arbitrarily close to zero.
    models = (("two atoms", mass, massive_log_laplace, .003),
              ("soft continuum", 0., lambda y: -3*np.log1p(y), .012),
              ("exponentially thin threshold", 0., lambda y: 1.-np.sqrt(1.+y), .04))
    for name, threshold, log_laplace, tolerance in models:
        exact = predicted(threshold)
        estimates = [np.exp(log_coefficient(n, log_laplace)/n) for n in (100, 500, 4000)]
        assert abs(estimates[-1]/exact-1) < tolerance
        assert abs(estimates[-1]-exact) < abs(estimates[0]-exact)
        print(f"One-time momentum interval, {name}: orders 100, 500, 4000 = "
              + ", ".join(f"{value:.7f}" for value in estimates)
              + f", exact limiting root={exact:.7f}")


def stress_counterexample():
    samples = [(1., .2), (2., .55), (3., .2)]
    masses_squared = [.16, .95, 2.7]
    reference = .54
    extra = .64

    def spectral_integral(sample, x, amplitude):
        time, u = sample
        def integrand(energy):
            s = energy**2-u
            phase_space = np.sqrt(max(0., 1.-4*x/s))
            return np.exp(-time*energy)*amplitude(s)*phase_space
        value, _ = quad(integrand, np.sqrt(u+4*x), np.inf, epsabs=2.e-11, epsrel=4.e-12)
        return value/(8*np.pi**2)

    def trace(sample, x, improvement):
        return spectral_integral(sample, x, lambda s: (x+improvement*s)**2)

    def response(sample, x):
        return spectral_integral(sample, x, lambda s: x*s)

    matrix = np.array([[4*(response(sample, x)-response(sample, reference))
                        for x in masses_squared] for sample in samples])
    difference = [trace(sample, 0., .5)-trace(sample, extra, .5) for sample in samples]
    coeff = np.linalg.solve(matrix, difference)

    def model_readings(sample):
        massive = trace(sample, extra, .5)
        massless = trace(sample, 0., .5)
        for x, signed in zip(masses_squared, coeff):
            massive += trace(sample, x, signed) + trace(sample, reference, -signed)
            massless += trace(sample, x, -signed) + trace(sample, reference, signed)
        return massive, massless

    first, second = np.transpose([model_readings(sample) for sample in samples])
    np.testing.assert_allclose(first, second, rtol=2.e-11, atol=1.e-13)
    extra_point = model_readings((16., .02))
    assert abs(extra_point[0]/extra_point[1]-1.) > .01
    print(f"Seven scalar species, gapped and gapless stresses: relative difference at three "
          f"chosen points <= {np.max(np.abs(first/second-1.)):.2e}, "
          f"independent fourth point = {extra_point[0]:.7g}, {extra_point[1]:.7g}")


if __name__ == "__main__":
    angular_sources()
    thresholds()
    scalar_ratio()
    static_threshold()
    stress_counterexample()
