"""Two-slice registration and the signed thermal filter for a massive real scalar."""

import argparse
import json
from math import exp, expm1, factorial, floor, log, log1p, pi, sqrt
from pathlib import Path

import numpy as np


def cube_indices(radius):
    line = np.arange(-radius, radius + 1)
    return np.stack(np.meshgrid(line, line, line, indexing="ij"), axis=-1).reshape(-1, 3)


def cosets(d):
    return [(i, j) for i in range(d) for j in range(d)]


def dispersion(indices, period, mass, spacing=None):
    p = 2*pi * indices / period
    if spacing is not None:
        p = (2/spacing) * np.sin(p*spacing/2)
    return np.sqrt(mass*mass + np.sum(p*p, axis=1))


def covariances(omega, period, width, phase):
    """Whitened same-time variance and oriented two-time covariance on a twisted circle."""
    z = np.exp(-period * omega)
    unit = np.exp(1j * phase)
    denom = 1-z*unit
    same = (1-z*z)/abs(denom)**2
    cross = np.exp(-width*omega)/denom + np.exp(-(period-width)*omega)/unit/denom.conj()
    # Independently invert the two-arc harmonic-oscillator precision.
    diagonal = 1/np.tanh(width*omega) + 1/np.tanh((period-width)*omega)
    offdiag = 1/np.sinh(width*omega) + unit.conj()/np.sinh((period-width)*omega)
    precision_det = diagonal**2-abs(offdiag)**2
    np.testing.assert_allclose(same, 2*diagonal/precision_det, atol=4e-13, rtol=3e-13)
    np.testing.assert_allclose(cross, 2*offdiag/precision_det, atol=4e-13, rtol=3e-13)
    return same, cross


def registration(d, mass, width, step=1.):
    """Deterministic Chernoff union bound, including every possible net twist and rival."""
    assert d % 2 == 1
    period = d*step
    h = cube_indices(d//2)
    omega = dispersion(h, period, mass)
    shifts = cosets(d)
    phase = (2*pi/d)*np.array(shifts)@h[:, :2].T
    diff = 1-np.exp(1j*phase[1:])
    np.testing.assert_allclose(diff.sum(axis=1), d**3, atol=2e-10, rtol=3e-13)
    op_bound = 2 / np.tanh(mass*period/2)
    alpha = .47 / op_bound
    worst_error, smallest_signal = -1., float("inf")
    for eta_phase in phase:
        same, cross = covariances(omega, period, width, eta_phase)
        mean_components = (cross*diff.conj()).real
        signal = mean_components.mean(axis=1)
        smallest_signal = min(smallest_signal, float(min(signal)))
        # det(I+2 alpha Sigma A) in the real Fourier representation; p and -p
        # are the two conjugate factors, not two independent complex oscillators.
        quad = (same**2 - abs(cross)**2) * abs(diff)**2
        factors = 1 + 2*alpha*mean_components - alpha**2*quad
        assert np.min(factors) > 0
        union = np.exp(-.5*np.log(factors).sum(axis=1)).sum()
        worst_error = max(worst_error, float(min(1., union)))
    b = (exp(-mass*(period-width)) + exp(-mass*(period+width))) / -expm1(-mass*period)
    signal_floor = max(0., exp(-width*sqrt(mass*mass+3*(pi/step)**2))-2*b)
    assert smallest_signal > signal_floor-1e-12
    if abs(period / width-round(period / width)) > 1e-12:
        raise ValueError("The short-arc numerical comparison uses a divisible circle")
    blocks = round(period/width)
    bound_on_product = max(0., 1-2*blocks*worst_error)
    return dict(d=d, period=period, real_coordinates=d**3, all_twists=len(shifts),
                block_count=blocks, min_signal=smallest_signal,
                elementary_signal_lower=signal_floor, chernoff_alpha=alpha,
                worst_twist_union_upper=worst_error, product_lower=bound_on_product)


def single_mode_checks():
    # Explicit real 4x4 Gaussian determinant for a nontrivial twist and rival.
    omega = np.array([1.3])
    s, c = covariances(omega, 5., .4, np.array([1.17]))
    def real_matrix(z):
        return np.array([[z.real, -z.imag], [z.imag, z.real]])
    variance = s[0]*np.eye(2)
    C = real_matrix(c[0])
    sigma = np.block([[variance, C], [C.T, variance]])
    d = 1-np.exp(.73j)
    D = real_matrix(d)
    zero = np.zeros((2, 2))
    a = np.block([[zero, D], [D.T, zero]])/2
    alpha = .13
    real_det = np.linalg.det(np.eye(4)+2*alpha*sigma@a)
    spectral = 1+2*alpha*(c[0]*d.conjugate()).real-alpha**2*(s[0]**2-abs(c[0])**2)*abs(d)**2
    np.testing.assert_allclose(real_det, spectral**2, atol=4e-15)
    np.testing.assert_allclose(np.trace(sigma@a), 2*(c[0]*d.conjugate()).real, atol=1e-15)
    # Space-spacing first, with the same fixed physical Fourier coordinates.
    h = cube_indices(2)
    exact = dispersion(h, 5, .8)
    errors = [max(abs(dispersion(h,5,.8,1/n)-exact)) for n in (3, 9, 27)]
    assert errors[0] > 8*errors[1] > 64*errors[2]
    even_trace_ratios = {}
    for d in (4, 6, 8):
        even_band = cube_indices(d//2)
        angles = (2*pi/d)*np.array(cosets(d)[1:])@even_band[:, :2].T
        traces = np.exp(1j*angles).mean(axis=1)
        largest = float(np.max(abs(traces)))
        np.testing.assert_allclose(largest, 1/(d+1), atol=2e-15, rtol=0)
        even_trace_ratios[d] = largest
    return dict(gaussian_determinant_error=abs(real_det-spectral**2),
                spatial_dispersion_errors=list(map(float, errors)),
                even_group_maximum_trace_ratio=even_trace_ratios)


def omitted_intensity(period, duration, mass, radius, cycles):
    first = radius + 1
    scale = 2*pi/period
    energy = sqrt(mass**2+(scale*first)**2)
    slope = scale**2*first/energy
    r = exp(-duration*slope)
    geometric = 1/(1-r)
    shells = ((24*first**2+2)*geometric + 48*first*r*geometric**2
              +24*r*(1+r)*geometric**3)
    first_missing = exp(-duration*energy)*shells
    z = exp(-duration*mass)
    all_large_momenta = first_missing/(1-z)
    all_large_cycles = (2*radius+1)**3*z**(cycles+1)/((cycles+1)*(1-z))
    return all_large_momenta+all_large_cycles


def after_linear(log_trace):
    # exp(x)-1-x, evaluated without dropping the quadratic contribution.
    if abs(log_trace) < 1e-3:
        return log_trace**2 * (.5 + log_trace*(1/6 + log_trace*(1/24+log_trace/120)))
    return expm1(log_trace)-log_trace


def thermal(d, duration, mass, step=1., radius=24, cycles=12):
    """Vacuum-normalized five traces and a positive convolution check of their difference."""
    period = d*step
    h = cube_indices(radius)
    weights = np.exp(-duration*dispersion(h, period, mass))
    alpha = np.zeros(d*d)
    for n in range(1, cycles+1):
        shifts = (n*h[:, :2]) % d
        bins = d*shifts[:, 0]+shifts[:, 1]
        alpha += np.bincount(bins, weights=weights**n/n, minlength=d*d)
    alpha = alpha.reshape(d, d)
    angle = 2*pi*np.arange(d)/d
    sx = np.sin(angle/2)**2
    neg = sx[:, None]**2 * sx[None, :]
    pos = (1-sx[:, None])**2 * (1-sx[None, :])
    characters = [(0,0), (1,0), (2,0), (1,1), (2,1)]
    coef = np.array([3., 7., 1., 4., 1.])/16
    signs = np.array([1., -1., 1., 1., -1.])
    logs = np.array([(alpha*np.cos(i*angle[:, None]+j*angle[None, :])).sum()
                     for i,j in characters])
    log_w = log1p(float(coef @ np.expm1(logs)))
    numerator = (alpha*neg).sum() + (coef*signs) @ np.array([after_linear(x) for x in logs])
    u = numerator*exp(-log_w)
    # Compound Poisson expansion with positive mode weights. Check the sum of
    # absolute contributions against the five projected traces and the vacuum term.
    total = alpha.sum()
    jump_cf = np.fft.fft2(alpha/total)
    positive_n, positive_w_increment = 0., 0.
    terms = 24
    for n in range(1, terms+1):
        # The exact one-jump distribution may have tiny physical weight far
        # from zero. An unnecessary FFT there would leak roundoff into the filter.
        law = alpha/total if n == 1 else np.fft.ifft2(jump_cf**n).real
        assert law.min() >= -2e-14
        convolution = np.maximum(law, 0.)
        term = total**n/factorial(n)
        positive_n += term*np.sum(convolution*neg)
        positive_w_increment += term*np.sum(convolution*pos)
    series_tail = exp(total)*total**(terms+1)/factorial(terms+1)
    assert series_tail < 1e-11*numerator
    np.testing.assert_allclose(numerator, positive_n, rtol=5e-11, atol=0)
    np.testing.assert_allclose(expm1(log_w), positive_w_increment, rtol=1e-12, atol=0)
    linear, direct_linear = (alpha*neg).sum(), (coef*signs) @ logs
    np.testing.assert_allclose(linear, direct_linear, rtol=5e-8, atol=0)
    delta = omitted_intensity(period, duration, mass, radius, cycles)
    err = exp(total+delta)*(1+u)*delta
    pt_energy = sqrt(mass**2+2*(2*pi/period)**2)
    lower_particle = exp(-duration*pt_energy)*np.sin(pi/d)**6
    assert numerator > lower_particle and u>0
    return dict(period=period, duration=duration, u=u, log_w=log_w,
                projected_exponent=-log(u)/period, one_particle_term=lower_particle,
                missing_cycle_and_mode_intensity=delta, relative_error_from_truncation=err/u,
                relative_character_check=abs(numerator-positive_n)/numerator,
                relative_first_cycle_character_check=abs(linear-direct_linear)/linear)


def compare(d, mass, start_fraction, widths):
    end = thermal(d, d, mass)
    pairs = []
    for width in widths:
        count = floor((1-start_fraction)*d/(2*width) + 1e-10)
        early = thermal(d, d-2*count*width, mass)
        log_k_squared = early["log_w"]-end["log_w"]
        log_low = max(log(end["u"]), -count*log(4))
        log_upper = min(0., 2*log1p(count/2)+max(log(end["u"]), log_k_squared-count*log(4)))
        pairs.append(dict(width=width, count=count, initial_circle=early["duration"],
                          log_initial_heat_ratio=log_k_squared,
                          inherited_rate_bracket=[-log_upper/d,-log_low/d],
                          limiting_inherited_rate=min(mass,(1-start_fraction)*log(2)/width)))
    return dict(d=d, terminal=end, paired=pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    mass, step, width, theta = .8, 1., .25, .5
    result = dict(mass=mass, step=step, registration_width=width, theta=theta,
                  checks=single_mode_checks(),
                  registration=[registration(d,mass,width,step) for d in (3,5,7,9)],
                  thermal_and_signed=[compare(d,mass,theta,(width,1.)) for d in (9,17,33,65)])
    raw = json.dumps(result, indent=2, allow_nan=False)+"\n"
    if args.output:
        args.output.write_text(raw)
    else:
        print(raw, end="")


if __name__ == "__main__":
    main()
