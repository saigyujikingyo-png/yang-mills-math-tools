"""Independent finite-circle Fourier, shear inverse-moment, and mass-window checks."""

from argparse import ArgumentParser
from hashlib import sha256
from math import exp, expm1, log1p, pi
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import kv, logsumexp
from scipy.stats import t as student_t


def finite_circle_checks():
    # Equal eigenvalues include thermal transitions of zero energy difference.
    eigenvalues = np.array([1., .88, .88, .62, .25])
    a, period, width, buffer = .18, 61, 2, 3
    end = period-2*width
    count = end-2*buffer
    raw = np.random.default_rng(49).normal(size=(5, 5))
    source = (raw+raw.T)/2
    z = sum(eigenvalues**period)
    e_left = eigenvalues[:, None]
    e_right = eigenvalues[None, :]
    pair = source**2/z
    time = np.array([np.sum(pair*e_left**n*e_right**(end-n))
                     for n in range(buffer, buffer+count)])
    energy_difference = np.abs(np.log(e_left/e_right))/a
    near_weight = pair*e_left**buffer*e_right**(end-buffer)
    numerator = (a*np.sinh(a*energy_difference)
                 *np.tanh(a*count*energy_difference/2)*near_weight)
    base = np.cosh(a*energy_difference)-1
    values = []
    for j in range(1, 13):
        angle = 2*pi*j/count
        node = 1-np.cos(angle)
        fourier = a*np.dot(np.cos(angle*np.arange(count)), time)
        direct = np.sum(numerator/(base+node))
        assert abs(direct-fourier) < 2e-12
        values.append((node, fourier))
    for j in range(len(values)-2):
        (x, u), (y, v), (z, w) = values[j:j+3]
        difference = ((u-v)/(y-x)-(v-w)/(z-y))/(z-x)
        product = np.sum(numerator/((base+x)*(base+y)*(base+z)))
        assert np.isclose(difference, product, atol=2e-11, rtol=5e-11)
    return len(values)


def spatial_difference_over_k4(k, mass, h):
    s = mass**2
    w0 = exp(-h*mass)/(2*mass)
    if k < 1e-4*mass:
        # The limit is six times the second t derivative of w_h(s,t) at zero.
        return 6*exp(-h*mass)*(h*h/mass**3+3*h/mass**4+3/mass**5)/8

    def ratio_minus_one(q):
        energy = np.hypot(mass, q)
        shift = -h*q*q/(energy+mass)-.5*log1p(q*q/s)
        return expm1(shift)

    return w0*(ratio_minus_one(2*k)-4*ratio_minus_one(k))/k**4


def spatial_checks():
    tests = 0
    for h in (.3, 1.3, 2.1):
        for mass in (.24, .95, 2.2):
            integrated = quad(spatial_difference_over_k4, 0., np.inf,
                              args=(mass, h), epsrel=3e-8)[0]
            target = (4/3)*(.5*(h*mass)**2*kv(2, h*mass))/mass**4
            assert np.isclose(integrated, target, rtol=1e-7)
            ratios = [spatial_difference_over_k4(q, mass, h)
                      for q in (.025, .14, .4, .91)]
            assert all(x > y > 0 for x, y in zip(ratios, ratios[1:]))
            tests += 1
    return tests


def window_and_radius_checks():
    masses = np.array([.25, .46, .88, 1.6, 2.4, 4.7])
    s = masses**2
    sigma = np.array([.03, .12, .24, .8, 1.15, 2.4])
    rho = np.array([.05, .1, .19, .35, .7, 1.6])
    beta = rho/9 + 4*sigma/3
    null = .02
    tests = 0
    for h in (.5, 1.35):
        tilt = np.exp(-h*masses)
        for q in (.26, .65, 1.1, 2.2):
            S = q*q
            upper = []
            for measure in (rho, sigma):
                weight = tilt*measure/s**2
                ih = sum(weight)
                f = s*s/((s+q*q)*(s+4*q*q))
                kh = np.dot(weight, f)
                low = sum(weight[s <= S])
                assert max(0, ih-10*kh)-1e-12 <= low <= (ih-kh)*10/9+1e-12
                upper.append(ih-kh)
            point = null + np.sum(np.maximum(0, 1-s/q**2)**2.5*beta/s**2)
            measured_null = null+np.sum(q/np.hypot(q, masses)
                                        *np.exp(-h*(np.hypot(q, masses)-q))*beta/s**2)
            budget = measured_null + exp(h*q)*10/9*(upper[0]/9+4*upper[1]/3)
            assert point <= budget
            tests += 1
        nodes = [.2, .7, 1.7]
        response = np.array([np.sum(tilt*sigma/(s+t)) for t in nodes])
        slopes = -np.diff(response)/np.diff(nodes)
        ratio = slopes[0]/slopes[1]
        assert ratio > 1 and s[0] < (nodes[2]-ratio*nodes[0])/(ratio-1)
        t0 = .75
        log_weight = np.log(tilt*sigma)
        exact_rate = 1/(s[0]+t0)
        measured = exp(logsumexp(log_weight-2001*np.log(s+t0))/2000)
        assert abs(measured/exact_rate-1) < .003
    return tests


def archived_shape_response():
    archive = Path(__file__).with_name('shear_wilson_archive_data')
    checksums = {name: digest for digest, name in
                 (line.split() for line in (archive/'SHA256SUMS').read_text().splitlines())}
    critical = student_t.ppf(1-.05/9, 11)
    for length in (12, 24, 16):
        step = 2 if length == 24 else 1
        physical = length//step
        count = physical-4
        ell = np.arange(count)
        angles = 2*pi*np.arange(1, 4)/count
        nodes = 1-np.cos(angles)
        cosine = np.cos(angles[:, None]*ell)
        chains = []
        configs = 0
        max_error = 0.
        for chain in range(12):
            file = archive/f'L{length}_chain{chain:02d}.npz'
            assert sha256(file.read_bytes()).hexdigest() == checksums[file.name]
            with np.load(file) as data:
                parts = data['parts']
            electric, spatial = parts[:, :, 0], parts[:, :, 1]
            shear = electric+(spatial+np.roll(spatial, -step, axis=-1))/2
            configs += len(shear)
            correlations = np.stack([
                physical**3*np.mean(shear*np.roll(shear, -(2+lag)*step, axis=-1), axis=(1, 2, 3))
                for lag in ell], axis=1)
            power = abs(np.fft.rfft(shear, axis=-1))**2
            circular = np.fft.irfft(power, n=length, axis=-1)/length
            fft_values = physical**3*circular[..., ((2+ell)*step) % length].mean(axis=(1, 2))
            max_error = max(max_error, float(np.max(abs(fft_values-correlations))))
            spectral = correlations @ cosine.T
            slopes = -np.diff(spectral, axis=1)/np.diff(nodes)
            chains.append(np.column_stack([spectral[:, 0], slopes[:, 0], slopes[:, 0]-slopes[:, 1]]))
        assert max_error < 1e-12
        observed = np.array(chains)
        chain_values = observed.mean(axis=1)
        avg = 1e3*chain_values.mean(axis=0)
        se = 1e3*chain_values.std(axis=0, ddof=1)/np.sqrt(len(chain_values))
        print(f'Archived L={length} ({configs} configurations), S1, slope12, slope12-slope23:')
        print('1000 x mean:', np.round(avg, 5))
        print('1000 x SE:  ', np.round(se, 5))
        print('1000 x simultaneous working lower:', np.round(avg-critical*se, 5))
        if length == 12:
            probe = observed[:, :, 2]
            short = np.array([j % 4 in (0, 1) for j in range(12)])
            for label, pairs in (
                ('cold / hot', (probe[::2], probe[1::2])),
                ('512 / 768 warmup sweeps', (probe[short], probe[~short])),
                ('first / last half', (probe[:, :probe.shape[1]//2], probe[:, probe.shape[1]//2:]))):
                print(label, *(round(1e3*x.mean(), 5) for x in pairs))
            print('Positive chain means:', np.count_nonzero(chain_values[:, 2] > 0))
            print('Two-sided simultaneous upper:', avg[2]+student_t.ppf(1-.05/18, 11)*se[2])
        print('Time-domain / original-circle FFT maximum absolute difference:', max_error)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--archive', action='store_true',
                        help='Also replay the three frequency probes on all stored Wilson chains.')
    args = parser.parse_args()
    print(f"Finite-circle Hessian modes checked: {finite_circle_checks()}")
    print(f"Independent spatial shear shell integrals: {spatial_checks()}")
    print(f"Window, null, and stationary-response budgets: {window_and_radius_checks()}")
    if args.archive:
        archived_shape_response()
