"""Positive complete-circle Wilson moments, transfer checks and archived chain readout."""

import csv
from fractions import Fraction
from math import comb, factorial, prod, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.stats import t as student

from scalar.matched_sample import chain_means
from scalar.periodic_sample import ratio_interval


def time_weights(size, order, spacing=1.):
    """Return the nonnegative kernel of the Matsubara divided difference."""
    if size < 1 or order < 0 or order > size // 2:
        raise ValueError("Need at least 2m points for positive order m")
    if order == 0:
        return np.ones(size)
    angles = 2 * np.pi * np.arange(size) / size
    q = (2 * np.sin(angles / 2) / spacing)**2
    weights = np.zeros(size)
    for n in range(order, size - order + 1):
        weights[n] = (2.**(order-1) * np.prod(np.cos(angles[:order])-np.cos(angles[n]))
                      / np.prod(q[order]-q[:order]))
    return weights


def check_finite():
    spacing, shift, band, buffer = .3, 2, 2, 1
    energies = np.array([0., .12, .73, 1.31])
    eigen = np.exp(-spacing * energies)
    rng = np.random.default_rng(4177)
    word = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    for period in (31, 32):
        partition = np.sum(eigen**period)
        for order in range(4):
            diff = order + 1
            width = band + diff*shift
            size = period - 2*width - 2*buffer
            block = (eigen[:, None]**shift-eigen[None, :]**shift)**diff * word
            def raw(n):
                return np.sum(eigen[:, None]**n * np.abs(block)**2
                              * eigen[None, :]**(period-2*width-n)) / partition
            values = np.array([.5*(raw(buffer+n)+raw(period-2*width-buffer-n))
                               for n in range(size)])
            q = (2/spacing*np.sin(np.pi*np.arange(order+1)/size))**2
            fourier = spacing * np.fft.rfft(values).real[:order+1]
            norm = spacing * time_weights(size, order, spacing) @ values
            divided = sum(fourier[j]/prod(np.delete(q-q[j], j))
                          for j in range(order+1))
            expected = 0.
            for i, j in zip(*np.triu_indices(len(eigen), 1)):
                energy = energies[j]-energies[i]
                weight = ((abs(word[i,j])**2+abs(word[j,i])**2)/2
                          * eigen[i]**(period-2*band) * np.exp(-buffer*spacing*energy)
                          / partition)
                y = (2/spacing*np.sinh(spacing*energy/2))**2
                expected += (weight * (-np.expm1(-shift*spacing*energy))**(2*diff)
                             * (-np.expm1(-size*spacing*energy))
                             * (2/spacing*np.sinh(spacing*energy))/np.prod(y+q))
            np.testing.assert_allclose([divided, norm], expected, rtol=2e-10, atol=4e-14)
    print("Odd/even thermal trace, nonsymmetric complex band and three matrix formulas passed.")


def check_limit():
    energies = np.array([.4, 1.7])
    masses = np.array([.3, 1.])
    for order in range(4):
        target = np.sum(2*masses*(-np.expm1(-energies))**(2*order+2)
                        /energies**(2*order+1))
        errors = []
        for length in (64., 256., 1024., 4096.):
            # A thermally visible soft weight may persist up to energy 1/L.
            e = np.append(energies, 1/length)
            mu = np.append(masses, .6)
            q = (2*np.pi*np.arange(order+1)/length)**2
            readout = np.sum(2*e*mu*(-np.expm1(-e))**(2*order+2)
                             * (-np.expm1(-length*e))/np.prod(e[:, None]**2+q, axis=1))
            errors.append(abs(readout-target))
        assert errors[-1] < 5e-4 and errors[-1] < errors[0]
        print(f"m={order} target={target:.10g}, error at L=4096 {errors[-1]:.3g}")


def check_short_list():
    nodes = [Fraction(1, 8), Fraction(1, 4), Fraction(1, 2), Fraction(5, 8)]
    soft, extra = Fraction(999, 1000), Fraction(1, 10000)
    coefficients = [prod((soft-b)/(a-b) for b in nodes if a != b) for a in nodes]
    adjusted = [1-extra*c for c in coefficients]
    assert min(adjusted) > 0
    for degree in range(len(nodes)):
        assert sum(x**degree for x in nodes) == (
            sum(w*x**degree for x, w in zip(nodes, adjusted)) + extra*soft**degree)
    print("Four identical exact moments with different spectral thresholds passed.")


def check_reused_differences():
    def uniform_sum(t, count, density):
        if t >= count:
            return float(not density)
        degree = count - int(density)
        return sum((-1)**j*comb(count, j)*(t-j)**degree
                   for j in range(int(t)+1))/factorial(degree)

    energy = .73
    f = -np.expm1(-energy)
    for order in range(3):
        n = 2*order
        target = 2*f**2/energy*(f/energy)**n
        first = sum(quad(lambda t: uniform_sum(t, n, False)*np.exp(-t*energy),
                         j, j+1)[0] for j in range(n))
        first = 2*f**2*(first+np.exp(-n*energy)/energy)
        compact = 2*f*sum(quad(lambda t: uniform_sum(t, n+1, True)*np.exp(-t*energy),
                               j, j+1)[0] for j in range(n+1))
        np.testing.assert_allclose([first, compact], target, rtol=1e-12)
    for energy in (1e-4, .6, np.arccosh(1+sqrt(2)), 3., 10.):
        c = np.cosh(energy)
        t = np.arange(8)
        correlator = np.exp(-energy*t)+np.exp(-energy*(8-t))
        delta = correlator-np.roll(correlator, -1)
        ratio = (delta[2]-3*delta[3])/(delta[1]+delta[2])
        np.testing.assert_allclose(ratio, (c-1)/(2*c*(c+1)), atol=3e-8)
        assert ratio <= 1.5-sqrt(2)+1e-12
    print("One-difference, compact-support quadratures and eight-step sharp bound passed.")


def archived(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    period = int(rows[0]["T"]) // int(rows[0]["b"])
    fields = [f"d{n}ww" for n in range(period//2)]
    differences = chain_means(rows, fields)
    antisymmetric = np.concatenate((differences, -differences[:, ::-1]), axis=1)
    moments = []
    for order in range(10):
        diff = order+1
        size = period-2*diff-2  # band zero, difference stride and buffer both one
        if size < max(1, 2*order):
            break
        values = np.array([sum((-1)**j*comb(2*diff-1, j)*antisymmetric[:, 1+n+j]
                               for j in range(2*diff)) for n in range(size)])
        moments.append(time_weights(size, order) @ values)
    np.testing.assert_allclose(moments[0], differences[:,1]+differences[:,2], atol=1e-16)
    if period == 8:
        np.testing.assert_allclose(moments[1], differences[:,2]-3*differences[:,3], atol=1e-16)
    def interval(x):
        half = student.ppf(.975, len(x)-1)*np.std(x, ddof=1)/sqrt(len(x))
        return (1e6*x.mean(), 1e6*half)
    return [interval(x) for x in moments], [ratio_interval(moments[0], x) for x in moments[1:]]


if __name__ == "__main__":
    check_finite()
    check_limit()
    check_short_list()
    check_reused_differences()
    base = Path(__file__).with_name("matched")
    for path in sorted(base.rglob("nt[468].csv")):
        moments, ratios = archived(path)
        print(path.relative_to(base),
              "A_m x1e6 ±t95", [(round(x, 3), round(h, 3)) for x,h in moments],
              "ratios", [[round(v,4) for v in triple] for triple in ratios])
