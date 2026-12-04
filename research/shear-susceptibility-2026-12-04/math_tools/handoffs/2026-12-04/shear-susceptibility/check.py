"""Read-only checks for the joint endpoint/strip criterion and the thermal rate."""
from fractions import Fraction as F
from itertools import product
from math import cos, cosh, log, pi, sinh
from pathlib import Path
import runpy


def bridge_test():
    spins = list(product((-1, 1), repeat=2))
    persistence = (F(99, 100), F(2, 5))

    def transition(x, y):
        return ((1 + persistence[0] * x[0] * y[0]) *
                (1 + persistence[1] * x[1] * y[1]) / 4)

    paths = list(product(spins, repeat=3))
    weights = [transition(x, y) * transition(y, z) / 4 for x, y, z in paths]
    assert sum(weights) == 1

    def inner(f, g):
        return sum(w * a * b for w, a, b in zip(weights, f, g))

    def conditional(values, key):
        masses, sums = {}, {}
        keys = [key(x, y, z) for x, y, z in paths]
        for k, w, v in zip(keys, weights, values):
            masses[k] = masses.get(k, 0) + w
            sums[k] = sums.get(k, 0) + w * v
        return [sums[k] / masses[k] for k in keys]

    def diff(f, g):
        return [a - b for a, b in zip(f, g)]

    endpoint = lambda x, y, z: (x, z)
    past = lambda x, y, z: x
    old = lambda x, y, z: (x, z, y[1])
    spin = [y[0] for x, y, z in paths]
    past_prediction = conditional(spin, past)
    residual = diff(spin, conditional(spin, endpoint))
    assert 1 - inner(past_prediction, past_prediction) == F(199, 10000)
    assert inner(residual, residual) == F(199, 19801)

    trial = [y[0] + y[1] * y[0] for x, y, z in paths]
    corrector = [y[0] + z[1] * y[0] for x, y, z in paths]
    remainder = diff(trial, diff(corrector, conditional(corrector, old)))
    cost = inner(remainder, remainder)
    old_trial = conditional(trial, old)
    assert cost >= inner(old_trial, old_trial)
    rows = 0
    for a, b in product(range(-2, 3), repeat=2):
        wave = [a * y[0] + b * y[1] for x, y, z in paths]
        early = inner(wave, wave)
        pred = conditional(wave, past)
        loss = early - inner(pred, pred)
        innovation = diff(wave, conditional(wave, old))
        actual = inner(innovation, innovation)
        assert loss >= actual
        for t, ruler in product((F(1, 4), F(1, 2), F(3, 4)), (F(-1), F(0), F(2, 3))):
            row = (2 * ruler * inner(wave, trial) - ruler**2 * inner(trial, trial)
                   - t * early - (1 / t - 1) * ruler**2 * cost)
            assert row <= (1 - t) * actual
            rows += 1
    return rows


def cube_control():
    # Coefficients of 108 beta² - (4+6 beta)(3+12 beta) at beta=2+x.
    assert (36 * 4 - 66 * 2 - 12, 144 - 66, 36) == (0, 78, 36)
    assert 36**2 * (2 * 216) == 559872 < 768**2
    assert 4 * 559872 == 2239488
    for n in (4, 6, 8):
        active = {(0, 0, 0, 0, 0), (0, 1, 1, 0, 0)}
        def step(site, axis):
            moved = list(site)
            moved[axis] = (moved[axis] + 1) % n
            return tuple(moved)
        for site in product(range(n), repeat=4):
            for i in range(4):
                for j in range(i+1, 4):
                    face = {site+(i,), step(site,i)+(j,), step(site,j)+(i,), site+(j,)}
                    assert len(face & active) <= 1
    print("central cube heat-bath geometry and both relative constants verified")


def thermal_test():
    rows = 0
    for size in (8, 12, 24, 48):
        for s in (F(1, 100), F(3, 5), F(99, 100), F(1)):
            w = [(s**j + s**(size-j)) / (1 + s**size) for j in range(size)]
            assert w[0] - w[2] <= (1 / s - s) * (1 - s**size) / (1 + s**size)
            for j in range(2, size, 2):
                assert w[j] >= w[2]**(j//2)
                rows += 1
    return rows


def fourier_test():
    rows = 0
    for half in (2, 3, 4, 7, 16):
        for s in (0.11, 0.55, 0.93, 0.997):
            n = 2 * half
            vals = [s**r + s**(n-r) for r in range(n)]
            modes = [sum(v * cos(pi * r * j / half) for r, v in enumerate(vals))
                     for j in range(half + 1)]
            diam = n * vals[half]
            denom = modes[0] - modes[half]
            zeta = -log(s)
            assert abs(diam / denom - half * sinh(zeta) / sinh(half*zeta)) < 3e-12
            for j in range(1, half):
                angle = pi * j / n
                ratio = cos(angle)**2 * (cosh(zeta)-1) / (cosh(zeta)-cos(2*angle))
                numer = modes[j] - modes[half]
                assert abs(numer / denom - ratio) < 3e-12
                for t in (0.2, 1.0, 5.0, 13.0):
                    bound = (sinh(t) / t * diam
                             + (1 + (pi * j / t)**2) / cos(angle)**2 * numer)
                    assert -1e-10 <= numer <= denom + 1e-10
                    assert denom <= bound + 1e-9
                    rows += 1
    return rows


if __name__ == "__main__":
    cube_control()
    print("rational joint conditioning rows", bridge_test())
    print("rational finite thermal interpolation rows", thermal_test())
    print("finite Fourier evaluations of the analytic comparison", fourier_test())
    baseline = Path(__file__).resolve().parents[1] / "spatial-prediction" / "check.py"
    reference = runpy.run_path(str(baseline))["affinity_reference"]()
    print("stage 265 joint upper / per-chord budget", reference)

