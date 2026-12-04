"""Numerical free-field checks, separate from the rational certificates in check.py."""
import mpmath as mp
import numpy as np


def mixture():
    mp.mp.dps = 55
    time = 64
    def raw(z, mass):
        values = []
        for j, coeff in enumerate((1, -2, 1)):
            radius = mp.sqrt((time + j)**2 + z*z)
            value = radius**-8 if mass == 0 else mp.besselk(2, radius)**2 / (4 * radius**4)
            values.append(coeff * value)
        return sum(values)

    light = [raw(j, 0) for j in range(3)]
    heavy = [raw(j, 1) for j in range(3)]
    total = [a + 10**60 * b for a, b in zip(light, heavy)]
    def residual(f):
        return time**2 * (1 - 2*f[1]**2 / (f[0] * (f[0] + f[2])))

    values = [residual(f) for f in (light, heavy, total)]
    assert 0 < values[0] < mp.mpf(".03") and values[2] > 2
    assert abs(values[1] - values[2]) < mp.mpf("1e-8")
    print("t=64, t^2 e2, light / heavy / actual total stress:", *(mp.nstr(v, 14) for v in values))


def lattice(time, num):
    # Integrate each one-particle factor on a common p*sqrt(t) grid.
    # The t>=64 grid retains [-10,10] per component in this variable.
    grid = np.linspace(-10, 10, num) / np.sqrt(time)
    p1, p2, p3 = np.ix_(grid, grid, grid)
    energy = np.arccosh(np.cosh(1.) + (1 - np.cos(p1)) + (1 - np.cos(p2)) + (1 - np.cos(p3)))
    base = np.sin(p1)**2 * np.exp(-time * (energy - 1)) / np.sinh(energy)
    f = []
    for z in (0, 1, 2):
        cos_z = np.cos(z * p3)
        corr = [np.sum(cos_z * base * np.exp(-j * energy))**2 for j in (0, 1, 2)]
        f.append(corr[0] - 2 * corr[1] + corr[2])
    return time**2 * (1 - 2*f[1]**2 / (f[0] * (f[0] + f[2])))


if __name__ == "__main__":
    mixture()
    kinetic = 2 * np.sinh(1.)**2
    for time in (64, 256, 1024):
        first = lattice(time, 71)
        second = lattice(time, 93)
        assert abs(first - second) < 3e-7
        print(f"hypercubic Gaussian, a=M=R=b=1, t={time}, t^2 e2={second:.8f}, limit={kinetic:.8f}")
    assert abs(second - kinetic) < .09 and kinetic - 2 > .7
