"""Finite independent checks of shape dependence and energy counting."""
from itertools import product
from math import pi, prod, log, exp
import numpy as np


def spectrum(lengths):
    axes = [4*np.sin(pi*np.arange(n)/n)**2 for n in lengths]
    return sum(np.ix_(*axes))


def det_test(dims):
    t, *space = dims
    full = np.log(spectrum(dims).ravel()[1:]).sum()
    w = 2*np.arcsinh(np.sqrt(spectrum(space).ravel()[1:])/2)
    separate = 2*log(t)+np.sum(t*w+2*np.log(-np.expm1(-t*w)))
    assert abs(full-separate) <= 2e-11*prod(dims)
    assert abs(full-separate-2*log(t)) > 1


def rotations():
    # Real adjoint matrices of SU(2) with noncommuting holonomies.
    axes = np.array([[0.12, .05, -.03], [.03, -.14, 0.], [.07, .01, .01], [.1, -.1, .05]])
    for v in axes:
        x, y, z = v
        a = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        b = np.linalg.norm(v)
        yield np.eye(3)+np.sin(b)/b*a+(1-np.cos(b))/b**2*(a@a)


def heat_test(dims):
    mats = np.array(list(rotations()))
    ang = np.array(list(product(*(np.arange(n)*(2*pi/n) for n in dims))))
    h = np.exp(1j*ang) @ mats.reshape(4, 9)
    h = h.reshape(-1, 3, 3)
    shifted = np.linalg.eigvalsh(8*np.eye(3)-h-h.conj().transpose(0, 2, 1))
    base = spectrum(dims).ravel()
    assert shifted.min() > 0 and np.all(shifted[1:, 0] >= base[1:]/4)
    assert np.log(shifted[1:]).sum() >= 3*np.log(base[1:]).sum()-5.
    for t in np.geomspace(.015, 1000, 51):
        htr = np.exp(-t*shifted).sum()
        upper = 3.*np.exp(-t*base).sum()
        assert htr <= upper*(1+3e-14)


def coefficient_check():
    rows = []
    for t, a in ((4, 4), (8, 8), (12, 12), (16, 14)):
        l = t*a
        # Reflection orbits in momentum space. No angular quadrature.
        ns = 4*np.sin(np.arange(1+l//2)*(pi/l))**2
        mult = np.full(len(ns), 2)
        mult[[0, -1]] = 1
        s = np.zeros(2)
        for n, k in zip(ns, mult):
            lam = n+ns[:, None]+ns[None, :]
            m = k*mult[:, None]*mult[None, :]
            ix = lam > 0
            om = 2*t*np.arcsinh(np.sqrt(lam[ix])/2)
            for i in range(2):
                s[i] += np.sum(m[ix]*(-2*np.log(-np.expm1(-(1+i)*om))))
        rows.append([s[0]/a**3, (2*s[0]-s[1])/a**3])
    assert abs(rows[-1][0]-pi*pi/45) < .0075
    assert abs(rows[-1][1]-pi*pi/24) < .014
    print("nonzero spatial oscillators (t=16, L/t=14)", *rows[-1])


def count_check():
    # Integer independent oscillator multiplicities at unit energy spacing.
    # A continuum radial shell rule i^2 gives the same cubic power but
    # a different pressure coefficient. Degeneracies by logarithmic derivative.
    n = 640
    b = [0]*(n+1)
    for i in range(1, n+1):
        for j in range(i, n+1, i):
            b[j] += i**3
    raw = [1]
    for j in range(1, n+1):
        q, r = divmod(sum(raw[j-i]*b[i] for i in range(1, j+1)), j)
        assert r == 0
        raw.append(q)
    # Checked by a second, direct product expansion at small energy.
    small = 27
    via_product = [1]+[0]*small
    for i in range(1, small+1):
        for _ in range(i*i):
            for j in range(i, small+1):
                via_product[j] += via_product[j-i]
    assert raw[:small+1] == via_product
    coeff = (pi**4/45)**.25*4/3**.75
    ratios = [log(sum(raw[:j+1]))/(j**.75*coeff) for j in (10, 80, 640)]
    assert 0 < ratios[0] < ratios[1] < ratios[2] < 1
    assert ratios[-1] > .97
    print("microcanonical shell model", *ratios)


def main():
    for dims in product((4, 6, 8), repeat=4):
        det_test(dims)
    for dims in ((4, 4, 4, 4), (6, 8, 10, 12), (4, 20, 6, 8)):
        heat_test(dims)
    print("scalar determinants 81, adjoint heat traces 153")
    coefficient_check()
    count_check()


if __name__ == "__main__":
    main()
