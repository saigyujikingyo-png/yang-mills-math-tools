"""Finite controls for the positive plaquette sign countermodel."""
from itertools import combinations
from math import atanh, exp

import numpy as np

from active_check import close


def sign_table(n):
    return 1-2*((np.arange(2**n)[:, None] >> np.arange(n)) & 1)


def syndrome():
    # A 2^4 torus keeps repeated oriented translates, as in (834).
    n = 16
    a = sign_table(n).astype(np.int8)
    x = np.arange(n)
    walls = []
    bond = np.zeros(2**n)
    for i in range(4):
        y = x ^ (1 << i)
        b = a*a[:, y]
        bond += b.sum(axis=1)
        for j in range(i+1, 4):
            walls.append(b*b[:, x ^ (1 << j)])
    flags = np.concatenate(walls, axis=1) < 0
    defects = flags.sum(axis=1)
    _, inverse, count = np.unique(np.packbits(flags, axis=1),
                                  axis=0, return_inverse=True, return_counts=True)
    inverse = inverse.reshape(-1)
    assert np.all(count == 2**(8-3))
    valid = np.flatnonzero(defects == 0)
    assert len(valid) == 2**(8-3)
    for k in (0., .31, 1.2, 2.4):
        nearest = np.exp(k*bond/8)
        by_class = np.bincount(inverse, weights=nearest)
        assert by_class.max() <= nearest[valid].sum()*(1+1e-11)
        expect = ((2*np.cosh(k))**2*(1+np.tanh(k)**2))**4/8
        close(nearest[valid].sum()/expect, 1.)
        beta = 2.1*np.log(2.)
        weights = nearest * np.exp(-2*beta*defects)
        bad = weights[defects > 0].sum()/weights.sum()
        assert bad <= (1+exp(-2*beta))**(6*n)-1
    print("Plaquette sign fields / cosets / exact ground states", len(a), len(count), len(valid))


def mirror():
    # Physical coarse Markov line.  t indices range from zero to 2*8+4.
    for m in (.07, .5, 1., 2.):
        for a in (1., 1/3., 1/7.):
            k = atanh(exp(-m*a))
            kernel = np.exp(k*np.outer([1., -1.], [1., -1.]))/(2*np.cosh(k))
            stride = int(round(1/a))
            transfer = np.linalg.matrix_power(kernel, stride)
            r = 48
            op = np.diag([1., -1.])

            def corr(d):
                g = np.linalg.matrix_power(transfer, d)
                h = np.linalg.matrix_power(transfer, r-d)
                return np.trace(op @ g @ op @ h)/np.trace(g @ h)

            for d in (0, 4):
                u = np.array([corr(d+i) for i in range(17)])
                raw = np.diff(u, 16)[0] / 2**16
                expect = (exp(-m*d)*(1-exp(-m))**16
                          + exp(-m*(r-d))*(1-exp(m))**16) / (2**16*(1+exp(-m*r)))
                close(raw, expect, 5e-14)
    print("Physical Ising-line kernels / mirror differences", 12, 24)


def run():
    syndrome()
    mirror()


if __name__ == "__main__":
    run()
