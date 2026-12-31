"""Deterministic finite Neumann and weighted-current checks in four dimensions.

The zero-mode removed torus Green kernel in the experiment is not substituted
for the infinite-volume operator in the proofs.
"""
from itertools import combinations

import numpy as np


def grad(phi):
    field = []
    for i in range(4):
        out = np.roll(phi, -1, axis=i)-phi
        slices = [slice(None)]*4
        slices[i] = -1
        out[tuple(slices)] = 0.
        field.append(out)
    return np.stack(field)


def divstar(field):
    return sum(np.roll(f, 1, axis=i)-f for i, f in enumerate(field))


def curl(field):
    forms = []
    for i, j in combinations(range(4), 2):
        a = np.roll(field[j], -1, axis=i)-field[j]
        a -= np.roll(field[i], -1, axis=j)-field[i]
        idx = [slice(None)]*4
        idx[i] = idx[j] = slice(None, -1)
        forms.append(a[tuple(idx)].ravel())
    return np.stack(forms)


def check(b):
    n = 2*b+1
    t = 2*n
    freq = 2-2*np.cos(2*np.pi*np.arange(t)/t)
    freqs = np.meshgrid(freq, freq, freq, freq[:n+1], indexing="ij", sparse=True)
    mult = sum(freqs)
    mult[(0,)*4] = np.inf
    small = (slice(0, n),)*4

    def green(x):
        return np.fft.irfftn(np.fft.rfftn(x)/mult)[small].copy()

    def neumann(y):
        return green(np.pad(y, ((0, n),)*4, mode="symmetric"))

    def row_energy(a):
        out = np.stack([green(np.pad(f, ((0, n),)*4)) for f in a])
        return np.sum(curl(out)**2)

    root = (b,)*4
    corner = (n-1,)*4
    charge = np.zeros((n,)*4)
    charge[corner], charge[root] = 1, -1
    row = grad(neumann(charge))
    assert np.max(abs(divstar(row)-charge)) < 1.e-12
    # Sum over all p of |(N_x-N_root) G d^* 1_p|^2, via the adjoint.
    v2 = row_energy(row)
    e = np.zeros_like(row)
    e[(0,) + root] = 1.
    pi_edge = e-grad(neumann(divstar(e)))
    a2 = row_energy(pi_edge)
    rng = np.random.default_rng(2914+b)
    q = rng.normal(size=row.shape)
    for axis in range(4):
        last = [axis]+[slice(None)]*4
        last[axis+1] = -1
        q[tuple(last)] = 0.
    potential = neumann(divstar(q))
    tfield = grad(potential)
    residual = np.max(abs(grad(neumann(divstar(tfield)))-tfield))
    cosine = abs(np.sum((q-tfield)*tfield))/(1+np.sum(tfield**2))
    anchor = abs(np.sum(q*row) - (potential[corner]-potential[root]))
    lp_ratios = [(np.sum(abs(tfield)**p)/np.sum(abs(q)**p))**(1/p) for p in (2, 4, 12)]
    assert max(residual, cosine, anchor) < 2e-12
    assert lp_ratios[0] <= 1 + 1.e-13 and max(lp_ratios) < 5
    assert a2 > 0 and v2 > 0
    print(f"D2,C14 b={b} n={n} projection_error={residual:.2e} "
          f"anchor_error={anchor:.2e} L2,L4,L12={[round(r, 5) for r in lp_ratios]} "
          f"sum_p(a_edge^2)={a2:.8f} sum_p(v_corner^2)={v2:.8f}")


if __name__ == "__main__":
    assert __debug__
    for size in (1, 2, 3, 5, 8):
        check(size)
