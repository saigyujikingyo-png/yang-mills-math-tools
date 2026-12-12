"""Real-space versus Fourier tests for (325), (349), (364), and (368)."""
from itertools import product
from math import ceil, prod, sqrt
import numpy as np


def kernels(lengths, orders):
    actual, repair, step = np.ones(1), np.ones(1), 1
    for size, exponent in zip(lengths, orders):
        one = np.zeros((size-1)*step+1)
        one[::step] = 1/size
        for _ in range(exponent):
            actual = np.convolve(actual, one)
        if exponent % 2:
            repair = np.convolve(repair, one)
        step *= size
    return actual, repair


def minimum_potential(w):
    v = np.diag(np.ones(w-1), 1)
    t = 2*np.eye(w)-v-v.T
    d = np.kron(t, np.eye(w))+np.kron(np.eye(w), t)
    c = np.linalg.solve(d, np.ones(w*w)).reshape(w, w)
    assert np.min(c) > 0
    return (w+1)**2*c.sum(), c/c.sum()


def trig(lengths, orders, high, n):
    f, step = np.fft.fftfreq(n), 1
    q = np.ones(n)
    for size, k in zip(lengths, orders):
        x = step*f
        q *= (np.sinc(size*x)/np.sinc(x))**(k+k % 2 if high else 2*k)
        step *= size
    return q


def corr_tables(lengths, orders, h, bump, top):
    # top=True means compact responses, False means source squared norm.
    actual, repair = kernels(lengths, orders)
    total = prod(lengths)
    direction = np.convolve(repair, np.correlate(bump, bump, "full")/h)
    n = 1 << (8*(len(actual)+len(direction)+10*h)).bit_length()
    x, common = np.fft.fftfreq(n), trig(lengths, orders, top, n)
    if top:
        common *= abs(np.fft.fft(bump, n))**2/h
    trig_square = (np.sinc(total*x)/np.sinc(x))**2*total**(1 if top else 2)
    slots = np.arange(-2, 3)[:, None]*h+np.arange(-5, 6)[None, :]*total
    first, second = [], []
    for square, diff in ((False, False), (True, False), (True, True)):
        left = actual
        right = direction if top else actual
        multiplier = common.copy()
        if square:
            left = np.convolve(left, np.ones(total))
            right = np.convolve(right, np.ones(total)/(total if top else 1))
            multiplier *= trig_square
        if diff:
            left = np.diff(np.pad(left, 1))
            right = np.diff(np.pad(right, 1))
            multiplier *= 4*np.sin(np.pi*x)**2
        direct = np.correlate(left, right, "full")
        assert len(direct) % 2 == 1
        direct = np.pad(direct, 3*h+10*total)
        via_trig = np.fft.ifft(multiplier)
        assert np.max(abs(via_trig.imag)) < 1.e-10
        first.append(direct[len(direct)//2+slots])
        second.append(via_trig.real[slots])
    return first, second


def contraction(tables, c):
    # The in-plane Green weight is not a product distribution.
    # Contract its two indices without replacing it by its marginals.
    w = len(c)
    points = np.array(list(product(range(w), repeat=2)))
    gaps = (points[:, None, :]-points[None, :, :]+5).transpose(2, 0, 1)
    delta = np.arange(w+1)[:, None]-np.arange(w+1)[None, :]+5
    perp, plane, diff = tables
    out = perp[:, delta].mean(axis=(1, 2))
    weights = c.ravel()[:, None]*c.ravel()[None, :]
    kin = np.empty((5, 5))
    for j, k in product(range(5), repeat=2):
        kin[j, k] = np.sum(weights*(
            plane[j, gaps[0]]*diff[k, gaps[1]]
            + diff[j, gaps[0]]*plane[k, gaps[1]]))
    sites = np.array(list(product(range(3), repeat=4)))
    off = (sites[:, None, :]-sites[None, :, :]+2).transpose(2, 0, 1)
    return kin[off[0], off[1]]*out[off[2]]*out[off[3]]


def cropped_energy(lengths, orders, radius, c):
    w = len(c)
    geom = prod(lengths)
    actual, _ = kernels(lengths, orders)
    square = np.convolve(actual, np.ones(geom))
    grad = np.diff(np.pad(square, 1))
    at = np.arange(-radius, radius+1)
    # Symmetric crop around the tested box center; shift by at most half
    # a cell when centered array coordinates are half-integers.
    def crop(v, n):
        ids = at[None, :]+len(v)//2-geom*np.arange(n)[:, None]
        return np.where((ids >= 0) & (ids < len(v)), v[ids % len(v)], 0.)

    f, d = crop(square, w), crop(grad, w)
    u = crop(actual, w+1).mean(axis=0)
    a, b = f @ f.T, d @ d.T
    return 2*np.sum(c*(b @ c @ a))*np.sum(u*u)**2


def one(lengths, orders, w, hfactor):
    total, k = prod(lengths), orders[-1]
    h = hfactor*total
    width = max(1, h//150)
    bump = 1-abs(np.arange(-width, width+1))/(width+1)
    m2, c = minimum_potential(w)
    actual, repair = kernels(lengths, orders)
    assert abs(sum(actual)-1) < 1.e-12
    assert abs(sum(repair)-1) < 1.e-12
    direct, trig_table = corr_tables(lengths, orders, h, bump, True)
    a = k*contraction(direct, c)
    b = k*contraction(trig_table, c)
    gap = np.linalg.eigvalsh(a)[0]
    err = np.max(abs(a-b))
    assert gap > 0 and err < 3.e-9*gap
    direct, trig_table = corr_tables(lengths, orders, h, bump, False)
    s1 = m2*contraction(direct, c)[0, 0]*total**2
    s2 = m2*contraction(trig_table, c)[0, 0]*total**2
    inside = total**2*m2*cropped_energy(lengths, orders, ceil(total*sqrt(k)), c)
    assert abs(s1-s2) < 3.e-10*s1
    assert 0 < inside <= s1*(1+1.e-11) and s1 <= 1
    return gap, err, s1, inside/s1


if __name__ == "__main__":
    for lengths, orders, w, spacing in (
            ((5, 3), (8, 7), 2, 48), ((3, 3), (9, 8), 3, 64),
            ((3, 3, 3), (10, 9, 9), 3, 64), ((3, 3), (192, 191), 4, 20)):
        print("spectral bottom, cross-check residual, scaled source norm², crop fraction",
              lengths, orders, tuple(float(x) for x in one(lengths, orders, w, spacing)))
