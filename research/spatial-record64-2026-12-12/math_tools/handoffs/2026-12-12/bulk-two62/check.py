"""Finite checks for the projected station, mixed radix, and thin rings."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"bulk-loop61"))
from check import act, chain, inv, mul, normalize, qexp  # noqa: E402

rng = np.random.default_rng(621212)


def projected_station():
    count = 43
    w = rng.uniform(size=count)
    w /= w.sum()
    x = rng.normal(size=(count, 3))
    eta = rng.normal(size=x.shape)
    eta0 = w @ eta
    residues = []
    for t in (0.08, 0.04, 0.02, 0.01):
        h = qexp(t*x)

        def p(e):
            return normalize(w @ mul(qexp(e*eta), h))

        step = 2.e-6
        dp = (p(step)-p(-step))/(2*step)
        v = mul(dp, inv(p(0.)))[1:]
        unit = w @ h
        dv = w @ mul(np.column_stack([np.zeros(count), eta-eta0]), h)
        exact = eta0+mul(dv/np.linalg.norm(unit), inv(p(0.)))[1:]
        assert np.linalg.norm(v-exact) < 2.e-9
        residues.append(np.linalg.norm(v-eta0))
        frame = qexp(rng.normal(size=3))
        adj = act(frame, eta)
        assert np.max(abs(adj @ adj.T-eta @ eta.T)) < 1.e-13
        # Both station rotations cancel all internal telescope factors.
        q = qexp(t*rng.normal(size=(count, 3)))
        z = qexp(t*rng.normal(size=(count, 3)))
        z[0] = qexp(np.zeros(3))
        links = mul(mul(z, q), inv(np.roll(z, -1, 0)))
        assert np.linalg.norm(chain(*q)-chain(*links)) < 3.e-14
    assert max(np.array(residues[1:])/residues[:-1]) < .6
    return residues


def place(length, step):
    a = np.zeros(step*(length-1)+1, dtype=object)
    a[::step] = 1
    return a


def repeated(a, n):
    b = np.array([1], dtype=object)
    for _ in range(n):
        b = np.convolve(a, b)
    return b


def radix(lengths, orders):
    total, base = 1, min(orders)
    whole, digits, excess = (np.array([1], dtype=object) for _ in range(3))
    for length, order in zip(lengths, orders):
        single = place(length, total)
        digits = np.convolve(digits, single)
        whole = np.convolve(whole, repeated(single, order))
        excess = np.convolve(excess, repeated(single, order-base))
        total *= length
    assert len(digits) == total and all(x == 1 for x in digits)
    assert np.array_equal(whole, np.convolve(repeated(digits, base), excess))
    assert len(excess)//2 <= 2*total//lengths[-1]
    # Lifted straight segments also concatenate exactly.
    straight = np.array([1], dtype=object)
    step = 1
    for length in lengths:
        straight = np.convolve(straight, place(length, step))
        step *= length
    assert np.array_equal(straight, digits)
    return total, len(whole), len(excess)


def translate(field, x):
    return np.roll(field, tuple(-np.array(x)), axis=(0, 1))


def average(field, length):
    for axis in range(2):
        field = sum(np.roll(field, u, axis)
                    for u in range(-(length//2), length//2+1))/length
    return field


def block(field, length, order):
    for _ in range(order):
        field = average(field, length)
    lines = [sum(np.roll(field[..., i], -u, axis=i)
                 for u in range(length)) for i in range(2)]
    return np.stack(lines, axis=-1)[::length, ::length]


def gauge_identity():
    # J_1=6, J_2=5 gives one excess 3-box shift.
    total = 15
    a = rng.normal(size=(total*5, total*5, 2))
    lhs = block(block(a, 3, 6), 5, 5)
    reference = block(a, total, 5)
    smooth = a.copy()
    for _ in range(5):
        smooth = average(smooth, total)
    chi = np.zeros(smooth.shape[:2])
    flow = np.zeros_like(smooth)
    visited = set()
    for z in product((-1, 0, 1), repeat=2):
        if z in visited or z == (0, 0):
            continue
        visited.add(z)
        visited.add(tuple(-np.array(z)))
        x = np.zeros(2, dtype=int)
        path = np.zeros_like(chi)
        for axis, inc in enumerate(z):
            if inc == 1:
                path += translate(smooth[..., axis], x)
            x[axis] += inc
            if inc == -1:
                path -= translate(smooth[..., axis], x)
        chi += (path-translate(path, -x))/9
        for axis in range(2):
            line = sum(np.roll(smooth[..., axis], -u, axis)
                       for u in range(total))
            ring = (path+translate(line, x)
                    -np.roll(path, -total, axis)-line)
            flow[..., axis] += (ring-translate(ring, -x))/9
    grad = np.stack([np.roll(chi, -total, i)-chi for i in range(2)], -1)
    defect = np.max(abs(lhs-reference-(flow+grad)[::total, ::total]))
    assert defect < 2.e-14
    return defect


def powers():
    w = F(17, 48)
    assert 3*w-1 == F(1, 16)
    assert 2+F(5, 2)+w-8 < -2
    assert (1-3*w)+F(1, 2)-7+2 < -2
    assert 4*F(1, 2)-3*3 == -7
    assert F(1, 3)-6 < -F(21, 4)
    for g in (1, 3, 8, 15, 248, 10000):
        assert (2*g-1)*F(1, 256*g) < F(1, 32)
    # All powers in (331) are checked after taking positive eighth powers.
    for j in (4, 12, 31):
        assert 8*(F(j)+F(2, 5))*j*j > 8*j**3
    return True


if __name__ == "__main__":
    print("station generator errors", projected_station())
    for sizes, orders in (((3, 5), (6, 5)), ((5, 3), (7, 6)),
                          ((3, 3, 3), (8, 7, 6)), ((5, 3, 3), (5, 5, 4))):
        print("integer centered convolution", sizes, orders, radix(sizes, orders))
    print("gauge and signed thin-ring residual", gauge_identity())
    print("power checks", powers())
