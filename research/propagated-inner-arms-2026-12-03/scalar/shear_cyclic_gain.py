"""Recover the alternating part of the propagation error from three short pairs."""

from fractions import Fraction as Q
import json

import numpy as np


def weights(theta=Q(-5, 2)):
    return ((1+theta)**2/2, -(1+theta), Q(1, 2))


def cut_pairs(series, volume, offset=0, width=4):
    """Series as in SlabMeasurement, with shape (time, orientation, M/R/F).

    Supply the raw spatial averages or conditional means in separate slabs at
    the specified cuts. Reflected products are taken after cyclic averaging.
    """
    series = np.asarray(series, dtype=float)
    if (series.ndim != 3 or series.shape[1:] != (3, 3) or volume <= 0
            or width < 3 or len(series) < 2*width or len(series) % width
            or not 0 <= offset < width or not np.isfinite(series).all()):
        raise ValueError("incompatible original series or cuts")
    bar = series[:, :, 1].mean(axis=1) * (np.sqrt(volume)/64)
    centers = np.arange(offset, len(bar), width)
    pairs = []
    for lag in (2, 3, 4):
        i, j = lag//2, (lag+1)//2
        right = bar[(centers+j) % len(bar)]*bar[(centers-i) % len(bar)]
        left = bar[(centers+i) % len(bar)]*bar[(centers-j) % len(bar)]
        pairs.append(float(np.mean((right+left)/2)))
    return np.array(pairs)


def controls():
    count = 0
    for theta in (Q(-5, 2), Q(-1), Q(1), Q(0), Q(1, 3)):
        w = weights(theta)
        for i in range(33):
            p = Q(i, 32)
            value = sum(a*p**k for k, a in enumerate(w, 2))
            assert value == (p*(1+theta-p))**2/2
            if theta == Q(-5, 2):
                assert value >= Q(9, 8)*p*p
            count += 1
    # Time averages over all four offsets recover the complete raw products.
    series = np.zeros((24, 3, 3))
    series[:, :, 1] = (np.arange(72).reshape(24, 3) % 17)-8
    recovered = np.mean([cut_pairs(series, 64, i) for i in range(4)], axis=0)
    r = series[:, :, 1].mean(axis=1)/8
    direct = [np.mean(r*np.roll(r, n)) for n in (2, 3, 4)]
    assert np.allclose(recovered, direct, atol=1e-15, rtol=0)
    series[:, :, 1] = 0
    series[:, 0, 1] = -1
    assert np.allclose(cut_pairs(series, 64), 1/576)
    return {"exact_direction_checks": count, "moments": ["Abar2", "Abar3", "Abar4"],
            "coefficients": list(map(str, weights())), "offsets": 4,
            "constant_slice_control": "1/576"}


if __name__ == "__main__":
    print(json.dumps(controls(), indent=2))
