"""Wilson bounds for a thermal shear window and the magnetic time covariance."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import cosh, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.stats import t as student_t

from scalar.shear_wilson_archive import ARCHIVE, BASELINE, LENGTHS
from scalar.wilson_source_force_window import bessel_series, certified_force_saving


def shear_chain_means(length, manifest):
    """Retain each complete chain as one statistical unit."""
    span = 2 if length == 24 else 1
    circumference = length // span
    means = []
    for chain in range(12):
        name = f'L{length}_chain{chain:02}.npz'
        path = ARCHIVE / name
        if sha256(path.read_bytes()).hexdigest() != manifest[name]:
            raise ValueError(f'check the archived shear data for {name}')
        with np.load(path) as data, np.load(BASELINE / name) as original:
            digest = sha256(original['faces'].tobytes()).hexdigest()
            if str(data['reference_sha256']) != digest or float(data['reference_error']) >= 5e-13:
                raise ValueError(f'check the original measured plaquettes for {name}')
            parts = data['parts']
            electric, magnetic = parts[:, :, 0], parts[:, :, 1]
        shear = electric + (magnetic + np.roll(magnetic, -span, axis=-1)) / 2
        means.append([
            [circumference**3 * np.mean(field * np.roll(field, -lag, axis=-1))
             for lag in range(length // 2 + 1)]
            for field in (shear, magnetic)
        ])
    return np.array(means)


def ratio_family(data, length):
    span = 2 if length == 24 else 1
    for mode, channel in enumerate(('full', 'magnetic')):
        anchors = (span, 3) if span == 2 and mode == 0 else (span,)
        for start in anchors:
            groups = dict(
                step=(start + span,),
                two=(2 * span,),
                near=tuple(range(2 * span, 3 * span + 1)),
                all=tuple(range(2 * span, length // 2 + 1)),
            )
            seen = set()
            for label, lags in groups.items():
                if lags not in seen:
                    seen.add(lags)
                    yield (channel, start, label, lags,
                           data[:, mode, start], data[:, mode, lags].mean(axis=1))


def paired_upper(near, far, critical):
    """Invert the one-sided test on u G - H without treating G and H as independent."""
    def lower(values):
        return values.mean() - critical * values.std(ddof=1) / sqrt(len(values))

    if lower(near) <= 0:
        return np.inf

    def contrast(ratio):
        return lower(ratio * near - far)

    left, right = -1., 1.
    while contrast(left) > 0:
        left *= 2
    while contrast(right) < 0:
        right *= 2
    return brentq(contrast, left, right)


def window_upper(ratio_upper, threshold, length, anchor, lags):
    """Threshold is in physical loop-length units; all lags here are native integers."""
    span = 2 if length == 24 else 1
    factors = [cosh((length / 2 - lag) * threshold / span) for lag in lags]
    at_boundary = np.mean(factors) / cosh((length / 2 - anchor) * threshold / span)
    return max(0., min(1., ratio_upper / at_boundary))


def face_edges(site, i, j, span, side):
    """Oriented-edge support of a square loop; no orientation sign is needed here."""
    base = np.array(site)
    unit = np.eye(4, dtype=int)
    edges = set()
    for along, across in [(i, j), (j, i)]:
        for offset in [0, span]:
            for k in range(span):
                point = tuple((base + k * unit[along] + offset * unit[across]) % side)
                edges.add((point, along))
    return edges


def packing_check(span):
    """Check the temporal coloring and the unique outer links in both sets of staples."""
    side = 4 * span

    def active(edge):
        (t, x, y, z), axis = edge
        return (axis == 1 and x % span == 0 and (t + y + z) % 2 == 0
                and (span % 2 == 1 or (z // span) % 2 == 0))

    count = 0
    # Translation in t or y by two, in x by span, and in z by 2*span
    # preserves the mask. Check a complete fundamental block of base points.
    for site in np.ndindex(2, span, 2, 2 * span):
        count += active((site, 1))
        for j in (0, 2, 3):
            assert sum(active(e) for e in face_edges(site, 1, j, 1, side)) <= 1
        assert sum(active(e) for e in face_edges(site, 1, 3, span, side)) <= 1
    block_volume = 8 * span**2
    density = Fraction(1, (2 if span % 2 else 4) * span)
    assert Fraction(count, block_volume) == density

    loops = []
    for z in (0, -span):
        for x in range(1 - span, 1):
            loops.append(face_edges((0, x, 0, z), 1, 3, span, side))
    target = ((0, 0, 0, 0), 1)
    assert all(target in loop for loop in loops)
    witnesses = {((0, x % side, 0, z % side), 1)
                 for x in (1 - span, span - 1) for z in (-span, span)}
    assert all(sum(w in loop for loop in loops) == 1 for w in witnesses)
    assert all(len(loop & witnesses) <= 1 for loop in loops)
    for (p, _), (q, _) in combinations(witnesses, 2):
        # Parallel links can occur together on a fundamental face only if their
        # anchors agree along the link and differ by one in a transverse direction.
        if p[1] == q[1]:
            distance = sum(min((x-y) % side, (y-x) % side) for x, y in zip(p, q))
            assert distance >= 2
    expected = (Fraction(1, 2) if span == 1 else
                Fraction(1, span if span % 2 else 2 * span))
    assert density * len(witnesses) / 2 == expected
    return expected


def certified_constant(beta, coordinate_lower, span):
    certified_force_saving(beta, coordinate_lower)
    r = 6 * beta
    i1_low, _ = bessel_series(1, r)
    _, i2_high = bessel_series(2, r)
    mean_upper = r * i2_high / (2 * i1_low)
    # The archive uses (L/span)^3 times the square of a full spatial average.
    return coordinate_lower * (1 - mean_upper**2) * packing_check(span) / span**3


def thermal_check():
    q = Fraction(2, 5)
    for period in (12, 16):
        def arc(lag):
            return (q**lag + q**(period-lag)) / (1+q**period)
        weighted = sum((-1)**j * arc(j) for j in range(period))
        assert weighted == (1-q)*(1-q**period)/((1+q)*(1+q**period))
        assert sum((-1)**j for j in range(period)) == 0
        for s in range(1, period // 2 - 1):
            assert arc(s+1) / arc(s) < 1
            # Recover a point mass from the symmetric band trace, including s=1.
            k01 = Fraction(3, 7)
            hs = k01**2 * (q**(s-1) + q**(period-s-1))
            assert hs == k01**2 * (1+q**period) * arc(s) / q


def main():
    thermal_check()
    for size in (1, 2, 3, 4):
        packing_check(size)
    coeffs = ((Fraction(2299188, 10**6), Fraction(70, 10000), 1, '0.00070645'),
              (Fraction(2510363, 10**6), Fraction(59, 10000), 2, '0.0000343047'))
    for beta, coord, span, decimal_lower in coeffs:
        bound = certified_constant(beta, coord, span)
        assert bound > Fraction(decimal_lower)
        for circumference in ((12, 16) if span == 1 else (12,)):
            # g_N(z) <= N z^2/4 and the archive equal-time variance <= 2 N^3.
            max_low = Fraction(circumference**4, 2 * 32768**2)
            assert 2*max_low < bound
        print(f'beta={float(beta):.6f}, span={span}, archive variance floor > {decimal_lower}')
    manifest = {}
    for line in (ARCHIVE / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split()
        manifest[name] = digest
    entries = []
    for length in LENGTHS:
        data = shear_chain_means(length, manifest)
        for row in ratio_family(data, length):
            entries.append((length, *row))
    assert len(entries) == 22
    critical = student_t.ppf(1-.05/len(entries), 11)
    print('L mode anchor group 1000G(SE) 1000H(SE) ratio_top low_top(z=.5,log2)')
    for length, mode, start, label, lags, near, far in entries:
        span = 2 if length == 24 else 1
        upper = paired_upper(near, far, critical)
        def numbers(values):
            return f'{1000*values.mean():.5f}({1000*values.std(ddof=1)/sqrt(len(values)):.5f})'
        bounds = [window_upper(upper, z, length, start, lags) for z in (.5, np.log(2))]
        print(length, mode, start/span, label, numbers(near), numbers(far),
              f'{upper:.7f}', *(f'{v:.7f}' for v in bounds))


if __name__ == '__main__':
    main()
