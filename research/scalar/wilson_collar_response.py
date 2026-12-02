"""Check local lower witnesses for the physical time difference on a Wilson circle."""

from fractions import Fraction
from itertools import combinations, product
from math import prod
import json
import sys

import numpy as np
from scipy.special import ive

from .local_word_slab import DATA, HERE, SOURCE, TASKS, name, read_sources


def exact_chain():
    """Compare a one-site witness with the exact two-face projection by enumeration."""
    transfer = ((3, 1), (1, 2))
    source = {}
    marginal = {}
    norm = cross = partition = 0
    first = second = 0
    for x in product(range(2), repeat=8):
        weight = prod(transfer[x[j - 1]][x[j]] for j in range(len(x)))
        d = x[1] - 2 * x[2] + x[3]
        reflected = x[7] - 2 * x[6] + x[5]
        endpoints = x[0], x[4]
        partition += weight
        norm += weight * reflected * d
        first += weight * x[0]
        second += weight * x[0] ** 2
        cross += weight * x[0] * d
        marginal[endpoints] = marginal.get(endpoints, 0) + weight
        source[endpoints] = source.get(endpoints, 0) + weight * d
    gram = sum(Fraction(value ** 2, marginal[key] * partition) for key, value in source.items())
    assert gram == Fraction(norm, partition)
    k = Fraction(second, partition) - Fraction(first, partition) ** 2
    v = Fraction(cross, partition)
    assert 0 < v ** 2 / k < gram
    return str(v ** 2 / k), str(gram)


def separated_witnesses():
    """Three distinct energies need three independent linear witnesses on a three-mode test."""
    import sympy as sp

    ratios = [sp.Rational(1, 2), sp.Rational(2, 3), sp.Rational(4, 5)]
    coefficients = [sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 6)]

    def translates(times):
        return sp.Matrix([[amplitude * (1 - x) * x ** time for time in times]
                          for x, amplitude in zip(ratios, coefficients)])

    source = translates((1, 2, 3))
    gradient = sp.diag(*(1 - x ** 2 for x in ratios)) * source
    receivers = translates((7, 8, 9))

    def projected(w):
        cross = w.T * gradient
        return cross.T * (w.T * w).inv() * cross

    assert projected(receivers) == gradient.T * gradient
    sparse = projected(receivers[:, :2])
    missed, = sparse.nullspace()
    assert sparse.rank() == 2 and (missed.T * source.T * source * missed)[0] > 0
    kappa = (1 - max(ratios) ** 2) ** 2
    assert (gradient.T * gradient - kappa * source.T * source).is_positive_semidefinite
    return str(kappa)


def all_translates(u):
    """At different times, an x edge and a y edge share no Wilson plaquette."""
    from radial_shell_pilot import AXIS, multiply
    from wilson_exchange_parity import BETA, incident_staples

    predicted = {}
    for direction in (1, 2, 3):
        staples = incident_staples(u, direction)
        length = np.linalg.norm(staples, axis=-1)
        h = BETA * length
        scale = np.divide(ive(2, h), ive(1, h) * length, out=np.zeros_like(h), where=h > 0)
        predicted[direction] = staples * scale[..., None]
    faces, responses, raw_responses = [], [], []
    for mu, nu in combinations((1, 2, 3), 2):
        a = u[..., mu, :]
        b = np.roll(u[..., nu, :], -1, axis=AXIS[mu])
        c = np.roll(u[..., mu, :], -1, axis=AXIS[nu])
        d = u[..., nu, :]
        ah = predicted[mu]
        bh = np.roll(predicted[nu], -1, axis=AXIS[mu])
        ch = np.roll(predicted[mu], -1, axis=AXIS[nu])
        dh = predicted[nu]
        ab, dc = multiply(a, b), multiply(d, c)
        raw = np.sum(ab * dc, axis=-1)
        h_mu = np.sum(multiply(ah, b) * dc + ab * multiply(d, ch), axis=-1) / 2
        h_nu = np.sum(multiply(a, bh) * dc + ab * multiply(dh, c), axis=-1) / 2

        def differences(v):
            return sum(np.roll(v, sign, axis=0) - 2 * np.roll(v, 2 * sign, axis=0)
                       + np.roll(v, 3 * sign, axis=0) for sign in (-1, 1)) / 2

        faces.append(raw)
        responses.append(np.mean(h_mu * differences(h_nu) + h_nu * differences(h_mu)) / 2)
        raw_responses.append(np.mean(raw * differences(raw)))
    return np.asarray(faces), np.mean(responses), np.mean(raw_responses)


def archive():
    read_sources()
    # Keep the same positions, oriented xy face and quaternion normalization as the slab archive.
    sys.path.insert(0, str(HERE))
    from radial_shell_pilot import multiply

    fields, global_fields = {}, {}
    for chain, draw in TASKS:
        key = name(chain, draw)
        u = np.fromfile(SOURCE / (key + '.f32'), dtype='<f4').astype(float).reshape(6, 12, 12, 12, 4, 4)
        u /= np.linalg.norm(u, axis=-1, keepdims=True)
        xy = multiply(u[:, :, :-1, 0, 1], u[:, :, :-1, 1, 2])
        yx = multiply(u[:, :, :-1, 0, 2], u[:, :, 1:, 0, 1])
        plaquette = np.sum(xy * yx, axis=-1)
        with np.load(DATA / (key + '.npz')) as src, np.load(DATA / (key + '_reflected.npz')) as ref:
            near_inside = src['means'][1, :, :, -1].mean(axis=1)
            far_inside = ref['means'][:, :, -1].mean(axis=1)
        near_face = np.roll(plaquette, 1, axis=0)
        far_face = np.roll(plaquette, -2, axis=0)
        gradient = near_inside - 2 * far_inside + far_face
        raw_gradient = plaquette - 2 * np.roll(plaquette, -1, axis=0) + far_face
        # Time and space translates each estimate one and the same local scalar product.
        fields[chain, draw] = near_face, gradient, raw_gradient
        global_fields[chain, draw] = all_translates(u)

    midpoints = json.loads((DATA / 'midpoint.json').read_text())
    midpoint_index = midpoints['names'].index('midpoint')
    rows, all_rows = [], []
    for index, first in enumerate((0, 2, 4, 6)):
        estimates = []
        global_estimates = []
        for draw in (16, 48):
            face, grad, raw_grad = (
                left - right for left, right in zip(fields[first, draw], fields[first + 1, draw])
            )
            estimates.append([np.mean(face * face) / 2, np.mean(face * grad) / 2,
                              np.mean(face * raw_grad) / 2])
            f0, v0, raw0 = global_fields[first, draw]
            f1, v1, raw1 = global_fields[first + 1, draw]
            global_estimates.append([np.mean((f0 - f1) ** 2) / 2, (v0 + v1) / 2,
                                     (raw0 + raw1) / 2])
        k, v, raw_v = np.mean(estimates, axis=0)
        h = midpoints['four_pairs'][index][midpoint_index][-1]
        rows.append([k, v, raw_v, h])
        all_rows.append([*np.mean(global_estimates, axis=0), h])

    def summarize(selected_rows):
        table = np.asarray(selected_rows)
        mean = table.mean(axis=0)
        se = table.std(axis=0, ddof=1) / np.sqrt(len(table))
        k, v, _, h = mean
        contrast = (2 / 32) * table[:, 1] - table[:, 0] / 32 ** 2 - table[:, 3] / 5
        # Descriptive ratios. Optimizing the sample means does not give a confidence bound.
        return {'four_chain_pairs': table.tolist(), 'mean': mean.tolist(),
                'standard_error': se.tolist(), 'projected_sq_plugin': v ** 2 / k,
                'projected_over_source_plugin': v ** 2 / (k * h),
                'exploratory_contrast': [contrast.mean(), contrast.std(ddof=1) / np.sqrt(len(table))]}

    return {'columns': ['wall_variance', 'wall_response', 'raw_response', 'source_os_norm_sq'],
            'slab_archive_positions': summarize(rows), 'all_positions_orientations': summarize(all_rows)}


if __name__ == '__main__':
    print('Exact local and full second-difference norms:', *exact_chain())
    print('Exact three-energy response threshold:', separated_witnesses())
    print(json.dumps(archive(), indent=2))
