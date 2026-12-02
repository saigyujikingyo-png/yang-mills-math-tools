"""Full-lattice parity projection for two archived Wilson fields on the same tree gauge."""

import hashlib
import json
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.special import ive

from radial_shell_pilot import AXIS, SHAPE, multiply

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "math_tools"))
from tool import exchange_basis, exchange_character


BETA = 2.299188
INVERSE = np.array([1., -1., -1., -1.])
IDENTITY = np.array([1., 0., 0., 0.])
SEED = 20261202


def load_tree_gauge(path, signature):
    raw = path.read_bytes()
    signature.update(raw)
    u = np.frombuffer(raw, dtype="<f4").reshape(SHAPE).astype(float)
    norm = np.linalg.norm(u, axis=-1, keepdims=True)
    if np.max(abs(norm-1)) > 2e-6:
        raise ValueError("archive has a nonunit link")
    u /= norm
    g = np.empty((*SHAPE[:4], 4))
    g[0, 0, 0, 0] = IDENTITY
    tree = np.zeros(SHAPE[:-1], dtype=bool)
    for axis, direction in enumerate(AXIS):
        for x in range(SHAPE[axis]-1):
            parent = (slice(None),)*axis + (x,) + (0,)*(3-axis)
            child = (slice(None),)*axis + (x+1,) + (0,)*(3-axis)
            g[child] = multiply(g[parent], u[(*parent, direction)])
            tree[(*parent, direction)] = True
    fixed = np.empty_like(u)
    for direction, axis in enumerate(AXIS):
        fixed[..., direction, :] = multiply(multiply(g, u[..., direction, :]),
                                             np.roll(g, -1, axis=axis) * INVERSE)
    tree_error = np.max(abs(fixed[tree] - IDENTITY))
    if tree.sum() != np.prod(SHAPE[:4])-1 or tree_error > 1e-12:
        raise ArithmeticError("invalid tree gauge")
    fixed[tree] = IDENTITY
    # All xy plaquettes at x=0 and y<Ny-1 have just one nontree chord, the y edge at x=1.
    path_xy = multiply(u[:, :, :-1, 0, 1], u[:, :, :-1, 1, 2])
    path_yx = multiply(u[:, :, :-1, 0, 2], u[:, :, 1:, 0, 1])
    trace_error = np.max(abs((path_xy * path_yx).sum(axis=-1) - fixed[:, :, :-1, 1, 2, 0]))
    if trace_error > 1e-12:
        raise ArithmeticError("tree gauge changed a probe")
    return fixed, u, max(tree_error, trace_error)


def open_rows(u, v, rng, site):
    mid, delta = (u+v)/2, (u-v)/2
    pairs, quads = [], []
    error = 0.
    for mu, nu in combinations(range(4), 2):
        def oriented(field):
            return [field[..., mu, :], np.roll(field[..., nu, :], -1, axis=AXIS[mu]),
                    np.roll(field[..., mu, :], -1, axis=AXIS[nu]), field[..., nu, :]]
        m, d = oriented(mid), oriented(delta)
        values = list(zip(m, d))
        left = [multiply(values[0][s & 1], values[1][s >> 1]) for s in range(4)]
        right = [multiply(values[3][s >> 1], values[2][s & 1]) for s in range(4)]
        ids = [4*site+mu, 4*np.roll(site, -1, axis=AXIS[mu])+nu,
               4*np.roll(site, -1, axis=AXIS[nu])+mu, 4*site+nu]
        coeff = {}
        for mask in range(16):
            if mask.bit_count() % 2:
                continue
            j = 2*BETA*np.sum(left[mask & 3] * right[mask >> 2], axis=-1)
            coeff[mask] = j[2, 3, 4, 5]
            if mask == 0:
                continue
            # The actual first copy defines label zero here. A positive coupling is satisfied.
            active = rng.random(site.shape) < -np.expm1(-2*np.maximum(0., j))
            rows = np.column_stack([index[active] for i, index in enumerate(ids) if mask & (1 << i)])
            (pairs if mask.bit_count() == 2 else quads).append(rows)
        # Independently check both orientations and the SU(2) order of multiplication.
        here = (2, 3, 4, 5)
        samples = [[edge[here] for edge in oriented(field)] for field in (u, v)]
        for state in range(16):
            total = 0.
            for copy in (0, 1):
                e = [samples[copy ^ ((state >> i) & 1)][i] for i in range(4)]
                total += BETA * np.dot(multiply(e[0], e[1]), multiply(e[3], e[2]))
            recovered = sum((-c if (state & mask).bit_count() % 2 else c) for mask, c in coeff.items())
            error = max(error, abs(recovered-total))
    if error > 2e-12:
        raise ArithmeticError("expanded Wilson face disagrees with direct holonomy")
    return np.concatenate(pairs), np.concatenate(quads), error


def components(pairs, n):
    matrix = coo_matrix((np.ones(len(pairs), dtype=bool), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    return connected_components(matrix, directed=False, return_labels=True)[1]


def incident_staples(u, direction):
    chord = u[..., direction, :]
    staples = np.zeros_like(chord)
    for mu in range(4):
        if mu == direction:
            continue
        transverse = u[..., mu, :]
        across = np.roll(transverse, -1, axis=AXIS[direction])
        forward = multiply(multiply(transverse, np.roll(chord, -1, axis=AXIS[mu])), across * INVERSE)
        backward = multiply(multiply(transverse * INVERSE, chord), across)
        staples += forward + np.roll(backward, 1, axis=AXIS[mu])
    return staples


def probe_conditional_moments(u):
    # The chord is the positive y link. Each staple is a path with the same endpoints.
    staples = incident_staples(u, 2)
    # Directly reconstruct the six incident plaquette traces for one measured chord.
    site = np.array([2, 3, 4, 1])
    target = np.array([.5, -.5, .5, .5])
    direct = 0.
    for mu in (0, 1, 3):
        step = np.eye(4, dtype=int)[AXIS[mu]]
        y = np.eye(4, dtype=int)[AXIS[2]]
        for base, side in ((site, 1), (site-step, -1)):
            a = u[(*base, mu)]
            b = target if side < 0 else u[(*(base+step), 2)]
            c = u[(*(base+y), mu)]
            d = target if side > 0 else u[(*base, 2)]
            direct += np.dot(multiply(a, b), multiply(d, c))
    if abs(direct - np.dot(staples[tuple(site)], target)) > 3e-13:
        raise ArithmeticError("probe staple disagrees with its six direct Wilson traces")
    field = BETA * staples[:, :, :-1, 1]
    h = np.linalg.norm(field, axis=-1)
    ratio = np.zeros_like(h)
    np.divide(ive(2, h), ive(1, h), where=h > 0, out=ratio)
    transverse = np.full_like(h, .25)
    np.divide(ratio, h, where=h > 0, out=transverse)
    axis = np.zeros_like(h)
    np.divide(field[..., 0], h, where=h > 0, out=axis)
    mean = ratio * axis
    variance = transverse + (1-4*transverse)*axis**2 - mean**2
    if np.min(variance) < 0 or np.max(variance) > 1:
        raise ArithmeticError("invalid Wilson conditional variance")
    return mean, variance


def multiply_character_by_trace(coeff):
    result = np.zeros(len(coeff)+1)
    result[1:] += coeff/2
    result[:len(coeff)-1] += coeff[1:]/2
    return result


def four_link_fields(u):
    sx, sy = (incident_staples(u, i) for i in (1, 2))
    a, b = u[:, :, :-1, 0, 1], u[:, :, :-1, 1, 2]
    c, d = u[:, :, 1:, 0, 1], u[:, :, :-1, 0, 2]
    ab, dc = multiply(a, b), multiply(d, c)
    # Delete the central face from each staple before integrating all four original links.
    return (sx[:, :, :-1, 0]-multiply(dc, b*INVERSE), sy[:, :, :-1, 1]-multiply(a*INVERSE, dc),
            sx[:, :, 1:, 0]-multiply(d*INVERSE, ab), sy[:, :, :-1, 0]-multiply(ab, c*INVERSE))


def moments_from_fields(local):
    norms = [np.linalg.norm(s, axis=-1) for s in local]
    directions = [np.divide(s, h[..., None], out=np.broadcast_to(IDENTITY, s.shape).copy(),
                            where=h[..., None] > 0) for s, h in zip(local, norms)]
    q0, q1, q2, q3 = directions
    center = (multiply(q0, q1)*multiply(q3, q2)).sum(axis=-1)
    # Taylor coefficients of exp(beta*w) in the SU(2) character basis U_n(w).
    degree = 24
    power = np.ones(1)
    coeff = np.zeros(degree+1)
    for k in range(degree+1):
        coeff[:len(power)] += power
        power = BETA/(k+1)*multiply_character_by_trace(power)
    numerator = multiply_character_by_trace(coeff)
    numerator2 = multiply_character_by_trace(numerator)
    strengths = [BETA*h for h in norms]
    normalizers = [ive(1, h) for h in strengths]
    prev, current = np.zeros_like(center), np.ones_like(center)
    moments = []
    for n in range(len(numerator2)):
        atten = np.ones_like(center)
        if n:
            for h, z in zip(strengths, normalizers):
                atten *= np.divide(ive(n+1, h), z, out=np.zeros_like(h), where=h > 0)
        moments.append(atten*current)
        prev, current = current, 2*center*current-prev
    integral = lambda co: sum(x*y for x, y in zip(co, moments))
    denominator = integral(coeff)
    if np.min(denominator) < np.exp(-BETA)-1e-13:
        raise ArithmeticError("positive central Wilson normalization violated")
    mean = integral(numerator)/denominator
    variance = integral(numerator2)/denominator-mean**2
    if np.min(variance) < 0 or np.max(variance) > 1:
        raise ArithmeticError("invalid four-link conditional variance")
    return mean, variance


def four_link_moments(u):
    return moments_from_fields(four_link_fields(u))


def heatbath(field, rng):
    """Draw each SU(2) link from its one-link conditional law at its own staple."""
    h = np.linalg.norm(field, axis=-1)
    axis = np.divide(field, h[..., None], out=np.broadcast_to(IDENTITY, field.shape).copy(), where=h[..., None] > 0)
    flat = h.ravel()
    t = np.empty_like(flat)
    pending = np.arange(flat.size)
    while len(pending):
        left = []
        for high in (False, True):
            ix = pending[(flat[pending] >= 1) == high]
            if high:
                r = rng.gamma(1.5, 1/flat[ix])
                proposal = 1-r
                accept = rng.random(len(ix)) < np.sqrt(np.maximum(0., 1-r/2))
            else:
                sphere = rng.normal(size=(len(ix), 4))
                proposal = sphere[:, 0]/np.linalg.norm(sphere, axis=1)
                accept = rng.random(len(ix)) < np.exp(flat[ix]*(proposal-1))
            t[ix[accept]] = proposal[accept]
            left.append(ix[~accept])
        pending = np.concatenate(left)
    t = t.reshape(h.shape)
    transverse = rng.normal(size=field.shape)
    transverse -= (transverse*axis).sum(axis=-1, keepdims=True)*axis
    transverse /= np.linalg.norm(transverse, axis=-1, keepdims=True)
    return t[..., None]*axis + np.sqrt(np.maximum(0., 1-t*t))[..., None]*transverse


def next_buffer_drop(u, rng, check=False):
    # The right y edge of every measured xy face sits at x=1. Its other five
    # parallel links on incident faces are pairwise non-cofacial on this lattice.
    select = (slice(None), slice(None), slice(None, -1), 1)
    local = four_link_fields(u)
    original = moments_from_fields(local)[0]
    chord = u[..., 2, :]
    full = BETA*incident_staples(u, 2)
    # ±time first, then ±z and +x. Each proposal affects just the right y staple.
    ordered = [(0, 1), (0, -1), (3, 1), (3, -1), (1, 1)]
    updates = []
    for mu, sign in ordered:
        axis = AXIS[mu]
        transverse = u[..., mu, :]
        across = np.roll(transverse, -1, axis=AXIS[2])
        if sign > 0:
            left, right = transverse[select], across[select]*INVERSE
        else:
            left = np.roll(transverse, 1, axis=axis)[select]*INVERSE
            right = np.roll(across, 1, axis=axis)[select]
        previous = np.roll(chord, -sign, axis=axis)[select]
        conditional = np.roll(full, -sign, axis=axis)[select]
        updates.append((left, right, previous, conditional))
    totals = {2: 0., 5: 0.}
    for repeat in range(4):
        candidate = local[1].copy()
        replacements = []
        for i, (left, right, previous, conditional) in enumerate(updates, 1):
            sampled = heatbath(conditional, rng)
            replacements.append(sampled)
            candidate += multiply(multiply(left, sampled-previous), right)
            if i in totals:
                updated = moments_from_fields((local[0], candidate, local[2], local[3]))[0]
                totals[i] += np.mean((updated-original)**2)/8  # half the Dirichlet square, four repeats
                if check and repeat == 0:
                    changed = u.copy()
                    for (mu, sign), draw in zip(ordered[:i], replacements):
                        site = np.array([2, 3, 4, 1])
                        site[AXIS[mu]] += sign
                        changed[(*site, 2)] = draw[2, 3, 4]
                    direct = four_link_moments(changed)[0][2, 3, 4]
                    if abs(direct-updated[2, 3, 4]) > 2e-12:
                        raise ArithmeticError("buffer update disagrees with a direct exterior recomputation")
    return {str(n): float(x) for n, x in totals.items()}


def measure(u, v, original_u, original_v, rng, verify):
    site = np.arange(np.prod(SHAPE[:4])).reshape(SHAPE[:4])
    pairs, quads, error = open_rows(u, v, rng, site)
    pair_labels = components(pairs, site.size*4)
    extra = [quads[:, [0, i]] for i in range(1, 4)]
    hyper_labels = components(np.concatenate([pairs, *extra]), site.size*4)
    probes = 4*site[:, :, :-1, 1]+2
    # Contract active pair equations before eliminating the remaining quartic equations.
    ids = np.unique(np.concatenate([pair_labels[probes].ravel(), pair_labels[quads].ravel()]))
    quad_labels = np.searchsorted(ids, pair_labels[quads])
    rows = set()
    for a, b, c, d in quad_labels.tolist():
        mask = (1 << a) ^ (1 << b) ^ (1 << c) ^ (1 << d)
        if mask:
            rows.add(mask)
    basis = exchange_basis(rows)
    probe_labels = np.searchsorted(ids, pair_labels[probes])
    lookup = {}
    delta = u[:, :, :-1, 1, 2, 0] - v[:, :, :-1, 1, 2, 0]
    mu, vu = probe_conditional_moments(u)
    mv, vv = probe_conditional_moments(v)
    m4u, v4u = four_link_moments(original_u)
    m4v, v4v = four_link_moments(original_v)
    checks = {}
    if verify:
        gauged = four_link_moments(u)
        varied = original_u.copy()
        point = (2, 3, 4)
        varied[(*point, 0, 1)] = IDENTITY
        varied[(*point, 1, 2)] = -IDENTITY
        varied[2, 3, 5, 0, 1] = (.5, -.5, .5, -.5)
        varied[(*point, 0, 2)] = (0., 1., 0., 0.)
        changed = four_link_moments(varied)
        checks = dict(gauge=max(float(np.max(abs(a-b))) for a, b in zip(gauged, (m4u, v4u))),
                      changed_inner=max(float(abs(a[point]-b[point])) for a, b in zip(changed, (m4u, v4u))))
        if max(checks.values()) > 2e-12:
            raise ArithmeticError("four-link moment changed under a gauge rotation or changes of its inner links")
    laws = {"one": (mu-mv, vu+vv), "four": (m4u-m4v, v4u+v4v)}
    residual = {k: dict(leftover=float((m**2).mean()/2), removed=float(vsum.mean()/2))
                for k, (m, vsum) in laws.items()}
    output = []
    for gap in (1, 2, 3):
        shifted = np.roll(probe_labels, -gap, axis=0)
        fixed = np.empty_like(shifted, dtype=bool)
        for i, (a, b) in enumerate(zip(probe_labels.flat, shifted.flat)):
            key = (1 << int(a)) ^ (1 << int(b))
            if key not in lookup:
                lookup[key] = exchange_character(basis, key)[0] == 1
            fixed.flat[i] = lookup[key]
        hyper = hyper_labels[probes] == np.roll(hyper_labels[probes], -gap, axis=0)
        pair = probe_labels == shifted
        if np.any(pair & ~fixed) or np.any(fixed & ~hyper):
            raise ArithmeticError("rank event outside connectivity brackets")
        raw = delta * np.roll(delta, -gap, axis=0) / 2
        row = dict(gap=gap, count=int(raw.size), pair=int(pair.sum()), fixed=int(fixed.sum()),
                           hyper=int(hyper.sum()), raw=float(raw.mean()), projected=float((raw*fixed).mean()),
                           raw_square=float((raw**2).mean()), projected_square=float(((raw*fixed)**2).mean()))
        if gap in (2, 3):
            # No face couples the two interiors at these separations.
            for key, (m, vsum) in laws.items():
                second = m**2 + vsum
                integrated = m*np.roll(m, -gap, axis=0)/2
                original_second = second*np.roll(second, -gap, axis=0)/4
                if np.any(original_second < integrated**2):
                    raise ArithmeticError("negative conditional variance of the two-probe estimator")
                row[key] = dict(integrated=float(integrated.mean()), integrated_square=float((integrated**2).mean()),
                                conditional_original_square=float(original_second.mean()))
        output.append(row)
    return dict(pair_rows=len(pairs), quartic_rows=len(quads), contraction_rank=len(basis),
                face_error=error, four_link_checks=checks, residual=residual, gaps=output)


def run():
    archive = ROOT / "scalar/mixed_paired_cover_probe_data"
    signature = hashlib.sha256()
    results = []
    for first in (0, 2, 4, 6):
        for draw in (16, 48):
            fields = [load_tree_gauge(archive / f"chain{chain}_draw{draw}.f32", signature)
                      for chain in (first, first+1)]
            rng = np.random.default_rng(np.random.SeedSequence([SEED, first, draw]))
            result = measure(fields[0][0], fields[1][0], fields[0][1], fields[1][1], rng, first == 0 and draw == 16)
            drops = [next_buffer_drop(f[1], np.random.default_rng(np.random.SeedSequence([SEED, 7, first+j, draw])),
                                      check=(first, draw, j) == (0, 16, 0)) for j, f in enumerate(fields)]
            result["next_buffer_drop"] = {n: (drops[0][n]+drops[1][n])/2 for n in ("2", "5")}
            results.append(dict(chains=[first, first+1], draw=draw, tree_error=max(f[2] for f in fields), **result))
    print(json.dumps(dict(beta=BETA, shape_tzyx=SHAPE[:4], seed=SEED, archive_sha256=signature.hexdigest(),
                          records=results), indent=2))


if __name__ == "__main__":
    run()
