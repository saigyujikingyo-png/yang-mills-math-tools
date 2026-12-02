"""Exact enumeration of a finite positive transfer model for four Wilson labels.

Run from the project root with python3 scalar/mixed_slice_observation.py.
The model tests the geometry and the information identities, not SU(2) dynamics.
"""

from itertools import product
from math import exp, gcd, tanh

import numpy as np


CORNERS = tuple(product(range(2), repeat=2))


def qmul(a, b):
    """Hamilton product with scalar component first, as in slabs/heatbath.cpp."""
    real = a[..., :1] * b[..., :1] - (a[..., 1:] * b[..., 1:]).sum(-1, keepdims=True)
    imag = a[..., :1] * b[..., 1:] + a[..., 1:] * b[..., :1] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((real, imag), axis=-1)


def qinv(a):
    return a * np.array([1., -1., -1., -1.])


def pull(array, j, step):
    return np.roll(array, (-step*j[0], -step*j[1]), axis=(0, 1))


def wilson_log_displacement(spatial, temporal, step, beta):
    """Log convolution q in (5) for real Wilson fields, stable for large beta.

    spatial[t] has shape (L,L,L,3,4), temporal[t] (L,L,L,4), in x,y,z
    order. Each quaternion has unit norm and starts with its real component.
    To compute (6), pass the inferred z, rather than X_0, at spatial[0].
    """
    if len(spatial) != len(temporal) + 1 or len(temporal) == 0:
        raise ValueError("A nonempty band requires one more spatial slice than temporal layer")
    side = spatial[0].shape[0]
    if any(x.shape != (side, side, side, 3, 4) for x in spatial):
        raise ValueError("Inconsistent spatial link arrays")
    if any(h.shape != (side, side, side, 4) for h in temporal):
        raise ValueError("Inconsistent temporal link arrays")
    order = side // gcd(side, step)
    if order < 2:
        raise ValueError("The four-corner step must act nontrivially")
    group = tuple(product(range(order), repeat=2))
    result = None
    for t, time_links in enumerate(temporal):
        upper = [pull(spatial[t+1], v, step) for v in group]
        scores = np.empty((len(group), len(group)))
        for l, offset in enumerate(group):
            H = pull(time_links, offset, step)
            head = np.stack([np.roll(H, -1, axis=i) for i in range(3)], axis=-2)
            transported = qmul(qmul(qinv(H)[..., None, :], spatial[t]), head)
            for k, endpoint in enumerate(upper):
                scores[l, k] = beta * (transported * endpoint).sum()
        weights = np.logaddexp.reduce(scores, axis=0).reshape(order, order)
        weights -= np.logaddexp.reduce(weights.ravel())
        if result is None:
            result = weights
        else:
            terms = [result[j] + np.roll(weights, j, axis=(0, 1)) for j in group]
            result = np.logaddexp.reduce(terms)
            result -= np.logaddexp.reduce(result.ravel())
    return result


def log_local_weight(log_q):
    spread = float(log_q.max() - log_q.min())
    return np.log(4.) - spread - 2 * np.log1p(exp(-spread))


def four_corner_score(log_q):
    """Conditional signed mean when the initial representative was the anchor z."""
    even = np.logaddexp(log_q[0, 0], log_q[-1, -1])
    odd = np.logaddexp(log_q[0, -1], log_q[-1, 0])
    return tanh((even-odd)/2)


class SquareSlice:
    """Translation and cubic reflection on a two-coordinate finite slice."""

    def __init__(self, side=3):
        self.side = side
        self.points = np.array(list(product(range(side), repeat=2)))
        count = len(self.points)
        # Positive holding probability, symmetric nearest-neighbour walk and refresh.
        self.kernel = 0.60 * np.eye(count) + np.full((count, count), 0.10 / count)
        indices = np.arange(count)
        for step in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            self.kernel[self.translate(step), indices] += 0.075
        assert np.linalg.eigvalsh(self.kernel).min() > 0
        np.testing.assert_allclose(self.kernel.sum(axis=0), 1)

    def index(self, points):
        wrapped = points % self.side
        return wrapped[:, 0] * self.side + wrapped[:, 1]

    def translate(self, vector):
        return self.index(self.points + np.array(vector))

    def orientation(self, vector):
        """Push-forward which takes the canonical positive seam to vector."""
        dx, dy = vector
        points = self.points.copy()
        if dx == 0 and dy != 0:
            points = points[:, ::-1]
        return self.index(points * [(-1 if dx < 0 else 1), (-1 if dy < 0 else 1)])

    def arc(self, steps, signed=False):
        kernel = np.linalg.matrix_power(self.kernel, steps)
        return sum(
            ((-1) ** sum(d) if signed else 1) * kernel[:, self.translate(d)]
            for d in CORNERS
        ) / 4

    def cut(self, t, period):
        arc = self.arc(t)
        mass = arc * self.arc(period - t)
        return mass / mass.sum(), self.arc(t, signed=True) / arc


def check_seams(model, period, b, h):
    """Reconstruct an anchored, spatially asymmetric score from the three chains."""
    kernel_b = np.linalg.matrix_power(model.kernel, b)
    middle = np.linalg.matrix_power(model.kernel, period - 2 * b)
    kernel_n = np.linalg.matrix_power(model.kernel, period)
    counts = np.zeros(3, dtype=int)
    weights = np.zeros(3)
    direct = np.zeros(3)
    canonical = np.zeros(3)
    axial_numerator = np.zeros(3)
    for d, e in product(CORNERS, repeat=2):
        shift = tuple(y - x for x, y in zip(d, e))
        kind = sum(v != 0 for v in shift)
        canonical_shift = ((0, 0), (1, 0), (1, 1))[kind]
        rot = model.orientation(shift)
        origin = model.translate(tuple(-x for x in d))[rot]
        raw_h = h[np.ix_(rot, origin)]
        parity_d, parity_e = (-1) ** sum(d), (-1) ** sum(e)
        native = (
            kernel_b[:, model.translate(d)][:, None, :]
            * middle[:, :, None]
            * kernel_b[:, model.translate(e)][None, :, :]
        )
        source = (
            kernel_b[:, None, :]
            * middle[:, :, None]
            * kernel_b[:, model.translate(canonical_shift)][None, :, :]
        )
        mass = np.trace(kernel_n[:, model.translate(canonical_shift)])
        np.testing.assert_allclose(native.sum(), mass)
        np.testing.assert_allclose(source.sum(), mass)
        dh = h[:, None, :] - h[None, :, :]
        raw_dh = raw_h[:, None, :] - raw_h[None, :, :]
        # The first moment tests the anchor, the other two test both reflected cuts.
        direct += [parity_d * (native * h[:, None, :]).sum(),
                   (parity_d - parity_e) * (native * dh).sum(), (native * dh**2).sum()]
        canonical += [parity_d * (source * raw_h[:, None, :]).sum(),
                      (parity_d - parity_e) * (source * raw_dh).sum(),
                      (source * raw_dh**2).sum()]
        axial_numerator[kind] += (parity_d - parity_e) * (source * raw_dh).sum()
        counts[kind] += 1
        weights[kind] += mass
    np.testing.assert_array_equal(counts, [4, 8, 4])
    np.testing.assert_allclose(canonical, direct, atol=2e-14)
    np.testing.assert_array_equal(axial_numerator[[0, 2]], [0, 0])
    return canonical / weights.sum(), weights / weights.sum()


def cell_score(mass, g, cells):
    """Signed cell averages and a deterministic cell-range error bound."""
    lower, correction = 0.0, 0.0
    for cell in np.unique(cells):
        include = cells == cell
        p = mass[include].sum()
        mean = (mass[include] * g[include]).sum() / p
        lower += p * mean**2
        correction += p * np.ptp(g[include])**2 / 4
    truth = (mass * g**2).sum()
    assert lower - 1e-14 <= truth <= lower + correction + 1e-14
    return lower, correction


def check_exchange(model, period, b, c, h):
    """Compare the score to the actual loss, with the two centre-side cuts fixed."""
    kb = model.arc(b)
    gb = model.arc(b, signed=True) / kb
    gc = model.arc(c, signed=True) / model.arc(c)
    bridge = np.linalg.matrix_power(model.kernel, c - b)
    middle = np.linalg.matrix_power(model.kernel, period - 2 * c)
    zplus = (model.arc(b) * model.arc(period - b)).sum()
    numerator = denominator = squared_residual = 0.0
    for y, yp in product(range(len(bridge)), repeat=2):
        electric = np.outer(bridge[y], bridge[yp])
        weight = np.minimum(1., electric.T / electric)
        for z in range(len(bridge)):
            law = middle[y, yp] * np.outer(kb[:, z], kb[:, z]) * electric / zplus
            dh = h[:, z, None] - h[None, :, z]
            dg = gb[:, z, None] - gb[None, :, z]
            residual = dg - gc[y, z] + gc[yp, z]
            np.testing.assert_allclose((law * weight * dh).sum(), 0, atol=1e-16)
            numerator += (law * weight * dg * dh).sum()
            denominator += (law * weight * dh**2).sum()
            squared_residual += (law * residual**2).sum()
    return numerator**2 / (2 * denominator), squared_residual / 2


def check_circle(period):
    model = SquareSlice()
    b, c = 1, 2
    mass_b, gb = model.cut(b, period)
    mass_c, gc = model.cut(c, period)
    vb, vc = (mass_b * gb**2).sum(), (mass_c * gc**2).sum()
    i, j = np.indices(gb.shape)
    h = gb + 0.17 * np.sin(0.71 * i + 0.4 * j) + 0.11 * np.cos(0.5 * j - i)
    plain, fractions = check_seams(model, period, b, h)
    paired, _ = check_seams(model, period, b, gb)
    arc = model.arc(b)
    joint = arc[:, None, :] * np.linalg.matrix_power(model.kernel, period - 2*b)[:, :, None]
    joint *= arc[None, :, :]
    joint /= joint.sum()
    u_n = (joint * gb[:, None, :] * gb[None, :, :]).sum()
    np.testing.assert_allclose(paired[1:], 2 * (vb - u_n), atol=1e-13)
    assert plain[1] ** 2 / (2 * plain[2]) <= vb - u_n + 1e-14
    bound, loss = check_exchange(model, period, b, c, h)
    np.testing.assert_allclose(loss, vb - vc)
    assert 0 < bound <= loss + 1e-14
    if period % 2 == 0:
        mid_mass, mid_g = model.cut(period // 2, period)
        np.testing.assert_allclose((mid_mass * mid_g**2).sum(), u_n)
    fine = np.arange(gb.size).reshape(gb.shape)
    coarse = ((i - j) % 3) + 3 * (j % 2)
    coarse_score, error = cell_score(mass_c, gc, coarse)
    early, _ = cell_score(mass_b, gb, fine)
    late, final_error = cell_score(mass_c, gc, fine)
    assert early - coarse_score - error <= loss + 1e-14
    np.testing.assert_allclose([early - late, final_error], [loss, 0])
    print(f"N={period}: strata={np.round(fractions, 6)}, V_b={vb:.8f}, V_c={vc:.8f}, "
          f"u={u_n:.8f}, cut-swap lower={bound:.8f}, target={loss:.8f}")


def check_likelihood_control():
    corners = np.array([1, -1, -1, 1])
    base = np.array([1.3, 0.55, 0.2, 1.1])
    for bound in (0.01, 0.5, 2.2):
        for tilts in product((-bound, 0, bound), repeat=4):
            shifted = base * np.exp(tilts)
            before = corners @ base / base.sum()
            after = corners @ shifted / shifted.sum()
            assert abs(before - after) <= 2*tanh(bound / 2) + 1e-14


def check_orbit_bound(model, period, b, c):
    """The observed temporal mark gives oriented convolutions, including the sign."""
    count = len(model.kernel)
    eye = np.eye(count)
    # The two marks have opposite directed biases. Only their mean is reversible.
    skew = eye[model.translate((-1, 0))] - eye[model.translate((1, 0))]
    channels = (model.kernel + 0.045 * skew, model.kernel - 0.045 * skew)
    assert all(channel.min() > 0 for channel in channels)
    mass_b, gb = model.cut(b, period)
    mass_c, gc = model.cut(c, period)
    vb, vc = (mass_b * gb**2).sum(), (mass_c * gc**2).sum()
    future = model.arc(period - c)
    zplus = (model.arc(c) * future).sum()
    delta = 0.0
    upper = 0.0
    normalization = 0.0
    for marks in product(range(len(channels)), repeat=c):
        matrix = eye
        for mark in marks:
            matrix = channels[mark] @ matrix
        fourier = np.ones((model.side, model.side), dtype=complex)
        for mark in marks:
            p = channels[mark][:, 0].reshape(model.side, model.side)
            fourier *= np.fft.fft2(p)
        q = np.fft.ifft2(fourier).real
        plus = np.zeros_like(matrix)
        minus = np.zeros_like(matrix)
        for d in CORNERS:
            displacement = (model.points[:, None, :] - model.points[None, :, :] - d) % model.side
            candidate = q[displacement[:, :, 0], displacement[:, :, 1]]
            np.testing.assert_allclose(candidate, matrix[:, model.translate(d)], atol=2e-15)
            plus += candidate / 4
            minus += candidate * ((-1) ** sum(d)) / 4
        joint = plus * future / (len(channels)**c * zplus)
        normalization += joint.sum()
        upper += (joint * (minus / plus)**2).sum()
    np.testing.assert_allclose(normalization, 1.)
    assert upper > vc + 1e-12
    early = model.arc(b)
    for marks in product(range(len(channels)), repeat=c-b):
        transition = eye
        for mark in marks:
            transition = channels[mark] @ transition
        low, high = transition.min(), transition.max()
        weight = 4 * low * high / (low + high)**2
        for y, z in product(range(count), repeat=2):
            density = early[:, z] * transition[y] * future[y, z]
            density /= len(channels)**(c-b) * zplus
            conditional = density / density.sum()
            np.testing.assert_allclose((early[:, z] * gb[:, z]).sum(), 0., atol=1e-15)
            second = conditional @ gb[:, z]**2
            variance = second - (conditional @ gb[:, z])**2
            assert variance + 1e-14 >= weight * second
            delta += weight * (density @ gb[:, z]**2)
    assert vb - vc + 1e-14 >= delta > 0
    print(f"Side {model.side}, b={b}, c={c}: V_c={vc:.8f}, marked upper={upper:.8f}, "
          f"weighted local lower={delta:.8f}, true loss={vb-vc:.8f}")


def check_wilson_quaternions():
    """Compare all four scores to a direct two-layer SU(2) plaquette enumeration."""
    rng = np.random.default_rng(72103)

    def haar(shape):
        raw = rng.normal(size=shape+(4,))
        return raw / np.linalg.norm(raw, axis=-1, keepdims=True)

    spatial = [haar((3, 3, 3, 3)) for _ in range(3)]
    temporal = [haar((3, 3, 3)) for _ in range(2)]
    group = tuple(product(range(3), repeat=2))
    beta = 0.48
    log_q = wilson_log_displacement(spatial, temporal, 1, beta)
    candidates = []
    for d in CORNERS:
        total = 0.
        for k in group:
            factors = []
            for t, (before, after) in enumerate(((d, k), (k, (0, 0)))):
                bottom = pull(spatial[t], before, 1)
                top = pull(spatial[t+1], after, 1)
                weights = []
                for l in group:
                    H = pull(temporal[t], l, 1)
                    head = np.stack([np.roll(H, -1, axis=i) for i in range(3)], axis=-2)
                    loop = qmul(qmul(qmul(H[..., None, :], top), qinv(head)), qinv(bottom))
                    weights.append(exp(beta * loop[..., 0].sum()))
                factors.append(np.mean(weights))
            total += factors[0] * factors[1]
        candidates.append(total)
    candidates = np.array(candidates)
    predicted = np.exp(np.array([log_q[-i, -j] for i, j in CORNERS]))
    np.testing.assert_allclose(candidates/candidates.sum(), predicted/predicted.sum(), rtol=2e-14)
    signed = candidates @ [1, -1, -1, 1] / candidates.sum()
    np.testing.assert_allclose(four_corner_score(log_q), signed, atol=2e-14)
    moved = [spatial[0], pull(spatial[1], (1, -1), 1), spatial[2]]
    moved_H = [pull(temporal[0], (0, 1), 1), pull(temporal[1], (2, 1), 1)]
    np.testing.assert_allclose(wilson_log_displacement(moved, moved_H, 1, beta), log_q)
    print(f"Raw SU(2) band, two steps, L=3: conditional score={signed:.8f}, "
          f"local orbit weight={exp(log_local_weight(log_q)):.8f}")
    # The Wilson conditional chain moving the four labels and the middle translation.
    p0 = np.exp(wilson_log_displacement(spatial[:2], temporal[:1], 1, beta))
    p1 = np.exp(wilson_log_displacement(spatial[1:], temporal[1:], 1, beta))
    pairs = tuple(product(CORNERS, group))
    weights = np.array([p0[j[0]-d[0], j[1]-d[1]]*p1[-j[0], -j[1]] for d, j in pairs])
    pi = weights/weights.sum()
    labels = np.array([(-1)**sum(d) for d, _ in pairs])
    same_pos = np.array([[x[1] == y[1] for y in pairs] for x in pairs])
    same_label = np.array([[x[0] == y[0] for y in pairs] for x in pairs])
    redraw_label = same_pos * pi[None, :]
    redraw_label /= redraw_label.sum(1, keepdims=True)
    redraw_pos = same_label * pi[None, :]
    redraw_pos /= redraw_pos.sum(1, keepdims=True)
    sweep = redraw_label @ redraw_pos
    np.testing.assert_allclose(pi @ sweep, pi, atol=1e-15)
    np.testing.assert_allclose(pi @ labels, signed, atol=2e-14)
    upper = []
    for m in (0, 1, 2, 6, 40):
        conditional_mean = np.linalg.matrix_power(sweep, m) @ labels
        upper.append(float(pi @ conditional_mean**2))
    assert all(a+2e-14 >= b for a, b in zip(upper, upper[1:]))
    np.testing.assert_allclose(upper[-1], signed**2, atol=2e-14)
    print(f"Wilson translation-orbit clones: U_2={upper[2]:.8f}, "
          f"U_6={upper[3]:.8f}, fixed-orbit limit={signed**2:.8f}")


def check_stationary_clones():
    """A nonreversible, label-then-slice Gibbs sweep on the actual finite test bridge."""
    model = SquareSlice()
    count = len(model.kernel)
    period, b, c = 8, 1, 2
    mass_b, gb = model.cut(b, period)
    mass_c, gc = model.cut(c, period)
    vb, vc = (mass_b*gb**2).sum(), (mass_c*gc**2).sum()
    truth = vb-vc
    d_index, a_index = np.indices((len(CORNERS), count))
    d_index, a_index = d_index.ravel(), a_index.ravel()
    signs = np.array([(-1)**sum(d) for d in CORNERS])[d_index]
    n_steps = 41
    clone_gram = np.zeros((n_steps, 3, 3))
    score_sums = np.zeros(2)
    remainder = np.zeros(n_steps)
    late_gram = np.zeros((3, 3))
    late_cross = np.zeros(3)
    late_second = 0.
    worst_imbalance = 0.
    t = 1.37
    for y, z in product(range(count), repeat=2):
        initial = np.array([model.translate(d)[z] for d in CORNERS])
        weights = model.kernel[a_index, initial[d_index]] * model.kernel[y, a_index]
        pi = weights / weights.sum()
        same_a = a_index[:, None] == a_index[None, :]
        same_d = d_index[:, None] == d_index[None, :]
        label = same_a * pi[None, :]
        label /= label.sum(axis=1, keepdims=True)
        position = same_d * pi[None, :]
        position /= position.sum(axis=1, keepdims=True)
        kernel = label @ position
        np.testing.assert_allclose(pi @ kernel, pi, atol=1e-15)
        flow = pi[:, None] * kernel
        worst_imbalance = max(worst_imbalance, np.abs(flow-flow.T).max())
        exact_h = gb[a_index, z]
        h = 0.65*exact_h + 0.16*np.sin(a_index-z) + 0.24*np.cos(z)
        fields = np.column_stack((signs, h, exact_h))
        score_sums += mass_c[y, z] * (pi @ (2*signs[:, None]*fields[:, 1:]-fields[:, 1:]**2))
        unc = np.sqrt(t) * (signs-h/2) + h/np.sqrt(t)
        opposite = np.sqrt(t) * (signs-h/2) - h/np.sqrt(t)
        late_basis = np.array([1., np.cos(z), np.cos(y-z)])
        late_gram += mass_c[y, z] * np.outer(late_basis, late_basis)
        late_cross += mass_c[y, z] * (pi @ opposite) * late_basis
        late_second += mass_c[y, z] * (pi @ opposite)**2
        witness_residual = exact_h-h
        fixed = pi @ (witness_residual - pi @ witness_residual)**2 + (pi @ opposite)**2/2
        running = fields.copy()
        for m in range(n_steps):
            clone_gram[m] += mass_c[y, z] * (running.T @ (pi[:, None]*running))
            transformed = np.sqrt(t)*(running[:, 0]-running[:, 1]/2)+running[:, 1]/np.sqrt(t)
            remainder[m] += mass_c[y, z] * (fixed + (pi @ (transformed - pi @ unc)**2)/2)
            if (m, y, z) in ((1, 0, 1), (4, 0, 1)):
                power = np.linalg.matrix_power(kernel, m)
                pair_law = power.T @ (pi[:, None]*power)
                np.testing.assert_allclose(fields.T @ pair_law @ fields,
                                           running.T @ (pi[:, None]*running), atol=2e-15)
                backwards = np.linalg.matrix_power(position @ label, m)
                np.testing.assert_allclose(pi[:, None] * (backwards @ power), pair_law, atol=2e-15)
            running = kernel @ running
    assert worst_imbalance > 1e-3
    assert (np.linalg.eigvalsh(clone_gram[:-1]-clone_gram[1:]) >= -2e-13).all()
    upper = clone_gram[:, 0, 0]
    np.testing.assert_allclose(upper[[0, 1, -1]], [1, vb, vc], atol=2e-13)
    all_bounds = []
    for h_column in (1, 2):
        A, B, C = upper, clone_gram[:, 0, h_column], clone_gram[:, h_column, h_column]
        cost = B-C/2 + np.sqrt(np.maximum(C*(A-B+C/4), 0))
        optimized = score_sums[h_column-1]-cost
        assert (np.diff(optimized) >= -2e-13).all()
        assert (optimized <= truth+2e-13).all()
        assert (optimized >= score_sums[h_column-1]-A-2e-13).all()
        all_bounds.append(optimized)
        if h_column == 1:
            a, hcoef = np.sqrt(t), 1/np.sqrt(t)-np.sqrt(t)/2
            fixed_bound = score_sums[0]-(a*a*A + 2*a*hcoef*B+hcoef*hcoef*C)/2
            np.testing.assert_allclose(fixed_bound + remainder, truth, atol=2e-13)
            finite_dictionary = late_cross @ np.linalg.solve(late_gram, late_cross)
            assert late_second + 1e-14 >= finite_dictionary > 0
            assert (fixed_bound+finite_dictionary/2 <= truth+2e-13).all()
    np.testing.assert_allclose(all_bounds[1][-1], truth, atol=2e-13)
    print(f"Nonreversible two-arm clone: V_c={vc:.8f}, U_2={upper[2]:.8f}, "
          f"U_5={upper[5]:.8f}, proxy lower (m=2,5,40)="
          f"{str(np.round(all_bounds[0][[2,5,-1]], 8))}, exact-witness limit={truth:.8f}")


def check_false_clone_contrast():
    """Conditional independence given a parent is weaker than given only the cut."""
    sig = np.array([1., 1., -1., -1.])
    early = np.array([1., -1., 1., -1.])
    partition = np.zeros((4, 4))
    partition[0, 0] = 1
    partition[1:, 1:] = 1/3
    kernel = (partition+np.full((4, 4), 1/4))/2
    h = -early
    cross = (sig @ h - (kernel @ sig) @ (kernel @ h))/4
    denom = (h @ h - (kernel @ h) @ (kernel @ h))/4
    unjustified = cross**2 / denom
    np.testing.assert_allclose(unjustified, 1/132)
    assert sig @ early == 0
    print(f"Uncorrected clone contrast={unjustified:.8f}, exact local loss=0")


def main():
    check_circle(8)
    check_circle(9)
    check_likelihood_control()
    check_orbit_bound(SquareSlice(3), 9, 1, 3)
    check_orbit_bound(SquareSlice(4), 9, 1, 3)
    check_wilson_quaternions()
    check_stationary_clones()
    check_false_clone_contrast()
    n = 1000
    rho = exp(-1/n)
    ratio = (1-rho**(n-2)) / (1-rho**2)
    assert ratio > 300
    print(f"Uncorrected central loss / first local loss at N={n}: {ratio:.6f}")


if __name__ == "__main__":
    main()
