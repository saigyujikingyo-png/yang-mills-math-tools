"""Four-dimensional spherical-shell controls and the archived Wilson r=2a pilot."""
import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded
from scipy.special import ive, kve
from scipy.stats import t as student_t


def angular_kernel(r, s, degree, theta):
    distance_sq = (s - r) ** 2 + 4 * r * s * np.sin(theta / 2) ** 2
    integrand = np.sin(theta) * np.sin((degree + 1) * theta) / distance_sq
    return np.pi * np.mean(integrand) / (degree + 1)


def massive_rate(mass, r, degree=0, width=1):
    def log_ratio(radius):
        z = mass * radius
        order = degree + 1
        return np.log(ive(order, z)) - np.log(kve(order, z)) + 2 * z

    return (log_ratio(r + width) - log_ratio(r)) / (2 * width)


def radial_matrix_rate(mass, radius, spacing, outer=96):
    # Conjugating the degree-zero radial field by r^(3/2) gives V=3/(4r^2).
    sites = np.arange(1, round(outer / spacing)) * spacing
    bands = np.zeros((3, len(sites)))
    bands[0, 1:] = bands[2, :-1] = -1
    bands[1] = 2 + spacing ** 2 * (mass ** 2 + 0.75 / sites ** 2)
    index = [round(r / spacing) - 1 for r in (radius, radius + 1)]
    rhs = np.zeros((len(sites), 2))
    rhs[index, [0, 1]] = 1
    covariance = solve_banded((1, 1), bands, rhs)[index]
    return -np.log(covariance[0, 1] / np.sqrt(np.prod(np.diag(covariance))))


def free_controls():
    theta = (np.arange(8192) + 0.5) * np.pi / 8192
    cases = []
    largest_error = 0.0
    for r in (4, 16, 64, 128):
        rates = []
        for degree in (0, r):
            diagonal = angular_kernel(r, r, degree, theta) * angular_kernel(r + 1, r + 1, degree, theta)
            measured = angular_kernel(r, r + 1, degree, theta) / np.sqrt(diagonal)
            exact = np.exp(-(degree + 1) * np.log1p(1 / r))
            largest_error = max(largest_error, abs(measured - exact))
            rates.append(float(-np.log(measured)))
        cases.append(dict(radius=r, massless_degree_zero=rates[0], massless_degree_radius=rates[1],
                          mass_half_degree_zero=float(massive_rate(0.5, r))))
    exact64 = massive_rate(0.5, 64)
    errors = [float(abs(radial_matrix_rate(0.5, 64, h) - exact64)) for h in (1/40, 1/80, 1/160)]
    if largest_error > 1e-11 or errors[-1] > 5e-7 or not errors[-1] < errors[1] < errors[0]:
        raise ArithmeticError("independent radial controls disagree")
    return dict(width=1, rates=cases, max_massless_correlation_error=float(largest_error),
                mass_half_matrix_errors_r64=errors)


def gaussian_swap_controls():
    mass, radius, width = 2.0, 64.0, 1.0
    log_product = 0.0
    projected = {}
    for degree in range(5):
        rho = np.exp(-width * massive_rate(mass, radius, degree, width))
        single = np.sqrt(1 - rho ** 2)
        block = np.array([[1.0, rho], [rho, 1.0]])
        original = np.kron(np.eye(2), block)
        order = (0, 3, 2, 1)
        swapped = original[np.ix_(order, order)]
        log_affinity = (np.linalg.slogdet(original)[1] + np.linalg.slogdet(swapped)[1])/4
        log_affinity -= np.linalg.slogdet((original + swapped)/2)[1]/2
        if abs(np.exp(log_affinity) - single) > 1e-12:
            raise ArithmeticError("two-copy Gaussian determinant disagrees")
        log_product += (degree + 1) ** 2 * np.log1p(-rho ** 2) / 2
        projected[str(degree)] = float(np.exp(log_product))
    # Comparison with the massive line and the massless radial Green functions.
    # h=1+log(r) in units of the reference radius, theta=0.85.
    theta = 0.85
    widening = []
    for r in (4, 16, 64, 128, 1024):
        h = 1 + np.log(r)
        log_x = -2*(1-theta)*np.log1p(h/r)
        x = np.exp(log_x)
        log_loss_cap = (np.exp(-2*theta*mass*h) * x*(1+x) /
                        (2*(-np.expm1(-2*mass*h)) * (-np.expm1(log_x))**3))
        for degree in (0, 1, 4, 8):
            decay = h * massive_rate(mass, r, degree, h)
            if decay + 1e-11 < max(mass*h, (degree+1)*np.log1p(h/r)):
                raise ArithmeticError("radial Green-function comparison failed")
        widening.append(dict(r=r, width=float(h), full_affinity_lower=float(np.exp(-log_loss_cap))))
    return dict(mass=mass, radius=radius, width=width, through_degree=projected,
                widening_width_bounds=widening)


SHAPE = (6, 12, 12, 12, 4, 4)
# Link directions are (time, x, y, z), while array axes are (time, z, y, x).
AXIS = (0, 3, 2, 1)


def multiply(a, b):
    scalar = a[..., :1] * b[..., :1] - np.sum(a[..., 1:] * b[..., 1:], axis=-1, keepdims=True)
    vector = a[..., :1] * b[..., 1:] + b[..., :1] * a[..., 1:] + np.cross(a[..., 1:], b[..., 1:])
    return np.concatenate((scalar, vector), axis=-1)


def clover_energy(u):
    energy = np.zeros(u.shape[:4])
    face_mean = 0.0
    for mu, nu in itertools.combinations(range(4), 2):
        a, b = AXIS[mu], AXIS[nu]
        path1 = multiply(u[..., mu, :], np.roll(u[..., nu, :], -1, axis=a))
        path2 = multiply(u[..., nu, :], np.roll(u[..., mu, :], -1, axis=b))
        face = 1 - np.sum(path1 * path2, axis=-1)
        face_mean += face.mean() / 6
        pair = face + np.roll(face, 1, axis=a)
        energy += (pair + np.roll(pair, 1, axis=b)) / 24
    if abs(energy.mean() - face_mean) > 2e-13:
        raise ArithmeticError("clover and Wilson action means differ")
    return energy


def gauge_check(u, energy):
    g = np.random.default_rng(20261129).normal(size=(*u.shape[:4], 4))
    g /= np.linalg.norm(g, axis=-1, keepdims=True)
    inverse = g * np.array([1, -1, -1, -1])
    transformed = np.empty_like(u)
    for mu, axis in enumerate(AXIS):
        transformed[..., mu, :] = multiply(multiply(g, u[..., mu, :]), np.roll(inverse, -1, axis=axis))
    error = float(np.max(np.abs(clover_energy(transformed) - energy)))
    if error > 2e-12:
        raise ArithmeticError("site gauge transformation changed the observable")
    return error


def directional_products(energy, verify=False):
    center = energy - 0.4
    modes = np.fft.fftn(center)
    kernel = np.fft.ifftn(abs(modes) ** 2).real / center.size
    if verify:
        for shift in ((2, 0, 0, 0), (1, 1, 1, 1)):
            direct = (center * np.roll(center, shift, axis=(0, 1, 2, 3))).mean()
            if abs(direct - kernel[shift]) > 2e-13:
                raise ArithmeticError("Fourier and direct correlations differ")
    axis_values = [np.mean([kernel[tuple(sign*2 if i == axis else 0 for i in range(4))]
                            for sign in (-1, 1)]) for axis in range(4)]
    diagonal = np.mean([kernel[d] for d in itertools.product((-1, 1), repeat=4)])
    return np.array([center.mean(), axis_values[0], np.mean(axis_values[1:]), diagonal])


def estimates(rows):
    # Subtract a product of means from distinct chains, including in each jackknife sample.
    m = rows[:, 0]
    n = len(m)
    mean_squared = (m.sum() ** 2 - m @ m) / (n * (n - 1))
    temporal, spatial, diagonal = rows[:, 1:].mean(axis=0) - mean_squared
    axial = (temporal + 3 * spatial) / 4
    return np.array([temporal, spatial, axial, diagonal, axial - diagonal, (axial + 2 * diagonal) / 3])


def wilson_pilot(folder):
    rows = []
    input_hash = hashlib.sha256()
    errors = {}
    for chain in range(8):
        draws = []
        for draw in (16, 48):
            path = folder / f"chain{chain}_draw{draw}.f32"
            raw = path.read_bytes()
            input_hash.update(raw)
            u = np.frombuffer(raw, dtype="<f4").reshape(SHAPE).astype(np.float64)
            if np.max(np.abs(np.sum(u * u, axis=-1) - 1)) > 2e-6:
                raise ValueError(f"invalid SU(2) norm in {path.name}")
            energy = clover_energy(u)
            first = chain == 0 and draw == 16
            if first:
                errors["gauge_max_abs"] = gauge_check(u, energy)
            draws.append(directional_products(energy, first))
        rows.append(np.mean(draws, axis=0))
    rows = np.array(rows)
    result = estimates(rows)
    deletions = np.array([estimates(np.delete(rows, i, axis=0)) for i in range(len(rows))])
    stderr = np.sqrt((len(rows)-1) * np.mean((deletions - deletions.mean(axis=0)) ** 2, axis=0))
    critical = student_t.ppf(0.975, len(rows)-1)
    names = ("time_axis", "space_axes", "axes", "diagonals", "axes_minus_diagonals", "all_24")
    stats = {name: dict(mean=float(v), chain_jackknife_se=float(s),
                        working_95=[float(v-critical*s), float(v+critical*s)])
             for name, v, s in zip(names, result, stderr)}
    difference = rows[:, 1]/4 + 3*rows[:, 2]/4 - rows[:, 3]
    return dict(shape_tzyx=list(SHAPE[:4]), beta=2.299188, chains=len(rows), draws_per_chain=2,
                concatenated_snapshots_sha256=input_hash.hexdigest(), checks=errors, estimates=stats,
                chain_axis_minus_diagonal=difference.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--free-only", action="store_true")
    parser.add_argument("--snapshots", type=Path,
                        default=Path(__file__).with_name("mixed_paired_cover_probe_data"))
    args = parser.parse_args()
    output = {"free_controls": free_controls(), "full_shell_swap": gaussian_swap_controls()}
    if not args.free_only:
        output["wilson"] = wilson_pilot(args.snapshots)
    print(json.dumps(output, indent=2))
