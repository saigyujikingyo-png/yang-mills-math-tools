"""Even-diagonal representation of SU(2) Wilson theory. Checks use the standard library.

The archive subcommand also needs NumPy and the frozen Wilson links.
"""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import asin, comb, exp, factorial, pi
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[4]
IDENTITY = (1, 0, 0, 0)
BASIS = tuple(tuple(sign * int(i == j) for i in range(4))
              for j in range(4) for sign in (1, -1))


def conjugate(q):
    return (q[0], -q[1], -q[2], -q[3])


def multiply(q, p):
    a, b, c, d = q
    w, x, y, z = p
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def cycle_coefficient(labels):
    # Haar integrates polynomials of degree <=2 in each vertex quaternion here.
    total = 0
    for rest in product(BASIS, repeat=len(labels)-1):
        vertices = (IDENTITY, *rest, IDENTITY)
        term = 1
        for left, right, label in zip(vertices[:-1], vertices[1:], labels, strict=True):
            link = multiply(left, conjugate(right))
            term *= sum(x*y for x, y in zip(label, link, strict=True))
        total += term
    return Fraction(total, len(BASIS)**(len(labels)-1))


def check_geometry(periods):
    sites = list(product(*(range(length) for length in periods)))
    def step(a, i, delta):
        v = list(a)
        v[i] = (v[i] + delta) % periods[i]
        return tuple(v)

    stars = Counter()
    plaquettes = Counter()
    for n in sites:
        if sum(n) % 2:
            for i, j in combinations(range(4), 2):
                for a, b in product((-1, 1), repeat=2):
                    stars[tuple(sorted((step(n, i, a), step(n, j, b))))] += 1
        for i, j in combinations(range(4), 2):
            p, q = step(n, i, 1), step(n, j, 1)
            even_pair = (p, q) if sum(n) % 2 else (n, step(p, j, 1))
            plaquettes[tuple(sorted(even_pair))] += 1
    assert set(stars) == set(plaquettes)
    assert set(stars.values()) == {2} and set(plaquettes.values()) == {1}
    return len(plaquettes)


def exact_checks():
    geometry = {str(periods): check_geometry(periods) for periods in ((4,)*4, (4, 4, 6, 8))}
    cycles = {}
    for labels in ((IDENTITY,)*3, (IDENTITY,)*4, (BASIS[2], BASIS[4], BASIS[6]),
                   (IDENTITY, BASIS[2], BASIS[4], BASIS[6])):
        loop = IDENTITY
        for label in labels:
            loop = multiply(loop, label)
        got = cycle_coefficient(labels)
        assert got == Fraction(loop[0], 4**(len(labels)-1))
        cycles[f"length {len(labels)}, holonomy {loop[0]}"] = str(got)

    # Noncentral gamma moment formula, used to check repeated-face contact removal.
    for c in (Fraction(0), Fraction(2, 7), Fraction(13, 5)):
        for k in range(9):
            def moment(j):
                return factorial(j)*sum(comb(j+1, j-m)*c**m/factorial(m) for m in range(j+1))
            laguerre = sum(Fraction((-1)**j*comb(k+1,k-j), factorial(j))*moment(j)
                           for j in range(k+1))
            assert laguerre == (-c)**k/factorial(k)

    # Taylor's lower polynomial bounds e^(25/2), with only positive terms.
    rate = Fraction(25, 2)
    lower_exp = sum(rate**j/factorial(j) for j in range(33))
    assert lower_exp > 19600*(1+rate)
    path_bound = Fraction(2*46, 140)
    assert path_bound == Fraction(23,35) < Fraction(2,3)
    lower_exp_32 = sum(Fraction(32)**j/factorial(j) for j in range(65))
    assert lower_exp_32 > 33*1200**4
    assert 24 < 5**2 and Fraction(48*5,1200) == Fraction(1,5)
    assert Fraction(24**2*12,1200**2) < Fraction(7,100)**2
    curvature = {beta: str(1-Fraction(beta)/2) for beta in ("2.299188", "2.510363")}
    return dict(original_faces_equal_auxiliary_edges=geometry, star_cycle_derivatives=cycles,
                contact_laguerre_orders_through=8, origin_potential_hessian=curvature,
                gaussian_radius_threshold="2 beta + 5 sqrt(beta)",
                bad_edge_probability_upper="1/19600", adjacency_degree_upper=46,
                majority_bad_simple_path_rate_upper=str(path_bound),
                bad_star_radius_threshold="2 beta + 8 sqrt(beta)",
                star_graph_degree=24, majority_bad_simple_star_path_rate_upper="1/5",
                spatial_star_graph_degree=12, reflected_cut_relative_error_rate_upper="7/100")


def gapless_control():
    # Unit-variance Gaussian time process with modes of mass 2^-k and weight 63*64^-k.
    # The sign process is the centered magnetic plaquette difference in the card.
    def correlation(t):
        partial = sum(63*2.**(-6*k)*exp(-t*2.**-k) for k in range(1,121))
        return 2*asin(partial)/pi
    scaled = {}
    for j in (2,4,8,12,16,24):
        t = 2**j
        c = correlation(t)
        scaled[j] = correlation(2*t)/(c*c*2**(5*j)*(j+1))
    return dict(gaussian_inverse_fifth_moment="63", sign_inverse_fifth_moment_upper="63",
                gaussian_correlation_series_absolute_truncation_error="<= 2^-720",
                dyadic_overlap_over_n1_Ward_allowance=scaled)


def cut_budget(stars, starts, gamma, delta):
    if stars < 1 or starts < 1 or not (0 < gamma <= 1 and 0 < delta <= 1):
        raise ValueError("need positive counts and both assumed lower bounds in (0,1]")
    rate = Fraction(7,100)
    eps = min(Fraction(1), starts*rate**stars/(1-rate))
    result = dict(minimum_path_length=stars, starting_points=starts, cut_error_upper=str(eps),
                  assumed_kept_compression_defect=str(gamma), assumed_Ward_slack=str(delta))
    if eps >= gamma:
        return {**result, "positive_bound":False}
    defect = (gamma-eps)/(1-eps)
    return {**result, "positive_bound":True, "original_return_defect_lower":str(defect),
            "source_transfer_endpoint_upper":str(1-delta*defect)}


def archive(data, samples):
    import numpy as np
    sys.path.insert(0, str(ROOT))
    from scalar.radial_shell_pilot import AXIS, SHAPE, multiply as qmul

    reference = json.loads(Path(__file__).with_name("honeycomb-box.json").read_text())["sha256"]
    beta = 2.299188
    volume = int(np.prod(SHAPE[1:4]))
    parity = np.where(np.indices(SHAPE[:4]).sum(axis=0) % 2 == 0, 1., -1.)
    inverse = np.array([1., -1., -1., -1.])
    field_hashes = {}
    max_reroute_error = 0.
    max_stagger_error = 0.
    by_chain = []
    # Three magnetic planes for the translation test, all six for the noise cost.
    for chain in range(8):
        draws = []
        for draw in (16, 48):
            name = f"chain{chain}_draw{draw}.f32"
            raw = (data/name).read_bytes()
            field_hashes[name] = sha256(raw).hexdigest()
            assert field_hashes[name] == reference[name]
            u = np.frombuffer(raw, dtype="<f4").reshape(SHAPE).astype(float)
            norm = np.linalg.norm(u, axis=-1, keepdims=True)
            assert np.max(abs(norm-1)) < 2e-6
            u /= norm
            first, second, noise, sampled_noise = [], [], [], []
            magnet, magnet_noise, sampled_magnet = {}, {}, {}
            for i, j in combinations(range(4), 2):
                current_i, current_j = u[..., i, :], u[..., j, :]
                far_i = np.roll(current_i, -1, AXIS[j])
                far_j = np.roll(current_j, -1, AXIS[i])
                path_a = qmul(current_i, far_j)
                path_b = qmul(current_j, far_i)
                square = np.sum(path_a*path_b, axis=-1)
                from_odd_a = qmul(current_i*inverse, current_j)
                from_odd_b = qmul(far_j, far_i*inverse)
                from_odd = np.sum(from_odd_a*from_odd_b, axis=-1)
                max_reroute_error = max(max_reroute_error, float(np.max(abs(square-from_odd))))
                mean = beta*np.where(parity[..., None] > 0, path_a+path_b, from_odd_a+from_odd_b)
                variance = 2/beta**2 + 2*(1+square)/beta
                first.append(np.mean(square))
                second.append(np.mean(square**2))
                noise.append(np.mean(variance))
                if i > 0:
                    stagger = (square*parity).mean(axis=(1,2,3))
                    shifted = (np.roll(square,1,AXIS[1])*parity).mean(axis=(1,2,3))
                    max_stagger_error = max(max_stagger_error, float(np.max(abs(shifted+stagger))))
                is_probe = (i, j) in ((1,3), (2,3))
                if is_probe:
                    magnet[i,j] = square.mean(axis=(1,2,3))
                    magnet_noise[i,j] = np.mean(variance)
                    sampled_magnet[i,j] = []
                rng = np.random.default_rng([241202, chain, draw, i, j])
                for _ in range(samples):
                    y = mean + np.sqrt(beta)*rng.standard_normal(mean.shape)
                    radial = np.sum(y*y,axis=-1)/(2*beta**2)-2/beta-1
                    sampled_noise.append(np.mean((radial-square)**2))
                    if is_probe:
                        sampled_magnet[i,j].append(radial.mean(axis=(1,2,3)))
            def lag_two(v):
                return volume*np.mean(v*np.roll(v,-2,axis=-1))
            magnet_diff = magnet[1,3]-magnet[2,3]
            sampled_diff = np.array(sampled_magnet[1,3])-np.array(sampled_magnet[2,3])
            draws.append([np.mean(first), np.mean(second), np.mean(noise), np.mean(sampled_noise),
                          sum(magnet_noise.values()), lag_two(magnet_diff), lag_two(sampled_diff)])
        by_chain.append(np.mean(draws,axis=0))
    assert max_reroute_error < 2e-14 and max_stagger_error < 2e-14
    rows = np.array(by_chain)
    keys = ("mean_plaquette","raw_second_moment","predicted_extra_variance",
            "gaussian_noise_square_check","magnetic_difference_scaled_contact",
            "magnetic_difference_lag2_conditional","magnetic_difference_lag2_sampled")
    statistics = {key: dict(mean=float(values.mean()), chain_se=float(values.std(ddof=1)/np.sqrt(8)))
                  for key, values in zip(keys, rows.T, strict=True)}
    raw_var = statistics["raw_second_moment"]["mean"]-statistics["mean_plaquette"]["mean"]**2
    return dict(beta=beta, shape_tzyx=SHAPE[:4], chains=8, draws_per_chain=2,
                gaussian_draws_per_field=samples, rng="NumPy default_rng [241202,chain,draw,i,j]",
                original_hashes=field_hashes, statistics=statistics, raw_pooled_variance=raw_var,
                extra_over_raw_variance=statistics["predicted_extra_variance"]["mean"]/raw_var,
                chain_means=rows.tolist(), max_odd_even_plaquette_error=max_reroute_error,
                max_stagger_translation_error=max_stagger_error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=("check","control","archive","budget"), default="check", nargs="?")
    parser.add_argument("--data",type=Path,default=ROOT/"scalar/mixed_paired_cover_probe_data")
    parser.add_argument("--draws",type=int,default=4)
    parser.add_argument("--stars",type=int)
    parser.add_argument("--starts",type=int,default=1)
    parser.add_argument("--gamma",type=Fraction)
    parser.add_argument("--ward-delta",type=Fraction)
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("--draws must be positive")
    if args.task == "check":
        result = exact_checks()
    elif args.task == "control":
        result = gapless_control()
    elif args.task == "budget":
        if None in (args.stars,args.gamma,args.ward_delta):
            parser.error("budget requires --stars, --gamma and --ward-delta; the last two are hypotheses")
        result = cut_budget(args.stars,args.starts,args.gamma,args.ward_delta)
    else:
        result = archive(args.data, args.draws)
    print(json.dumps(result, indent=2, sort_keys=True))
