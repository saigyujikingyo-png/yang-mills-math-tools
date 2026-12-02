"""Conditional entropy of the first closed face(s) on ordinary Wilson circles."""

import argparse
import hashlib
import json
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import ive
from scipy.stats import t


DATA = Path(__file__).resolve().parent / "mixed_paired_spatial_pin_entropy_data"
BETA = 2.299188
SIZES = (1, 4, 16, 64)


def orbital_density(a, radius, n):
    """Density relative to conjugacy-class Haar; the last axis is the angle."""
    angle = np.pi * (np.arange(n) + 0.5) / n
    weights = 2.0 / n * np.sin(angle) ** 2
    radial = np.sqrt(np.maximum(0., (radius - a) * (radius + a)))
    argument = radial[..., None] * np.sin(angle)
    sinc = np.divide(np.sinh(argument), argument, out=np.ones_like(argument),
                     where=argument > 1e-12)
    normalizer = np.divide(2 * ive(1, radius) * np.exp(radius), radius,
                           out=np.ones_like(radius), where=radius > 1e-12)
    density = np.exp(a[..., None] * np.cos(angle)) * sinc / normalizer[..., None]
    assert np.max(np.abs(density @ weights - 1.)) < 3e-13
    return density, weights


def sym_integrand(first, second):
    return 0.5 * (first - second) * (np.log(first) - np.log(second))


def grouped_kl(density, weights, size):
    groups = density.reshape(2, -1, size, 24, len(weights)).mean(axis=2)
    return float((sym_integrand(*groups) @ weights).mean())


def integrate(a, radius, n, pair):
    d, w = orbital_density(a, radius, n)
    result = {f"U{s}": grouped_kl(d, w, s) for s in SIZES}
    assert all(result[f"U{s}"] + 1e-13 >= result[f"U{v}"]
               for s, v in zip(SIZES, SIZES[1:]))
    result["first32"] = grouped_kl(d[:, :32], w, 32)
    result["last32"] = grouped_kl(d[:, 32:], w, 32)
    if pair:
        costs = []
        for base in range(0, 24, 6):
            for direction in range(3):
                i, j = base + direction, base + direction + 3
                # The same environment is used for both factors in each component.
                joint = np.stack([d[c, :, i, :].T @ d[c, :, j, :] / 64
                                  for c in range(2)])
                assert np.max(np.abs((joint @ w) @ w - 1)) < 3e-13
                costs.append(w @ sym_integrand(*joint) @ w)
        result["pair"] = float(np.mean(costs))
        result["pair_minus_product"] = result["pair"] - 2*result["U64"]
    return result


def profile(v):
    v = np.array(v)
    se = np.std(v, ddof=1) / np.sqrt(len(v))
    mean = float(v.mean())
    return dict(mean=mean, se=float(se), df=len(v)-1,
                upper95=float(mean + t.ppf(.95, len(v)-1) * se),
                interval95=(mean + t.ppf([.025, .975], len(v)-1) * se).tolist())


def group_difference(v, mask):
    a, b = v[mask], v[~mask]
    scale = a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b)
    return dict(group1=float(a.mean()), group0=float(b.mean()),
                diff=float(a.mean()-b.mean()), se=float(np.sqrt(scale)),
                z=float((a.mean()-b.mean())/np.sqrt(scale)))


def quadrature_bound(n, faces):
    """Bound the tensor product by a telescoping sum with one complex angle."""
    kappa = 6 * BETA
    strip = .07
    assert kappa * np.sinh(strip) < 1
    kstar = kappa * (np.cosh(strip) + faces - 1)
    log_bound = kstar + faces * kappa - np.log(np.cos(1.)) + np.pi/2
    supremum = 2 * np.exp(kstar) * log_bound * np.cosh(strip)**2
    return float(faces * 4 * supremum / np.expm1(2*n*strip))


def gaussian_example(m, physical_mass=8., cholesky=False):
    """One real 3+1 dimensional massive scalar. Spatial period is twice the time period."""
    length = 2*m
    wave = 4*np.sin(np.pi*np.arange(length)/length)**2
    q = (physical_mass/m)**2 + wave[:, None, None] + wave[None, :, None] + wave[None, None, :]
    energy = 2*np.arcsinh(np.sqrt(q)/2)
    c = 1/np.cosh(m*energy/2)
    g = 1/(2*np.sinh(energy)*np.tanh(m*energy/2))
    conditional, explained = g*(1-c*c), g*c*c
    total = float(np.sum(explained/conditional))
    first = float(explained.mean()/conditional.mean())
    res = dict(m=m, L=length, total=total, first=first, naive_times_V=first*length**3)
    if cholesky:
        coords = np.indices((length,)*3).reshape(3, -1)
        diff = tuple(i[:, None]-i[None, :] for i in coords)
        cov, pred = [np.fft.ifftn(a).real[diff] for a in (conditional, explained)]
        chol = np.linalg.cholesky(cov)
        white = solve_triangular(chol, pred, lower=True)
        white = solve_triangular(chol, white.T, lower=True).T
        congruence = np.diag(white)
        assert np.min(congruence) > -1e-13
        assert abs(congruence.sum()-total) < 3e-12
        assert abs(congruence[0]-first) < 1e-12
        res["ordered_plane_costs"] = congruence.reshape(length, -1).sum(axis=1).tolist()
    return res


def finite_order_check():
    """A strictly positive transfer with two revealed coordinates on the Y side."""
    generator = np.random.default_rng(34581)
    amplitudes = np.exp(generator.normal(0, 1, size=(6, 6)))
    transfer = amplitudes @ amplitudes.T + np.eye(6)
    joint = transfer**2
    joint /= joint.sum()
    rho = joint.sum(axis=1)
    independent = np.outer(rho, joint.sum(axis=0))
    mu = float(np.sum((joint-independent) * np.log(joint/independent)))
    two = joint.reshape(6, 2, 3)
    first = two.sum(axis=2)
    prior = first.sum(axis=0)
    conditional = first / rho[:, None]
    def kl(p, q):
        return np.sum(p * np.log(p/q))
    delta1 = sum(rho[x]*rho[y]*kl(conditional[x], conditional[y])
                 for x in range(6) for y in range(6))
    delta2 = wrong = 0.
    for s in range(2):
        posterior = first[:,s] / prior[s]
        laws = two[:,s,:] / first[:,s,None]
        for x in range(6):
            for y in range(6):
                cost = first[x,s] * kl(laws[x], laws[y])
                delta2 += rho[y] * cost
                wrong += posterior[y] * cost
    assert abs(mu - delta1 - delta2) < 1e-12 and abs(delta2 - wrong) > 1e-3
    return dict(mu=mu, first=float(delta1), second=float(delta2),
                second_if_both_anchors_posterior=float(wrong))


def run():
    manifest = json.loads((DATA/"sha256.json").read_text())
    results, err = [], {}
    for i in range(24):
        path = DATA/f"root{i:02d}.csv.gz"
        assert hashlib.sha256(path.read_bytes()).hexdigest() == manifest[path.name]["sha256"]
        raw = np.loadtxt(path, delimiter=",", skiprows=1).reshape(2,64,24,6)
        assert np.all(raw[..., 0] == i)
        for axis, coord in enumerate(np.indices((2,64,24))):
            assert np.array_equal(coord, raw[..., axis+1])
        a, radius = raw[...,4], raw[...,5]
        assert np.all(np.abs(a) <= radius + 2e-13) and radius.max() <= 6*BETA+2e-13
        fine, coarse = [integrate(a, radius, n, True) for n in (512, 256)]
        for name in fine:
            err[name] = max(err.get(name, 0.), abs(fine[name]-coarse[name]))
        fine["independent_gauge_staples"] = float(np.mean(radius*ive(2,radius)/ive(1,radius)))
        fine["root"] = i
        results.append(fine)
    v = {key: np.array([row[key] for row in results]) for key in results[0] if key != "root"}
    diag = {}
    for key in ("U64", "pair", "independent_gauge_staples"):
        ids = np.arange(24)
        diag[key] = dict(hot_minus_cold=group_difference(v[key], ids%2==1),
                         longer_minus_shorter=group_difference(v[key], ids%4>=2))
    diag["U32_late_minus_early"] = profile(v["last32"] - v["first32"])
    return dict(roots=results, summary={k:profile(x) for k,x in v.items()}, diagnostics=diag,
                quadrature_max_difference=err,
                analytic_quadrature_bound={str(n):[quadrature_bound(n, f) for f in (1,2)]
                                           for n in (256,512)},
                finite_positive_transfer=finite_order_check(),
                free_gaussian=[gaussian_example(m, cholesky=m<=4) for m in (2,4,8,16,32,64)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DATA/"results.json")
    args = parser.parse_args()
    result = run()
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    for k,v in result["summary"].items():
        print(f"{k:26s} {v['mean']:.9g} +/- {v['se']:.3g}  U95 {v['upper95']:.9g}")
    print("maximum angular grid difference", max(result["quadrature_max_difference"].values()))
