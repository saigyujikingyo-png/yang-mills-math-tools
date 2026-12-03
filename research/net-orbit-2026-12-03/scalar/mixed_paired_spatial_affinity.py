"""Positive mixtures and independent density differences on random Wilson slice chords."""
import argparse
import concurrent.futures
import gzip
import hashlib
import itertools
import json
import os
from pathlib import Path

if __name__ == "__main__":
    for var in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
        os.environ[var] = "1"

import numpy as np
from numpy.polynomial.legendre import leggauss
if __package__:
    from .mixed_paired_last_plaquette import ANCHORS, BETA, HERE, sample, single_z, summary
else:
    from mixed_paired_last_plaquette import ANCHORS, BETA, HERE, sample, single_z, summary

DATA = HERE / "mixed_paired_spatial_affinity_data"
EXTRA = HERE / "mixed_paired_spatial_affinity_clone_data"
CHORDS = 3457
SIZES = (1, 16, 64, 256, 1024, 2048)
PAIRS = tuple(itertools.combinations(range(4), 2))


def rule(polar, azimuth):
    z, w = leggauss(polar)
    z = (z + 1)/2
    angle = 2*np.pi*(np.arange(azimuth)+.5)/azimuth
    s, a, b = np.meshgrid(z, angle, angle, indexing="ij")
    directions = np.stack((np.sqrt(1-s)*np.cos(a), np.sqrt(1-s)*np.sin(a),
                           np.sqrt(s)*np.cos(b), np.sqrt(s)*np.sin(b)), axis=-1)
    return directions.reshape(-1, 4), np.repeat(w/(2*azimuth**2), azimuth**2)


def kl_weight(p, q, derivative=False):
    r = (p-q)/q
    small = np.abs(r) < 2e-4
    keep = np.where(small, 1., r)
    weight = ((1+keep)*np.log1p(keep)-keep)/keep**2
    weight[small] = .5 + r[small]*(-1/6+r[small]*(1/12-r[small]/20))
    if np.any(weight <= 0) or not np.isfinite(weight).all():
        raise ArithmeticError("KL inverse weight")
    if not derivative:
        return weight/q
    prime = (2*keep-(2+keep)*np.log1p(keep))/keep**3
    prime[small] = -1/6+r[small]*(1/6+r[small]*(-3/20+2*r[small]/15))
    return weight/q, prime/q**2, (-weight-(1+r)*prime)/q**2


def crossed(means):
    # y, x, clone, angular node. Both orientations retain their original Y.
    p = means[[0, 1], [0, 1]]
    q = means[[0, 1], [1, 0]]
    differences = p-q
    u, v = np.sqrt(p), np.sqrt(q)
    wh = .5/(u+v)**2
    dhp, dhq = -wh/(u*(u+v)), -wh/(v*(u+v))
    wk, dkp, dkq = kl_weight(p, q, True)
    profiles = []
    for a, b in PAIRS:
        remaining = [i for i in range(4) if i != a and i != b]
        pc = p[:, remaining].mean(axis=1)
        qc = q[:, remaining].mean(axis=1)
        numerator = differences[:, a]*differences[:, b]
        hell = .5*numerator/(np.sqrt(pc)+np.sqrt(qc))**2
        kl = numerator*kl_weight(pc, qc)
        c, d = remaining
        def tangent(weight, dp, dq):
            return (weight[:, c] + weight[:, d]
                    + .5*(dp[:, c]*p[:, d]+dq[:, c]*q[:, d]+dp[:, d]*p[:, c]+dq[:, d]*q[:, c]))
        lower_h = numerator*tangent(wh, dhp, dhq)
        lower_k = numerator*tangent(wk, dkp, dkq)
        profiles.append(np.stack([v.mean(axis=0) for v in (hell, kl, lower_h, lower_k)]))
    profiles = np.stack(profiles)
    avg = profiles.mean(axis=0)
    return np.concatenate((avg[:2], profiles[0, :2], avg[2:]), axis=0)


def integrate(field, polar, azimuth, details):
    norms = np.linalg.norm(field, axis=-1)
    logs = np.log(single_z(norms)).ravel()
    sources = field.reshape(-1, 4)
    points, weights = rule(polar, azimuth)
    groups = SIZES if details else (2048,)
    mixtures = np.zeros(len(groups))
    cross = np.zeros((3 if details else 1, 6))
    for i in range(0, len(points), 160):
        u, w = points[i:i+160], weights[i:i+160]
        raw = (sources @ u.T)-logs[:, None]
        np.exp(raw, out=raw)
        kernel = raw.reshape(2, 2, 4, 1024, len(u))
        for idx, count in enumerate(groups):
            pooled = kernel[:, :, :2].reshape(2, 2, 2048//count, count, len(u)).mean(axis=3)
            squared = .5*(np.sqrt(pooled[:, 0])-np.sqrt(pooled[:, 1]))**2
            mixtures[idx] += squared.mean(axis=(0, 1)) @ w
        if details:
            halves = kernel.reshape(2, 2, 4, 2, 512, len(u)).mean(axis=4)
            for h in (0, 1):
                cross[h+1] += crossed(halves[:, :, :, h]) @ w
            means = halves.mean(axis=3)
        else:
            means = kernel.mean(axis=3)
        cross[0] += crossed(means) @ w
    return mixtures, cross


def one(root):
    fields, hashes = [], {}
    rank = None
    for extra, directory in enumerate((DATA, EXTRA)):
        name = f"root{root:02d}.csv.gz"
        raw = directory/name
        hashes[("extra/" if extra else "first/")+name] = hashlib.sha256(raw.read_bytes()).hexdigest()
        with gzip.open(raw, "rt") as fh:
            ary = np.loadtxt(fh, delimiter=",", skiprows=1)
        labels = np.indices((2, 2, 2, 1024)).reshape(4, -1).T
        labels[:, 2] += 2*extra
        if (ary.shape != (8192, 12) or not np.array_equal(ary[:, 4:8], labels)
                or not np.all(ary[:, 0] == root) or not np.all(ary[:, 1] == ary[0, 1])):
            raise ValueError("incomplete conditional trajectory")
        if extra and rank != int(ary[0, 1]):
            raise ValueError("different chords in independent streams")
        rank = int(ary[0, 1])
        fields.append(ary[:, 8:].reshape(2, 2, 2, 1024, 4))
    anchor = ANCHORS/f"root{root:02d}.f64"
    hashes["anchor/"+anchor.name] = hashlib.sha256(anchor.read_bytes()).hexdigest()
    field = np.concatenate(fields, axis=2)
    if np.linalg.norm(field, axis=-1).max() > 6*BETA+2e-13:
        raise ValueError("source above Wilson bound")
    a, b = field[:, 0, :2], field[:, 1, :2]
    factor = single_z(np.linalg.norm((a+b)/2, axis=-1))
    exact = 1-(factor/np.sqrt(single_z(np.linalg.norm(a, axis=-1))*single_z(np.linalg.norm(b, axis=-1)))).mean()
    mix, cross = integrate(field, 16, 24, True)
    fine_mix, fine_cross = integrate(field, 24, 32, False)
    if np.max(np.diff(mix)) > 2e-14:
        raise ArithmeticError("nested mixture convexity")
    return {"root": root, "rank": rank, "mixture": mix.tolist(), "cross": cross.tolist(),
            "single_exact": float(exact), "mixture_fine": float(fine_mix[0]),
            "cross_fine": fine_cross[0].tolist(), "hashes": hashes}


def analyze(workers):
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(one, range(24)))
    mixtures = np.array([r["mixture"] for r in rows])
    cross = np.array([r["cross"] for r in rows])
    ranks = np.array([r["rank"] for r in rows])
    probe = HERE/"mixed_paired_spatial_force_probe_data"/"results.json"
    if probe.exists():
        assert np.array_equal(ranks, json.loads(probe.read_text())["drawn_chord_ranks"])
    goal = (1-np.sqrt(.94636))/CHORDS
    result = {"period": 6, "side": 12, "beta": BETA, "roots": 24, "source_records": 24*16384,
              "chords": CHORDS, "hellinger_per_chord_target": float(goal),
              "kl_per_chord_target": .10828213848/CHORDS,
              "positive_mixture": {str(n): summary(mixtures[:, j]) for j, n in enumerate(SIZES)},
              "clone_hellinger": summary(cross[:, 0, 0]), "clone_oriented_KL": summary(cross[:, 0, 1]),
              "tangent_population_lower": [summary(cross[:, 0, k]) for k in (4, 5)],
              "one_assignment": [summary(cross[:, 0, k]) for k in (2, 3)],
              "first_last_half": [[summary(cross[:, j, k]) for k in (0, 1)] for j in (1, 2)],
              "rank_quartiles": [[summary(cross[ranks*4//CHORDS == q, 0, k]) for k in (0, 1)]
                                 for q in range(4)],
              "root_max_single_kernel_quadrature_error": max(abs(r["single_exact"]-r["mixture"][0]) for r in rows),
              "root_max_main_fine_discrepancy": max(abs(r["mixture_fine"]-r["mixture"][-1]) for r in rows),
              "root_max_cross_fine_discrepancy": np.max(np.abs(cross[:, 0]-np.array([r["cross_fine"] for r in rows])), axis=0).tolist(),
              "rows": [{k: v for k, v in r.items() if k != "hashes"} for r in rows]}
    (DATA/"results.json").write_text(json.dumps(result, indent=2)+"\n")
    (DATA/"sha256.json").write_text(json.dumps({k: v for r in rows for k, v in r["hashes"].items()},
                                              indent=2, sort_keys=True)+"\n")
    print(json.dumps({key: result[key] for key in ("positive_mixture","clone_hellinger","clone_oriented_KL",
                                                    "hellinger_per_chord_target","root_max_cross_fine_discrepancy")}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["sample","extra","analyze"])
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("positive worker count required")
    if args.action == "analyze":
        analyze(args.workers)
    else:
        if args.binary is None:
            parser.error("sampling requires --binary")
        extra = args.action == "extra"
        sample(args.binary.resolve(), args.workers, EXTRA if extra else DATA,
               1024, "density-extra" if extra else "density")
