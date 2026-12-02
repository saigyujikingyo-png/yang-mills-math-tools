"""An ordinary Wilson circle estimate of the squared conditional force averaged over every chord."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
if __package__:
    from .mixed_paired_last_plaquette import ANCHORS, BETA, HERE, sample, single_z, summary
else:
    from mixed_paired_last_plaquette import ANCHORS, BETA, HERE, sample, single_z, summary

DATA = HERE / "mixed_paired_spatial_force_probe_data"
SIDE = 12
CHORDS = 2*SIDE**3 + 1


def analyze():
    all_forces, ranks, hashes = [], [], {}
    chords = [(s, d) for s in range(SIDE**3) for d in (1, 2, 3)
              if not ((d == 1 and s % SIDE < SIDE-1)
                      or (d == 2 and s % SIDE == 0 and s//SIDE % SIDE < SIDE-1)
                      or (d == 3 and s % (SIDE*SIDE) == 0 and s//(SIDE*SIDE) < SIDE-1))]
    for i in range(24):
        path = DATA / f"root{i:02d}.csv.gz"
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        old = ANCHORS / f"root{i:02d}.f64"
        hashes["anchor/" + old.name] = hashlib.sha256(old.read_bytes()).hexdigest()
        with gzip.open(path, "rt") as f:
            data = np.loadtxt(f, delimiter=",", skiprows=1)
        expected = np.indices((2, 2, 2, 384)).reshape(4, -1).T
        assert data.shape == (3072, 12) and np.all(data[:, 0] == i)
        rank = int(data[0, 1])
        assert np.all(data[:, 1] == rank) and 0 <= rank < CHORDS
        assert np.all(data[:, 2:4] == chords[rank]) and np.array_equal(data[:, 4:8], expected)
        assert np.max(np.linalg.norm(data[:, 8:], axis=-1)) <= 6*BETA + 1e-12
        ranks.append(rank)
        all_forces.append(data[:, 8:].reshape(2, 2, 2, 384, 4))
    forces = np.stack(all_forces)

    def estimates(selected):
        avg = selected.mean(axis=-2)  # root, y, x, clone, quaternion
        delta = np.stack([avg[:, y, y] - avg[:, y, 1-y] for y in (0, 1)], axis=1)
        clone_sq = (delta**2).sum(axis=-1)
        scores = (delta[:, :, 0]*delta[:, :, 1]).sum(axis=-1).mean(axis=1)
        return scores, clone_sq.mean(axis=1)

    scores, positive_square = estimates(forces)
    half = [estimates(forces[:, :, :, :, i:i+192, :])[0] for i in (0, 192)]
    rank = np.array(ranks)
    bands = rank*4//CHORDS
    coefficient = float(np.exp(6*BETA)/single_z(6*BETA) * CHORDS / 6)
    result = {"side": SIDE, "period": 6, "beta": BETA, "total_chords": CHORDS,
              "records": int(np.prod(forces.shape[:-1])), "drawn_chord_ranks": ranks,
              "root_signed_cross_products": scores.tolist(), "primary": summary(scores),
              "positive_single_clone_squares": [summary(positive_square[:, c]) for c in (0, 1)],
              "inner_halves": [summary(h) for h in half],
              "outer_cold_hot": [summary(scores[i::2]) for i in (0, 1)],
              "rank_quartiles": [summary(scores[bands == q]) if (bands == q).sum() >= 2 else
                                 {"roots": int((bands == q).sum())} for q in range(4)],
              "mu_upper_coefficient": coefficient,
              "six_step_mu_target": .10828213848,
              "required_mean_force_square": .10828213848/coefficient,
              "required_root_mean_square": float(np.sqrt(.10828213848/coefficient))}
    (DATA/"results.json").write_text(json.dumps(result, indent=2) + "\n")
    (DATA/"sha256.json").write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: result[k] for k in ("primary", "positive_single_clone_squares",
                     "required_mean_force_square", "required_root_mean_square")}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["sample", "analyze"])
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.action == "sample":
        if args.binary is None or args.workers < 1:
            parser.error("sample requires --binary and positive --workers")
        sample(args.binary.resolve(), args.workers, DATA, 384)
    else:
        analyze()
