"""Three time separations for a spatial plaquette probe on the archived Wilson circle."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student_t

from scalar.radial_shell_pilot import AXIS, SHAPE, multiply


def spatial_probe(links):
    """A single-time gauge-invariant observable in [0, 1] at each origin."""
    probe = np.zeros(links.shape[:4])
    for mu, nu in combinations((1, 2, 3), 2):
        first = multiply(links[..., mu, :], np.roll(links[..., nu, :], -1, axis=AXIS[mu]))
        second = multiply(links[..., nu, :], np.roll(links[..., mu, :], -1, axis=AXIS[nu]))
        probe += (1 - np.sum(first * second, axis=-1)) / 6
    return probe


def summarize(scores):
    mean = float(scores.mean())
    se = float(scores.std(ddof=1) / np.sqrt(len(scores)))
    width = float(student_t.ppf(0.975, len(scores) - 1) * se)
    return dict(per_chain=scores.tolist(), mean=mean, chain_se=se, working_95=[mean-width, mean+width])


def main():
    folder = Path(__file__).with_name("mixed_paired_cover_probe_data")
    chain_moments = []
    fingerprint = sha256()
    for chain in range(8):
        draws = []
        for index in (16, 48):
            raw = (folder / f"chain{chain}_draw{index}.f32").read_bytes()
            fingerprint.update(raw)
            links = np.frombuffer(raw, dtype="<f4").reshape(SHAPE).astype(np.float64)
            norms = np.linalg.norm(links, axis=-1, keepdims=True)
            if np.max(np.abs(norms - 1)) > 1e-6:
                raise ValueError("archived link has an unexpected norm")
            probe = spatial_probe(links / norms)
            draws.append([np.mean(probe * np.roll(probe, lag, axis=0)) for lag in (1, 2, 3)])
        chain_moments.append(np.mean(draws, axis=0))
    if fingerprint.hexdigest() != "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4":
        raise ValueError("the archived ensemble differs from the documented pilot")
    moments = np.array(chain_moments)
    q = 0.5
    edge = (q + 1/q) / 2
    early, middle, late = moments.T
    forward = (1 + q)*middle - q*early - late
    midpoint = (1 + edge)*middle - 0.5*early - (edge + 0.5)*late
    print(json.dumps(dict(q=q, shape_tzyx=list(SHAPE[:4]), snapshots_sha256=fingerprint.hexdigest(),
                          correlations=moments.mean(axis=0).tolist(), forward=summarize(forward),
                          midpoint=summarize(midpoint), curvature=summarize(early-2*middle+late)),
                     indent=2))


if __name__ == "__main__":
    main()
