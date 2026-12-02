"""Recheck two positive windows on the 16 archived ordinary Wilson fields."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from scalar.thermal_spectral_window_pilot import SHAPE, spatial_probe, summarize


def audit():
    folder = Path(__file__).with_name("mixed_paired_cover_probe_data")
    fingerprint = sha256()
    per_chain = []
    max_residual = 0.0
    for chain in range(8):
        by_draw = []
        for draw in (16, 48):
            raw = (folder / f"chain{chain}_draw{draw}.f32").read_bytes()
            fingerprint.update(raw)
            links = np.frombuffer(raw, dtype="<f4").reshape(SHAPE).astype(np.float64)
            lengths = np.linalg.norm(links, axis=-1, keepdims=True)
            if np.max(np.abs(lengths - 1)) > 1e-6:
                raise ValueError("unexpected archive link norm")
            probe = spatial_probe(links / lengths)
            early, middle, late = [np.mean(probe * np.roll(probe, j, axis=0))
                                   for j in (1, 2, 3)]
            q1 = early - 2*middle + late
            q2 = 2*(middle - late)
            future = np.roll(probe, -1, axis=0) - np.roll(probe, -2, axis=0)
            past = np.roll(probe, 1, axis=0) - np.roll(probe, 2, axis=0)
            max_residual = max(max_residual, abs(q2 - np.mean(past * future)))
            by_draw.append((q1, q2))
        per_chain.append(np.mean(by_draw, axis=0))
    if fingerprint.hexdigest() != "9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4":
        raise ValueError("the archive differs from the published 16 snapshots")
    if max_residual > 1e-14:
        raise ArithmeticError("site reflection and trace curvature disagree")
    band = (Fraction(2, 3), Fraction(3, 4))
    result = {}
    for start, values in enumerate(np.asarray(per_chain).T, 1):
        stats = summarize(values)
        upper = Fraction(str(stats["working_95"][1]))
        floor = min((x**start + x**(4-start))*(1-x)**2 for x in band)
        stats["floor"] = str(floor)
        stats["weighted_upper"] = float(min(Fraction(1), upper / floor))
        result[str(start)] = stats
    return dict(archive_sha256=fingerprint.hexdigest(), n_chains=8, draws_per_chain=2,
                site_reflection_max_absolute_error=max_residual,
                bands_by_start=result,
                simultaneous_two_upper_min=min(s["weighted_upper"] for s in result.values()))


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
