"""Simultaneous lower bounds from the two archived Wilson bridge experiments."""
import json
from pathlib import Path

import numpy as np

from .paired_survival_equal_third import certificate
from .paired_survival_orbit import bounds


HERE = Path(__file__).resolve().parent


def product_bounds(chains, tail):
    values = np.asarray(chains, dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Chain means must be finite and nonnegative")
    lower = np.zeros(values.shape[1])
    positive = (values > 0).all(axis=0)
    lower[positive] = np.exp(
        (np.log(tail) + np.log(values[:, positive]).sum(axis=0)) / len(values)
    )
    return lower


def joint_bounds():
    short = json.loads((HERE / "paired_survival_orbit_data/strata.json").read_text())
    long = json.loads((HERE / "paired_survival_equal_third_data/results.json").read_text())
    second_inputs, third_inputs = {}, {}
    for run in short:
        second_inputs[run["side"]] = [
            np.asarray(seam["chain_means"]) for seam in run["ordinary_axial_diagonal"]
        ]
    for run in long:
        third_inputs[run["side"]] = [
            np.asarray(seam["whole_chain_means"])[:, :2] for seam in run["strata"]
        ]
    for runs, shape in ((second_inputs, (8, 3)), (third_inputs, (16, 2))):
        if set(runs) != {3, 6} or any(
            len(strata) != 3 or any(x.shape != shape for x in strata)
            for strata in runs.values()
        ):
            raise ValueError("Archived inputs do not match the two study designs")
    # All 30 coordinates were defined by the original experiments.
    tail = .05 / 30
    result = {}
    for side in sorted(second_inputs):
        second = bounds([product_bounds(x, tail) for x in second_inputs[side]])
        third = certificate([product_bounds(x, tail) for x in third_inputs[side]])
        result[side] = {
            "second_relative_loss_lower": second["second_relative_loss_lower"],
            "third_relative_loss_lower": third["third_relative_loss_lower"],
        }
    return result


if __name__ == "__main__":
    print(json.dumps(joint_bounds(), indent=2))
