"""A fixed two-step conditional-force combination trained and tested on separate Wilson chains."""

import argparse
import json

from scipy.stats import t

from scalar.mixed_band_bridge_relax import CHAINS, COLS, DATA, I, ROOT, read
from scalar.mixed_slice_measure import Estimator


def for_batch(name):
    calibration = json.loads((ROOT / "mixed_wilson_measure_data/refine-t6.json").read_text())
    chains = [[read(name, seam, chain) for chain in range(CHAINS)] for seam in range(3)]
    return Estimator(6, chains, calibration)


def freeze():
    estimates = for_batch("a")
    first = I[COLS.index("G1")]
    second = I[COLS.index("G2")]
    gain = estimates.linear(0, first)
    curvature = estimates.linear(0, 2 * first - second)
    weight = min(4., max(1., gain["value"] / curvature["value"])) if curvature["value"] > 0 else 1.
    return {"training_batch": "a", "weight": weight, "gain_one": gain, "curvature": curvature}


def evaluate(frozen):
    estimates = for_batch("b")
    weight = frozen["weight"]
    first = I[COLS.index("G1")]
    second = I[COLS.index("G2")]
    raw = I[COLS.index("F0sq")]
    extra = (2 * weight - 2 * weight**2) * first + (weight**2 - 1) * second
    gain = estimates.linear(0, extra)
    return {"validation_batch": "b", "weight": weight, "df": estimates.df,
            "D2": estimates.linear(0, raw - second),
            "combined_cost": estimates.linear(0, raw - second - extra),
            "gain_beyond_D2": gain,
            "gain_lower95": gain["value"] - t.ppf(.95, estimates.df) * gain["se"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("freeze", "evaluate"))
    args = parser.parse_args()
    frozen_path = DATA / "polynomial-a.json"
    if args.command == "freeze":
        result = freeze()
        target = frozen_path
    else:
        result = evaluate(json.loads(frozen_path.read_text()))
        target = DATA / "polynomial-b.json"
    contents = json.dumps(result, indent=2) + "\n"
    if target.exists() and target.read_text() != contents:
        raise ValueError(f"Saved result differs from independent recomputation: {target.name}")
    if not target.exists():
        target.write_text(contents)
    print(contents)


if __name__ == "__main__":
    main()
