"""Read-only checks of paired data, the fixed confidence family and both model pairs."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np

import analyze
import controls

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def audit(lean):
    inputs = json.loads((HERE / "inputs.json").read_text())
    for name, pin in inputs["files"].items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != pin:
            raise ValueError(f"input differs: {name}")
    rebuilt = analyze.make()
    if rebuilt != json.loads((HERE / "report.json").read_text()):
        raise ValueError("frozen signed rows, diagnostics or covariance changed")
    for rows in rebuilt["confirmation"].values():
        cm = np.array(rows["chain_means"])
        errors = np.array(rows["covariance_of_mean"])
        centered = cm - cm.mean(axis=0)
        np.testing.assert_allclose(errors, centered.T @ centered / (24*23), rtol=2e-13, atol=1e-20)
        denom = rows["rows"]["Dc"]
        assert denom["lo"] < 0 < denom["hi"]
        assert all(g["lower"] < 0 < g["upper"] and g["share_lower"] == 0
                   for g in rows["gates"].values())
    control = controls.check(rebuilt)
    if lean:
        proof = (HERE / "ThirdGate.lean").read_text()
        names = [line.split()[1] for line in proof.splitlines() if line.startswith("theorem ")]
        assert len(names) == 11
        proof += "".join("\n#print axioms ThirdGate." + name for name in names)
        log = subprocess.check_output(["lean", "-DwarningAsError=true", "--stdin"], cwd=HERE,
                                      input=proof, text=True)
        if "sorryAx" in log or "Lean.ofReduceBool" in log:
            raise ValueError("untrusted arithmetic proof")
    print("Matched 1152 fields, 66 joint endpoints, 132 exact model memberships.")
    print("Reverse-arc floors", {k: out["reverse_arc"] for k, out in control.items()})
    if lean:
        print("11 Lean scalar assertions passed.")


if __name__ == "__main__":
    flags = argparse.ArgumentParser(description=__doc__)
    flags.add_argument("--lean", action="store_true")
    audit(flags.parse_args().lean)
