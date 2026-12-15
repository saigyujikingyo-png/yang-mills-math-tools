"""Audit the independent Lean file in memory, optionally with four negative controls."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
EXPORTS = {
    "Table.defect_identity", "Table.sharp_bound", "Table.row_cap", "Table.modulus",
    "check_one", "check_binary", "decode", "moment_bound", "weighted_tail",
    "low_count", "pressure_sum", "product_error", "normalized_power",
}
BASIS = {"propext", "Quot.sound", "Classical.choice"}
CHANGES = [
    ("sharp", "P.loss ≤ 1 - 1/P.K := by", "P.loss ≤ 1 - 2/P.K := by"),
    ("moments", "* K^n * spread u := by", "* K^n * spread u / 2 := by"),
    ("scale", "(16^r-1)/15 * a n", "(15^r-1)/15 * a n"),
    ("witness", "binary.loss = 9/85", "binary.loss = 8/85"),
]


def runner():
    env = dict(os.environ)
    libs = HERE.parents[1] / "VerifiedCore" / ".lake" / "packages"
    if not env.get("LEAN_PATH") and (libs / "mathlib").is_dir():
        env["LEAN_PATH"] = os.pathsep.join(str(p) for p in sorted(libs.glob("*/.lake/build/lib/lean")))
    local = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.32.0" / "bin" / "lean"
    lean = env.get("LEAN_BIN") or (str(local) if local.is_file() else shutil.which("lean"))
    if not lean:
        raise SystemExit("Supply LEAN_BIN and a compiled mathlib in LEAN_PATH.")
    version = subprocess.check_output([lean, "--version"], text=True, env=env).strip()
    if "version 4.32.0," not in version:
        raise SystemExit(version)
    print(version)
    return lambda src: subprocess.run(
        [lean, "-DwarningAsError=true", "--stdin"], input=src, text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, timeout=180,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative", action="store_true")
    args = parser.parse_args()
    run = runner()
    src = (HERE / "Collapse.lean").read_text(encoding="utf-8")
    if re.search(r"\b(sorry|admit|axiom|native_decide|unsafe)\b", src):
        raise SystemExit("Unexpected proof shortcut or declaration.")
    result = run(src)
    if result.returncode:
        raise SystemExit(result.stdout)
    reports = re.findall(r"'Collapse117\.([^']+)' depends on axioms:\s*\[([^\]]*)\]", result.stdout)
    if {k for k, _ in reports} != EXPORTS or len(reports) != len(EXPORTS):
        raise SystemExit(result.stdout)
    for name, basis in reports:
        if not set(basis.split(", ")) <= BASIS:
            raise SystemExit(f"{name} used {basis}")
    print(f"audited exports={len(reports)}, no extra axioms")
    if args.negative:
        for name, old, new in CHANGES:
            if src.count(old) != 1:
                raise SystemExit(f"ambiguous mutation {name}")
            mutated = run(src.replace(old, new))
            if not mutated.returncode or "error" not in mutated.stdout:
                raise SystemExit(f"unexpected mutation result {name}\n{mutated.stdout}")
            print(f"rejected {name}")


if __name__ == "__main__":
    main()
