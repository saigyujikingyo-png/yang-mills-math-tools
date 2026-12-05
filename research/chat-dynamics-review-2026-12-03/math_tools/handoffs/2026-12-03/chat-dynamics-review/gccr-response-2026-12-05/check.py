#!/usr/bin/env python3
"""Cold replay frozen GCCR response controls; does not formalize the field theory."""

from pathlib import Path
import argparse
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
SUITES = (
    ("root", "check.py", "CHECKS.json", False),
    ("audit", "check.py", "CHECKS.json", False),
    ("physical", "check.py", "CHECKS.json", False),
    ("nonabelian", "check.py", "CHECKS.json", True),
    ("audit", "latest_check.py", "LATEST-CHECKS.json", False),
    ("nonabelian", "latest_check.py", "LATEST-CHECKS.json", True),
)


def compare(expected, actual, *, approximate=False, where="root"):
    if isinstance(expected, dict):
        assert isinstance(actual, dict) and expected.keys() == actual.keys(), where
        for key in expected:
            compare(expected[key], actual[key], approximate=approximate,
                    where=where + "." + key)
    elif isinstance(expected, list):
        assert isinstance(actual, list) and len(expected) == len(actual), where
        for index, (x, y) in enumerate(zip(expected, actual, strict=True)):
            compare(x, y, approximate=approximate, where=f"{where}[{index}]")
    elif isinstance(expected, float) and approximate:
        assert isinstance(actual, (int, float)), where
        assert math.isfinite(expected) and math.isfinite(actual), where
        assert math.isclose(expected, actual, rel_tol=1e-10, abs_tol=1e-11), (
            where, expected, actual)
    else:
        assert type(expected) is type(actual) and expected == actual, (
            where, expected, actual)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true",
                        help="record aggregate only after all frozen child reports match")
    args = parser.parse_args()
    assert sys.flags.optimize == 0, "Assertions must remain enabled"
    sources = json.loads((ROOT / "SOURCES.json").read_text())
    verified_inputs = 0
    for source in sources["source_cutoffs"]:
        for entry in source["files"]:
            raw = (ROOT / source["local_directory"] /
                   Path(entry["repository_path"]).name).read_bytes()
            blob = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
            assert blob == entry["git_blob_sha"], entry["repository_path"]
            assert hashlib.sha256(raw).hexdigest() == entry["sha256"], entry["repository_path"]
            verified_inputs += 1
    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OMP_NUM_THREADS"] = "1"
    results = {}
    with tempfile.TemporaryDirectory(prefix="wilson_gccr_") as tmp:
        work = Path(tmp)
        shutil.copytree(ROOT / "inputs", work / "inputs")
        for folder in {row[0] for row in SUITES}:
            (work / folder).mkdir()
            for script in (ROOT / folder).glob("*.py"):
                shutil.copy2(script, work / folder / script.name)
        for folder, script, report, approximate in SUITES:
            output = work / folder / report
            if output.exists():
                output.unlink()
            run = subprocess.run(
                [sys.executable, "-I", "-B", str(work / folder / script)],
                cwd=work / folder, env=env, text=True, capture_output=True,
                check=True, timeout=240)
            actual = json.loads(output.read_text() if output.exists() else run.stdout)
            expected_bytes = (ROOT / folder / report).read_bytes()
            expected = json.loads(expected_bytes)
            key = folder + "/" + script
            compare(expected, actual, approximate=approximate, where=key)
            results[key] = {
                "status": "pass",
                "comparison": "floats: 1e-10 relative / 1e-11 absolute; exact other fields"
                              if approximate else "exact parsed frozen report",
                "script_sha256": hashlib.sha256((ROOT / folder / script).read_bytes()).hexdigest(),
                "frozen_report_sha256": hashlib.sha256(expected_bytes).hexdigest(),
            }
    output = {
        "status": "pass",
        "verified_pinned_input_files": verified_inputs,
        "suites": results,
        "pinned_upstream_assertions": {"COL_66_68": 1648, "COL_69_71": 15046},
        "independent_counted_rational_checks": {"high_field": 142,
                                                 "contact_audit": 1861,
                                                 "latest_interface": 30},
        "additional_geometry_controls": "physical/check.py and both nonabelian scripts; see frozen detail",
        "decimal_scale_diagnostics_separate": True,
        "floating_quadrature_and_determinants_separate": True,
        "new_wilson_production_chains": 0,
        "lean_executed": False,
        "analytic_proofs_formalized_by_runner": False,
        "uniform_physical_mass_gap_certified": False,
    }
    if args.record:
        (ROOT / "CHECKS.json").write_text(json.dumps(output, indent=2) + "\n")
    else:
        compare(json.loads((ROOT / "CHECKS.json").read_text()), output)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
