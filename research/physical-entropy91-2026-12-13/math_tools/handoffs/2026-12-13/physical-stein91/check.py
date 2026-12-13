"""Reproduce every calculation in physical-stein91. No output files are needed.

Run with python3 -B. Use --site-only for the SU(2) rational certificate,
which does not require NumPy or SciPy.
"""
import argparse
import json
import os
from pathlib import Path
import re
import sys


def links():
    here = Path(__file__).resolve().parent
    card = json.loads((here/"card.json").read_text())
    for kind, suffix in (("notes", "*.md"), ("code", "*.py")):
        expected = {p.name for p in here.glob(suffix)}
        listed = {Path(p).name for p in card[kind]}
        assert expected <= listed, (kind, expected-listed)
    print("Card", len(card["notes"]), "notes and", len(card["code"]), "scripts")
    count = 0
    for page in sorted(here.glob("*.md")):
        source = page.read_text()
        for name in re.findall(r"\]\(([^)]+)\)", source):
            if not name.startswith(("https://", "http://", "../", "#")):
                assert (here/name.split("#")[0]).is_file(), (page.name, name)
                count += 1
        assert source.count(r"\[") == source.count(r"\]"), page.name
        assert source.count(r"\(") == source.count(r"\)"), page.name
    print("Local links", count)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--site-only", action="store_true")
    parser.add_argument("--skip-archive", action="store_true")
    parser.add_argument("--archive-dir", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O so that certificate assertions are checked.")
    sys.dont_write_bytecode = True
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    import site_bound
    site_bound.main()
    if args.site_only:
        print("SU(2) rational checks passed")
        return
    import arm_check
    import parity_check
    import gauge_check
    import radial_check
    import ribbon_check
    import predict_check
    import bit_check
    import open_local_check
    import readout_check
    for module in (arm_check, parity_check, gauge_check, radial_check, ribbon_check,
                   predict_check, bit_check, open_local_check, readout_check):
        module.test()
    if not args.skip_archive:
        import archive_check
        archive_check.test(args.archive_dir)
    links()
    print("All available checks passed")


if __name__ == "__main__":
    main()

