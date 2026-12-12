"""Replay the independent certificate. By default this only reads the package."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from audit import numerical_threshold, one_site, returns_check
from cube import raw_cube

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--emit",action="store_true",help="print the canonical certificate JSON")
    parser.add_argument("--lean",action="store_true",help="also check the scalar Lean statements")
    parser.add_argument("--upstream",type=Path,help="verify the original sources under a project root")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    eps,threshold = numerical_threshold()
    report = {
        "noncommuting":returns_check(), "ordered_spectrum":threshold,
        "two_cube":raw_cube(), "one_site_three_loops":one_site(eps),
    }
    encoded = json.dumps(report,indent=2,sort_keys=True)+"\n"
    if args.emit:
        print(encoded,end="")
        return
    if (HERE/"report.json").read_bytes()!=encoded.encode():
        raise SystemExit("Rebuilt certificate differs from report.json")
    if args.upstream:
        source = args.upstream.resolve()/"math_tools/handoffs/2026-12-10"
        for path,digest in {
            "least-response/PR.md":"3207daa341d1104b3cdd0b79f56de696248e2b048705d94efbab96d8e09e493d",
            "least-response/KINETIC.md":"45dc42dae83350c793d2689afe5876074e94c8d57b2478a636a4163a9c53ddd6",
            "least-response.zip":"8412a2432364038cc839c14527cb4ecc76e5c2bf35ad9eaf3c0e1c25343c6cab",
        }.items():
            assert hashlib.sha256((source/path).read_bytes()).hexdigest()==digest,path
        subprocess.run([sys.executable,"-B",str(source/"least-response/returns.py")],check=True)
    if args.lean:
        lean = shutil.which("lean") or str(Path.home()/".elan/bin/lean")
        subprocess.run([lean,"GaussReturn.lean"],cwd=HERE,check=True)
    print("Verified 10626 plaquette quartets, 14 three-column raw moments, two Krylov depths,")
    print("the 2^3 all-sector inertia and both one-site full magnetic ratios.")


if __name__=="__main__":
    main()
