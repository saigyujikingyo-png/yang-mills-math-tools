"""Read-only check of the stored rational examples and optional Lean arithmetic."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import omitted

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--lean",action="store_true")
    args=parser.parse_args()
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,filename=line.split("  ",1)
        assert hashlib.sha256((HERE.parent/"slow-bridge-transfer"/filename).read_bytes()).hexdigest()==digest
    report=omitted.report()
    assert report==json.loads((HERE/"report.json").read_text())
    print("Checked",report["exact_comparisons"],"rational comparisons, three controls and two archived heat caps.")
    if args.lean:
        src=(HERE/"Omitted.lean").read_text()
        names=[r.split()[1] for r in src.splitlines() if r.startswith("theorem ")]
        assert len(names)==8
        src+="\n"+"\n".join("#print axioms Omitted."+name for name in names)
        output=subprocess.check_output(["lean","--stdin"],input=src,text=True)
        assert "sorryAx" not in output
        print("Checked eight Lean rational lemmas without sorryAx.")


if __name__=="__main__":
    main()
