"""Run in place or under the root of the independently released ZIP."""
from pathlib import Path
from hashlib import sha256
from argparse import ArgumentParser
import json
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def check():
    assert __debug__, "do not disable assertions"
    parser = ArgumentParser()
    parser.add_argument("--lean", action="store_true")
    args = parser.parse_args()
    lines = (HERE/"inputs.sha256").read_text().splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    data = json.loads((HERE/"card.json").read_text())
    for name in data["notes"]+data["code"]:
        assert (ROOT/name).is_file(), name
    print(len(lines),"input hashes checked")
    import bounds, controls, pilot
    bounds.run()
    controls.run()
    pilot.run()
    if args.lean:
        src = (HERE/"ScoreBridge.lean").read_text()
        thm = re.findall(r"^theorem (\w+)",src,re.M)
        assert len(thm)==12
        src += "".join("\n#print axioms ScoreBridge."+t for t in thm)+"\n"
        proc = subprocess.run(["lean","--stdin"],input=src,text=True,capture_output=True)
        if proc.returncode:
            sys.stderr.write(proc.stdout+proc.stderr)
            raise RuntimeError("Lean did not accept the arithmetic")
        assert "sorryAx" not in proc.stdout+proc.stderr
        assert all("ScoreBridge."+t in proc.stdout for t in thm)
        print(len(thm),"Lean arithmetic checks, no sorryAx")
    print("OK")


if __name__ == "__main__":
    check()
