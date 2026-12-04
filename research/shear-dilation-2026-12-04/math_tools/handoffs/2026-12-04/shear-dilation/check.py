"""Verify pinned data, exact polynomial bounds, Maxwell and Wilson measurements."""
import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
import subprocess
import tempfile
from angular import certificate as angular
from counterexample import controls
from measure import circle, vacuum
from spectral import certificate as spectral

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
NEW = "e77193e5acc4f4f6011e7cb410d0004680615b4ec67046696e625078be47c9b3"


def calculate():
    return dict(filters=spectral(), angular=angular(), fixed_moments=controls(), circle=circle(), vacuum=vacuum())


def compare(observed, reference):
    if isinstance(observed,dict):
        assert observed.keys() == reference.keys()
        for k in observed:
            compare(observed[k],reference[k])
    elif isinstance(observed,list):
        assert len(observed) == len(reference)
        for x,y in zip(observed,reference):
            compare(x,y)
    elif isinstance(observed,float):
        assert isclose(observed,reference,rel_tol=5e-12,abs_tol=1e-18), (observed,reference)
    else:
        assert observed == reference


def proof():
    source = (HERE/"ShearDilation.lean").read_text()
    names = re.findall(r"^theorem (\w+)",source,re.M)
    audit = source+"".join("#print axioms ShearDilation."+name+"\n" for name in names)
    check = subprocess.run(["lean","-DwarningAsError=true","--stdin"],input=audit,cwd=ROOT/"math_tools/lean",
                           text=True,capture_output=True)
    assert check.returncode == 0 and len(names) == 10 and "sorryAx" not in check.stdout,(check.stdout,check.stderr)
    print("10 Lean scalar identities")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--full",action="store_true")
    ap.add_argument("--lean",action="store_true")
    ap.add_argument("--raw",action="store_true",help="restore every original seed and compare the new spatial column")
    ap.add_argument("--jobs",type=int,default=4)
    args=ap.parse_args()
    if not __debug__ or args.jobs<1:
        raise ValueError("positive workers and active assertions required")
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,name=line.split("  ",1)
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest,name
    assert sha256((HERE/"second-neighbour.npz").read_bytes()).hexdigest()==NEW
    result=calculate()
    if args.full:
        compare(result,json.loads((HERE/"report.json").read_text()))
    print("optimal two-moment numerator",result["filters"]["d1_decimal"])
    print("Maxwell",[(x["ratio"],x["bands"]["second_neighbour"][0]) for x in result["angular"]])
    print("equal-moment loss ratios",result["fixed_moments"]["rows"])
    print("same finite-volume vacuum fractions",{l:r["relative_lo"] for l,r in result["vacuum"]["boxes"].items()})
    for l,box in result["circle"]["boxes"].items():
        print("circle",l,{k:(row["lo"],row["hi"]) for k,row in box["rows"].items() if k.startswith("two_")})
    if args.lean:
        proof()
    if args.raw:
        from extend import extend,UP
        with tempfile.TemporaryDirectory() as td:
            output=extend(UP,Path(td)/"reconstructed",args.jobs)
            assert sha256(output.read_bytes()).hexdigest()==NEW
            print("64 chains, 1024 frames, 20480 old and 10240 additional scalar reads reproduced")


if __name__=="__main__":
    main()
