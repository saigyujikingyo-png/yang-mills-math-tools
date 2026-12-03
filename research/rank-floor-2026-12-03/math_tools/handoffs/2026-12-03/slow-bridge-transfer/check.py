"""Cold checks for the physical bridge and the conditional one-step comparison."""
import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import subprocess

import transfer
import lift

HERE=Path(__file__).resolve().parent


def compare(x,y):
    if isinstance(x,dict):
        assert set(x)==set(y)
        for i in x:compare(x[i],y[i])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for i,j in zip(x,y):compare(i,j)
    elif isinstance(x,float):
        assert isclose(x,y,rel_tol=1e-10,abs_tol=1e-12),(x,y)
    else:
        assert x==y,(x,y)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["verify","full"])
    p.add_argument("--lean",action="store_true")
    args=p.parse_args()
    path=HERE.parent/"column-wall-confirm/two-arm-report.json"
    assert sha256(path.read_bytes()).hexdigest()=="640db0655ab0dba711c4d4279f5281c914a36305a50959b602b41024b11592e3"
    if args.mode=="full":
        from neutral_replay import report
        compare(report(),json.loads((HERE/"neutral.json").read_text()))
        print("Recomputed 32 matched neutral ladders, 98304 saved rows.")
    compare(transfer.report(),json.loads((HERE/"transfer.json").read_text()))
    compare(lift.test(),json.loads((HERE/"lift.json").read_text()))
    if args.lean:
        src=(HERE/"SlowBridge.lean").read_text()
        names=[line.split()[1] for line in src.splitlines() if line.startswith("theorem ")]
        assert len(names)==11
        src+="\n"+"\n".join("#print axioms SlowBridge."+name for name in names)
        out=subprocess.check_output(["lean","--stdin"],input=src,text=True)
        assert "sorryAx" not in out
        print("Checked 11 Lean rational lemmas without sorryAx.")
    print("Verified all filter, transfer, leakage and counterexample reports.")


if __name__=="__main__":
    main()
