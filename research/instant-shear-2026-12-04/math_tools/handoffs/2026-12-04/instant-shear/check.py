"""Verify frozen inputs, finite-box and replica results. Raw replay writes only to a temporary directory."""
import argparse
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import certificate
import replicas
import replica_rows
import six

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def calculate():
    return {"transfer":certificate.calculate(), "six":six.run(),"replicas":replicas.controls()}


def compare(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for key in x: compare(x[key],y[key])
    elif isinstance(x,float):
        assert isclose(x,y,rel_tol=2e-13,abs_tol=0)
    else:
        assert x==y


def proof():
    src=(HERE/"InstantShear.lean").read_text()
    names=re.findall(r"^theorem (\w+)",src,re.M)
    run=subprocess.run(["lean","-DwarningAsError=true","--stdin"],
        input=src+"".join("#print axioms InstantShear."+name+"\n" for name in names),
        text=True,capture_output=True,cwd=ROOT/"math_tools/lean")
    assert len(names)==11 and run.returncode==0 and "sorryAx" not in run.stdout,(run.stdout,run.stderr)
    print("11 Lean scalar checks")


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--full",action="store_true")
    arg.add_argument("--lean",action="store_true")
    arg.add_argument("--raw",action="store_true")
    arg.add_argument("--jobs",type=int,default=4)
    a=arg.parse_args()
    if not __debug__ or a.jobs<1:raise ValueError("normal assertions and positive jobs required")
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        h,path=line.split("  ",1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    result=calculate()
    if a.full:
        compare(result,json.loads((HERE/"report.json").read_bytes()))
        assert replica_rows.selftest()==120
    t=result["transfer"]
    print("4^3: single-time net",t["one_wall_net"],"64-step vacuum/circle",t["measured_64"],t["circle_64"])
    print("adaptive old-null share",t["adaptive_old_null_share"],"six-box joint witness",result["six"])
    print("replica controls",result["replicas"])
    if a.lean:proof()
    if a.raw:
        with TemporaryDirectory() as td:
            subprocess.run([sys.executable,"-B",str(HERE.parent/"innovation41/replay.py"),
                            str(Path(td)/"rebuild"),"--jobs",str(a.jobs)],check=True)
if __name__=="__main__":
    main()
