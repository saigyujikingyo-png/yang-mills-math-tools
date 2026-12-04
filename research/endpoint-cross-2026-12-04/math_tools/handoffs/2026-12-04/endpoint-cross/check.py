"""Offline verification and optional whole-chain replay for the signed endpoint card."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys

from conditional import concentrated_prefix, verify
from exact import control
from observation import analyze

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def compare(current,archived):
    if isinstance(current,dict):
        current={str(k):v for k,v in current.items()}
        assert current.keys()==archived.keys()
        for k in current:compare(current[k],archived[k])
    elif isinstance(current,list):
        assert len(current)==len(archived)
        for a,b in zip(current,archived):compare(a,b)
    elif isinstance(current,float):
        assert math.isclose(current,archived,rel_tol=5e-11,abs_tol=2e-15)
    else:
        assert current==archived

def check_lean():
    source=(HERE/"EndpointCross.lean").read_text()
    names=re.findall(r"^theorem ([a-zA-Z0-9_]+)",source,re.M)
    assert len(names)==17
    inspected=source+"\n"+"\n".join(f"#print axioms EndpointCross.{n}" for n in names)
    subprocess_result=subprocess.run(["lean","-DwarningAsError=true","--stdin"],input=inspected,
        text=True,capture_output=True,cwd=ROOT/"math_tools/lean")
    text=subprocess_result.stdout+subprocess_result.stderr
    if subprocess_result.returncode or "sorryAx" in text:raise RuntimeError(text)
    print(len(names),"checked Lean scalar lemmas")

def main():
    if not __debug__:raise SystemExit("Enable Python assertions.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--full",action="store_true")
    p.add_argument("--lean",action="store_true")
    p.add_argument("--raw",action="store_true")
    p.add_argument("--jobs",type=int,default=4)
    p.add_argument("--write-report",action="store_true")
    a=p.parse_args()
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,name=line.split("  ",1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    result=dict(wilson=analyze(),exact=control(),conditional_fibres=verify(),
                concentrated_prefix=concentrated_prefix())
    if a.write_report:(HERE/"report.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    if a.full:
        compare(result,json.loads((HERE/"report.json").read_text()))
        out=subprocess.run([sys.executable,"-B",str(HERE.parent/"endpoint-sewing/check.py")],
                           text=True,capture_output=True,check=True)
        upstream=json.loads(out.stdout[out.stdout.index("{"):])
        assert upstream["first_positive_halfstep"]==39
        assert upstream["folded_96_relative"]>0
    if a.lean:check_lean()
    if a.raw:subprocess.run([sys.executable,"-B",str(HERE/"replay.py"),"all","--jobs",str(a.jobs)],check=True)
    print(result["conditional_fibres"],"exact prefix fibres;",result["wilson"]["distinct_frames"],"Wilson frames")
    print("historical static conditional share",result["exact"]["conditional_share"])
    for name,box in result["wilson"]["boxes"].items():
        print(name,box["gates"]["same_old_bit"]["thermal_signed_local_piece"])

if __name__=="__main__":main()

