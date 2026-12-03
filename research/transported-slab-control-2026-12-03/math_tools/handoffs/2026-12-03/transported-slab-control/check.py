"""Read-only verification. The optional C++ build runs only in a temporary folder."""
from pathlib import Path
from argparse import ArgumentParser
from hashlib import sha256
import re
import subprocess
import sys
import json
import math

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]


def same(x,y):
    if isinstance(x,dict):
        assert set(x)==set(y)
        for k in x:same(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y):same(a,b)
    else:
        assert math.isclose(x,y,rel_tol=1.e-9,abs_tol=1.e-11),(x,y)


def main():
    assert __debug__
    p=ArgumentParser()
    p.add_argument("--lean",action="store_true")
    p.add_argument("--fixture",action="store_true")
    p.add_argument("--replay",action="store_true")
    p.add_argument("--jobs",type=int,default=2)
    a=p.parse_args()
    lines=(HERE/"inputs.sha256").read_text().splitlines()
    for line in lines:
        h,name=line.split("  ",1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==h,name
    print(len(lines),"input hashes checked")
    card=json.loads((HERE/"card.json").read_text())
    for name in card["code"]+card["notes"]:
        assert (ROOT/name).is_file(),name
    raw=json.loads(subprocess.check_output([sys.executable,"-B",str(ROOT/"scalar/shear_temporal_noise.py")]))
    assert raw["quaternion_pairs"]==144
    print("144 upstream quaternion pair checks")
    import constants,algebra,analysis,wide
    constants.run()
    algebra.run()
    r={"scalar":analysis.analyze(),"free":wide.analyze_wide()}
    same(r,json.loads((HERE/"report.json").read_text()))
    for L in ("4","6"):
        d=r["free"][L]["both_full"]
        assert d["range"][-1]<.111 and d["central_cap"]<.193
        print(L,"full 69",d["range"],"J gain",d["J_ratio"],
              "fixed",d["same_gram_fixed_ratio"])
    if a.lean:
        src=(HERE/"SlabControl.lean").read_text()
        names=re.findall(r"^theorem (\w+)",src,re.M)
        assert len(names)==12
        src+="".join("\n#print axioms SlabControl."+s for s in names)+"\n"
        q=subprocess.run(["lean","--stdin"],text=True,input=src,capture_output=True)
        assert q.returncode==0 and "sorryAx" not in q.stdout+q.stderr,q.stdout+q.stderr
        assert all("SlabControl."+s in q.stdout for s in names)
        print("12 Lean arithmetic checks, no sorryAx")
    if a.fixture:
        import fixture
        fixture.run_fixture()
    if a.replay:
        import replay
        replay.replay(a.jobs)
    print("OK")


if __name__=="__main__":
    main()
