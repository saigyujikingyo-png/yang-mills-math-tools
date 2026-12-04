"""Recompute the Wilson measurements, the capped signed rectangle and its negative controls."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from analysis import analyze
from filter47 import check as filter_checks
from bounds import fixtures
from matrix import read_primary,validate_sites

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
HASHES={"frames.npz":"1841e16026493ef29b211d9743ea8f11fea1c47c3b7a95e88f49992e550f31a0",
        "site-frames.npz":"c0a28ccf119f3e3f1529e85497c5a83fd152d700615455847a00b444f741ada2"}


def compare(new,old):
    if isinstance(new,dict):
        assert new.keys()==old.keys()
        for k,val in new.items():
            compare(val,old[k])
    elif isinstance(new,list):
        assert len(new)==len(old)
        for a,b in zip(new,old):
            compare(a,b)
    elif isinstance(new,float):
        assert math.isclose(new,old,rel_tol=2e-11,abs_tol=1e-16),(new,old)
    else:
        assert new==old


def lean():
    src=(HERE/"LocalPlane.lean").read_text()
    names=re.findall(r"^theorem (\w+)",src,re.M)
    assert len(names)==16
    src+="\n"+"\n".join("#print axioms LocalPlane."+name for name in names)
    call=subprocess.run(["lean","-DwarningAsError=true","--stdin"],input=src,text=True,
                        capture_output=True,cwd=ROOT/"math_tools/lean")
    if call.returncode or "sorryAx" in call.stdout+call.stderr:
        raise RuntimeError(call.stdout+call.stderr)
    print(len(names),"Lean scalar statements")


def upstream():
    old=HERE.parent/"oriented-wilson.zip"
    with TemporaryDirectory() as tmp:
        with ZipFile(old) as z:
            assert z.testzip() is None
            z.extractall(tmp)
        a=subprocess.run([sys.executable,"-B",str(Path(tmp)/"replay-all.py")],check=True,
                         text=True,capture_output=True,cwd=tmp)
        assert "six compatible reversible models passed" in a.stdout
        assert "5.101673429650048e-06" in a.stdout and "'certified_with_old_R_H': False" in a.stdout
    print("Four original upstream replays, including six finite controls and the independent source cap")
    with TemporaryDirectory() as tmp:
        with ZipFile(HERE.parent/"mirror-response.zip") as z:
            assert z.testzip() is None
            z.extractall(tmp)
        replay=subprocess.run([sys.executable,"-B",str(Path(tmp)/"replay-all.py")],check=True,
                              text=True,capture_output=True,cwd=tmp)
        data=replay.stdout
        assert "49 endpoint identities" in data
        values=re.search(r"same-source pairing lower, L2 endpoint allowance: (\S+)",data)
        assert float(values.group(1))>.0000879067
        assert "0.00026480806304625713" in data and "0.7221804371031623" in data
        signed_data=data.split("offline check signed47",1)[1]
        report,_=json.JSONDecoder().raw_decode(signed_data[signed_data.index("{"):])
        for key,upper,target in (("innovation41_new_new", .000129698, .00070616),
                                 ("strip45_old_new",.000365049,.00036023)):
            layout=report["layouts"][key]
            base=layout["signed_old_H_contribution_upper"]
            cost=layout["two_leg_D_square"]["upper"]
            assert 2e-5<base+math.sqrt(cost*5.101674e-6)<upper
            assert (2e-5-base)**2/5.101674e-6>target
    print("Four mirror-response replays, same-event norm calibration and separate winding layouts")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--full",action="store_true")
    p.add_argument("--lean",action="store_true")
    p.add_argument("--raw",action="store_true")
    p.add_argument("--jobs",type=int,choices=range(1,17),default=4)
    p.add_argument("--write-report",action="store_true")
    a=p.parse_args()
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        want,path=line.split("  ",1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==want,path
    for filename,want in HASHES.items():
        assert sha256((HERE/filename).read_bytes()).hexdigest()==want
    primary=analyze()
    validation=validate_sites()
    result={"primary":primary,"primary_plane":read_primary(primary["boxes"]),
            "validation":validation,"controls":fixtures(),"round47":filter_checks()}
    for l,data in validation["boxes"].items():
        assert data["same_site"]["remaining_contact_fraction"]>.95
        assert data["plane_average"]["old_ratio"]<=data["same_site"]["old_ratio"]
    for box in primary["boxes"].values():
        for layout in box["layout"].values():
            for scope in layout.values():
                for q in scope["directions"].values():
                    low,high=q["net_cross_ell96"]
                    assert low<=0<=high and q["local_projection_fraction_lower"]==0
    if a.write_report:
        (HERE/"report.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    else:
        compare(result,json.loads((HERE/"report.json").read_text()))
    if a.lean:
        lean()
    if a.full:
        upstream()
    if a.raw:
        for extra in ([],["--site"]):
            subprocess.run([sys.executable,"-B",str(HERE/"replay.py"),"all","--jobs",str(a.jobs),*extra],check=True)
    print("64 chains, 768 parent frames, 3072 same-root comparisons with independent arms")
    for l,box in validation["boxes"].items():
        print(l,box["same_site"]["remaining_contact_fraction"],box["plane_average"]["old_ratio"])
    print("No positive net f-star lower bound in these working intervals")

if __name__=="__main__":
    main()
