"""Replay the two finite-volume estimates with their own projection and risk budgets."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from scipy.stats import t as student

from analyze import four_local,six_data
from bounds import angle_checks,exact_four,six_bounds

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
sys.path.insert(0,str(ROOT))

def upstream():
    bundle=HERE.parent/"translated-strip.zip"
    with TemporaryDirectory() as dest:
        with ZipFile(bundle) as z:
            assert z.testzip() is None and len(z.namelist())==66
            z.extractall(dest)
        r=subprocess.run([sys.executable,"-B","replay-all.py"],cwd=dest,check=True,
                         capture_output=True,text=True)
    for needle in ["0.016979305982","0.061454360795","0.000530715003","2.752610269870442e-07"]:
        assert needle in r.stdout,needle
    from scalar.mixed_paired_expansion import read
    from scalar.mixed_paired_sewn import inspect
    fit=inspect([read("sewn",i) for i in range(16)],ten_step_character=False)
    p=math.exp(fit["log_ratio"]-student.isf(.015,15)*fit["se_working"])
    assert .675653956<p<.675653958 and fit["min_trips_per_label"]==0
    assert F(1)+F(".256")**2<F(".675653956")*(1+F(".256"))**2
    assert F(".797")**6>F(".256")
    print("Four-volume fixed packet reproduced; six-volume 16 original ladders, 24576 rows, p6 =",p)

def lean():
    data=(HERE/"SixStrip.lean").read_text()
    names=re.findall(r"^theorem (\w+)",data,re.M)
    assert len(names)==14
    contents=data+"\n"+"\n".join("#print axioms SixStrip."+n for n in names)
    result=subprocess.run(["lean","-DwarningAsError=true","--stdin"],cwd=ROOT/"math_tools/lean",
                          input=contents,text=True,capture_output=True)
    if result.returncode or "sorryAx" in result.stdout+result.stderr:
        raise RuntimeError(result.stdout+result.stderr)
    print(len(names),"Lean scalar statements")

def same(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x:same(x[k],y[k])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y,strict=True):same(a,b)
    elif isinstance(x,float):
        assert math.isclose(x,y,abs_tol=3e-16,rel_tol=3e-12),(x,y)
    else:
        assert x==y,(x,y)

def main():
    if not __debug__: raise SystemExit("Use assertions")
    cli=argparse.ArgumentParser()
    cli.add_argument("--full",action="store_true")
    cli.add_argument("--lean",action="store_true")
    cli.add_argument("--raw",action="store_true")
    cli.add_argument("--jobs",type=int,choices=range(1,25),default=6)
    cli.add_argument("--write-report",action="store_true")
    opt=cli.parse_args()
    assert sha256((HERE/"design.json").read_bytes()).hexdigest()=="28546fc9e8d9ac244682c253b025c7b6ac2a0cb2a3747c9120c2217dcadd4934"
    for ln in (HERE/"inputs.sha256").read_text().splitlines():
        h,name=ln.split("  ",1)
        assert sha256((ROOT/name).read_bytes()).hexdigest()==h,name
    data=six_data(HERE/"frames.npz")
    check=six_bounds(data)
    four=four_local()
    exact=exact_four()
    cert=four["cert"]
    assert cert["net_lower"]>float(exact["net_with_extra_spatial_endpoints"])
    assert data["source_vacuum_cap"]<3.998680e-6
    assert all(row["old_h_deflated"]["threshold_cap"]==0 and
               row["old_h_deflated"]["net_lower"]==0 for row in data["layouts"].values())
    report={"six":data,"six_exact":check,"four":four,"outward_four":exact,
            "rational_angle_controls":angle_checks()}
    dest=HERE/"report.json"
    if opt.write_report:dest.write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    else:same(report,json.loads(dest.read_text()))
    if opt.full:upstream()
    if opt.lean:lean()
    if opt.raw:
        subprocess.run([sys.executable,"-B",str(HERE/"replay.py"),"--jobs",str(opt.jobs)],check=True)
    print("four-grid fractions",exact)
    print("six-grid source cap",data["source_vacuum_cap"],"reader residuals",check["reader_remaining"],
          "old prediction difference squared",check["projected_near_far_difference_squared_lower"])
    print("six-grid f-star lower 0 on each fixed strip;",report["rational_angle_controls"],"exact angle tests")

if __name__=="__main__":
    main()
