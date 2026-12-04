"""Verify the preregistered finite-circle test, exact reference constants and source geometry."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
import analysis
import area
import audit
import exact
import replay

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DESIGN_PIN = "2c6a1cbf3a933df8794e3566eabdced39823b2f67c8d74d779eea2aea773bf4f"
ARRAY_PIN = "77ea711743cb2cffbe5eb46e4abeaaea4986f961b0beee2481c0a879b0968e25"


def results():
    return {"measure":analysis.report(),"area":area.report(),"independent":audit.run(),"rational":exact.run()}


def compare(current, previous, path=""):
    if isinstance(previous,dict):
        assert current.keys()==previous.keys(),path
        for key,value in previous.items():
            compare(current[key],value,path+"/"+key)
    elif isinstance(previous,list):
        assert len(current)==len(previous),path
        for i,(x,y) in enumerate(zip(current,previous,strict=True)):
            compare(x,y,path+"/"+str(i))
    elif isinstance(previous,float):
        assert math.isclose(current,previous,rel_tol=2e-10,abs_tol=5e-14),(path,current,previous)
    else:
        assert current==previous,(path,current,previous)


def check_upstream():
    prior=HERE.parent/"filter35-measure"
    subprocess.run([sys.executable,"-B",str(prior/"check.py")],cwd=prior,check=True,stdout=subprocess.PIPE)
    original=json.loads((prior/"report.json").read_text())
    for i,(side,bound) in enumerate((("4",7.6930e-8),("6",2.2097e-8))):
        box=original["boxes"][side]
        assert box["all_sources"]["small_relative_prefactor"]>bound
        trials=box["trials"]
        assert float(Fraction(trials["old_mirror_blind"]["alpha"]))==analysis.CANCEL[i]
        assert float(Fraction(trials["rect_svd"]["alpha"]))==analysis.RECT[i]
    assert original["all_source_small_nominal_union"]<.015264
    with np.load(HERE.parent/"rest-pair/joint.npz",allow_pickle=False) as old:
        means=old["frames"].mean(axis=(1,2))[:,45:66].reshape(2,7,3)
        np.testing.assert_array_equal(np.round(means[:,2,0]/means[:,1,0],6),analysis.CANCEL)


def lean():
    code=(HERE/"TranslatedPredictor.lean").read_text()
    names=re.findall(r"^theorem (\w+)",code,re.M)
    assert len(names)==13
    audit_code=code+"".join("\n#print axioms TranslatedPredictor."+name for name in names)
    output=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,input=audit_code,text=True)
    assert "sorryAx" not in output
    return len(names)


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("--lean",action="store_true")
    args.add_argument("--fixture",action="store_true")
    mode=args.add_mutually_exclusive_group()
    mode.add_argument("--spot",action="store_true")
    mode.add_argument("--replay",action="store_true")
    args.add_argument("--jobs",type=int,default=2)
    opts=args.parse_args()
    assert opts.jobs>=1
    pins=json.loads((HERE/"inputs.json").read_text())
    for path,h in pins.items():
        assert sha256((ROOT/path).read_bytes()).hexdigest()==h,path
    assert sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()==DESIGN_PIN
    with np.load(HERE/"arms.npz",allow_pickle=False) as a:
        assert sha256(a["arms"].tobytes()).hexdigest()==ARRAY_PIN
    check_upstream()
    r=results()
    compare(r,json.loads((HERE/"report.json").read_text()))
    for box in r["measure"]["boxes"].values():
        for key in ("weakest","mirror","rectangle"):
            row=box[key]
            assert row["direct_enclosure"][0]<0<row["direct_enclosure"][1]
            assert row["relative_V_over_N"]==0 and row["dual_signed_lower"]<0
        assert box["det_R"][0]<0<box["det_R"][1]
    summary=dict(inputs=len(pins),chains=48,frames=r["measure"]["frames"],cuts=r["measure"]["cuts"],
                 rational=r["rational"],independent=r["independent"],positive_translation_worst=0,
                 physical_wilson=False,lean=lean() if opts.lean else 0)
    if opts.fixture or opts.spot or opts.replay:
        with TemporaryDirectory(prefix="translated-predictor-check-") as scratch:
            folder=Path(scratch)
            if opts.fixture:
                state=json.loads(subprocess.check_output([str(replay.build(folder,True))],text=True))
                assert state["checks"]==40 and state["max_error"]<2e-13
                summary["fixture"]=state
            if opts.spot or opts.replay:
                summary["seed_replay"]=replay.replay(folder,opts.jobs,spot=opts.spot)
    print(json.dumps(summary,ensure_ascii=False))


if __name__=="__main__":
    main()
