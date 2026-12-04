"""Same source, heat-circle bridge, uncertain third response and positive controls."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from bridge import run as bridge_checks
from rows import read_frames,blind_box,blind_and_schur
from controls import audit as model_checks

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def lean_check():
    source=(HERE/"SameBridge.lean").read_text()
    names=re.findall(r"^theorem (\w+)",source,re.M)
    script=source+"".join("#print axioms SameBridge."+s+"\n" for s in names)
    job=subprocess.run(["lean","-DwarningAsError=true","--stdin"],input=script,cwd=ROOT/"math_tools/lean",
                       text=True,capture_output=True)
    if job.returncode:
        raise RuntimeError(job.stdout+job.stderr)
    assert len(names)==7 and "sorryAx" not in job.stdout
    assert all("SameBridge."+s in job.stdout for s in names)
    print(len(names),"Lean scalar lemmas")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true")
    parser.add_argument("--lean",action="store_true")
    args=parser.parse_args()
    if not __debug__:
        parser.error("active assertions required")
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,path=line.split("  ",1)
        assert sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
    upstream=json.loads((HERE.parent/"physical38-measure/report.json").read_text())
    bounds=upstream["common_fixed_radius_across_two_cubes"]["B_minus_3M8"]
    assert bounds["coeff"]==[0,1,-.375] and bounds["radius"]==.016
    assert 1.49445e-5<=min(bounds[k] for k in ("four_inside","four_outside","six_inside","six_outside"))<1.49446e-5
    assert upstream["risk"]["both_cubes_with_round37"]<.037575
    bridge_checks()
    frames=read_frames()
    for box,row in zip((4,6),frames):
        for temporal in (False,True):
            old=blind_box(row,box,temporal)
            assert old["det"][0]>2.82e-7 and old["kernel"][1][1]<-.047
            print("old rows",box,"time" if temporal else "spatial",old)
        for alt in (False,True):
            report=blind_and_schur(row,box,alt)
            assert report["S_old_lower"]<0 and report["Schur_lower"] is None
            for key in ("C33_I","S33_I"):
                assert report[key][0]<0<report[key][1]
            print(report["box"],report["third"],"held response / SE",report["C33"],report["SE33"],
                  "complete S33 interval",report["S33_I"])
    if args.full:
        model_checks(frames)
    if args.lean:
        lean_check()
if __name__=="__main__":
    main()
