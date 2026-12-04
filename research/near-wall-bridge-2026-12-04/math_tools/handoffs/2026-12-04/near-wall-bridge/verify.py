"""Recompute signed margins, spatial Gram transports, actual bridges and conditional Schur costs."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import bridge
import completion
import controls
import matrix

HERE=Path(__file__).resolve().parent
DAY=HERE.parent
ROOT=HERE.parents[3]


def results():
    charts=matrix.calculate()
    numeric={}
    for k,x in charts.items():
        numeric[k]={n:float(x[n]) for n in (
            "heat","vac","thermal_error","w","d","two_w","absolute","eta","three_wall","two_wall")}
    assert charts["old_winding"]["absolute"]>F("1.22338e-12")
    assert charts["old_winding"]["three_wall"]>F("3.16637e-71")
    assert charts["winding"]["two_wall"]>F("2.03511e-71")
    times=bridge.results(charts)
    assert times["4"]["first"]==54 and times["4"]["share"]>F(".29874")
    assert times["6"]["first"]==44 and times["6"]["share"]>F(".74393")
    assert times["circle_old_winding"]["best"]==87
    assert times["circle_old_winding"]["best_share"]>F("4.74927e-10")
    assert times["endpoint_schur"]["share_256"]>F("5.11992e-6")
    times={name:{k: v if isinstance(v,int) else float(v) for k,v in row.items()}
           for name,row in times.items()}
    ell=matrix.original.beta_tail_bound()
    four_risk=ell+15*F(".0175")/94+F(".015")
    assert four_risk<F(".024981")
    with (DAY/"innovation41/report.json").open() as fid:
        source=json.load(fid,parse_float=F)["boxes"]
    return dict(charts=numeric,bridges=times,six_completion=completion.calculate(),
                frozen_winding_interval_micro={s:[float(10**6*source[s]["Gc"][k])
                                                  for k in ("lo","hi")] for s in ("4","6")},
                nominal_four_both_charts=float(four_risk),
                nominal_six_vacuum=.040,nominal_both_vacuum=float(four_risk+F(".040")),
                conditional_control_pairs=controls.finite_chain(),pooled_controls=controls.pooled())


def lean():
    source=(HERE/"NearWall.lean").read_text()
    names=[line.split()[1] for line in source.splitlines() if line.startswith("theorem ")]
    assert len(names)==11
    checked=source+"".join("\n#print axioms NearWall."+n for n in names)
    log=subprocess.check_output(["lean","-DwarningAsError=true","--stdin"],cwd=HERE,input=checked,text=True)
    assert "sorryAx" not in log and "Lean.ofReduceBool" not in log


def selected_seeds():
    from concurrent.futures import ThreadPoolExecutor
    import numpy as np
    import replay
    with tempfile.TemporaryDirectory(prefix="near-wall-seeds-") as tmp:
        exe=replay.build(Path(tmp))
        replay.check_anchors(exe)
        jobs=[(side,index) for index in (0,31) for side in (4,6)]
        with np.load(DAY/"innovation41/frames.npz",allow_pickle=False) as store:
            frames=store["frames"]
        def compare(job):
            side,index=job
            raw,_=replay.sample(exe,side,index)
            assert raw==frames[(side-4)//2,index].tobytes(),job
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(compare,jobs))
    print("Four complete outer chains, 128 frames and 6912 entries match at the byte level.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lean",action="store_true")
    p.add_argument("--seeds",action="store_true",help="rebuild four source chains in a fresh temporary directory")
    p.add_argument("--record",action="store_true",help="create the numeric report once")
    args=p.parse_args()
    manifest=json.loads((HERE/"inputs.json").read_text())
    for name,digest in manifest["files"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    # Both original checkers read all 2048 archived frames and replay the stored statistics.
    for name in ("check.py","rank.py"):
        subprocess.run([sys.executable,"-B",str(DAY/"innovation41"/name)],check=True)
    subprocess.run([sys.executable,"-B",str(DAY/"remote-shear/past_check.py"),"--source"],
                   check=True,stdout=subprocess.DEVNULL)
    out=results()
    file=HERE/"report.json"
    if args.record:
        with file.open("x") as fid:
            json.dump(out,fid,indent=2,allow_nan=False)
            fid.write("\n")
    else:
        assert out==json.loads(file.read_text())
    if args.lean:
        lean()
    if args.seeds:
        selected_seeds()
    print("4^3: equal-time three/two-layer vacuum shares >3.16637e-71 / 2.03511e-71.")
    print("Actual three-column vacuum bridge >1/4 at s=54 / 44; periodic four-box three-column bridge positive.")
    print("6^3: 130 signed checks and the new full ellipsoid admit one common rank-two response table.")
    print("64 exact endpoint pairs and both conditional-regression controls passed.")
    if args.lean:
        print("11 Lean scalar identities and bounds passed.")
