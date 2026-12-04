"""Read-only verification of the six-cube report and signed per-cut contractions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from analysis import C, HERE, study
from controls import circle, temporal, contact_layouts
from orthogonal import measure
from comparison import diagnostic
from upstream import four, ladders


def close(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            close(x[k], y[k])
    elif isinstance(x, list):
        assert len(x)==len(y)
        for a,b in zip(x,y):
            close(a,b)
    elif isinstance(x, float):
        np.testing.assert_allclose(x, y, rtol=4e-12, atol=1e-17)
    else:
        assert x==y


def independently_signed(report):
    with np.load(HERE/"time.npz", allow_pickle=False) as z:
        raw=z["blocks"]
    ixs=((0,1),(1,2),(2,3))
    mm=np.zeros((3,3))
    pairs=np.zeros((3,2))
    for block in range(48):
        left=raw[:,:,(block-1)%48]
        right=raw[:,:,block]
        for i,di in ixs:
            li=left[..., 3*(5-di):3*(6-di)]
            for j,dj in ixs:
                rj=right[..., 3*(dj-1):3*dj]
                mm[i,j]+=(li*rj).mean()/48
            if di==1:
                ml=mr=right[..., 27:30]
            else:
                ml=left[..., 3*(6-di):3*(7-di)]
                mr=right[..., 3*(di-2):3*(di-1)]
            for k in range(2):
                plus=right[..., 15+3*k:18+3*k]
                minus=left[..., 21+3*k:24+3*k]
                pairs[i,k]+=(ml*plus+mr*minus).mean()/96
    np.testing.assert_allclose(mm, report["time"]["uncontracted_M_M"], rtol=9e-12, atol=5e-16)
    np.testing.assert_allclose(pairs, report["time"]["uncontracted_M_hQ"], rtol=9e-12, atol=5e-16)
    np.testing.assert_allclose(C@mm@C, report["time"]["A"]["mean"], rtol=4e-12, atol=3e-17)
    with np.load(HERE/"space.npz", allow_pickle=False) as z:
        cells=z["gram"]
    for name, i, alpha in [("far",5,1/16),("near",4,1/4),("shift_h",1,1/16)]:
        mirror=cells[:,:,1]
        r=mirror[...,i,i]-alpha*(mirror[...,i,0]+mirror[...,0,i])+alpha**2*mirror[...,0,0]
        np.testing.assert_allclose(r.mean(),report["space"]["costs"][name]["mean"],atol=1e-15)
    return measure(report, cells)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lean",action="store_true")
    p.add_argument("--fixture",action="store_true")
    p.add_argument("--upstream",action="store_true")
    p.add_argument("--seeds",action="store_true")
    p.add_argument("--jobs",type=int,default=2)
    args=p.parse_args()
    assert sha256((HERE/"design.json").read_bytes()).hexdigest()==json.loads((HERE/"pins.json").read_text())["design"]
    report=study()
    close(report,json.loads((HERE/"report.json").read_text()))
    close(diagnostic(report),json.loads((HERE/"comparison.json").read_text()))
    check=independently_signed(report)
    close(check,json.loads((HERE/"orthogonal-report.json").read_text()))
    assert circle()==124 and temporal()==(12,64) and contact_layouts()==24
    if args.upstream:
        saved=json.loads((HERE/"upstream-report.json").read_text())
        close(four(),saved["four"]);close(ladders(),saved["six_short_circle"])
    if args.lean:
        subprocess.run(["lean","SixStrip.lean"],cwd=HERE,check=True)
    if args.fixture:
        subprocess.run([sys.executable,"-B",str(HERE/"sample.py"),"fixture"],check=True)
    if args.seeds:
        for name in ("space","time"):
            subprocess.run([sys.executable,"-B",str(HERE/"sample.py"),name,"--jobs",str(args.jobs)],check=True)
    print("Frozen A, every signed contact and both six-by-six cost matrices reproduced.")
    print("Verified 124 spatial comparisons, 12 thermal squares, 24 two-arm placements and 64 winding masks.")
    print("Input fingerprints:",report["sha256"])
    print("Source upper and far-layout result:",report["time"]["A"]["vacuum_high"],
          report["primary"].get("far",{}).get("net_share_lower"))


if __name__=="__main__":
    main()
