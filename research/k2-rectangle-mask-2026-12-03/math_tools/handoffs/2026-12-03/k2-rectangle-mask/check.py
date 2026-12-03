"""Recheck the archive, its conditional-variance controls and the independent Gram cap."""
import argparse
import json
from math import isclose
import sys

import analyze
import cap
import margin
import pair_controls
import pair_report
import time_controls
from run import HERE, digest, load


def check(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k,v in a.items():check(v,b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):check(x,y)
    elif isinstance(a,float):
        assert isclose(a,b,rel_tol=1e-11,abs_tol=1e-15),(a,b)
    else:assert a==b,(a,b)


def verify():
    for name,sha in {
        "design.json":"51e670299a257c1efb9c987560434eaafca9a4c944f816df19490a7a69e63b4e",
        "frozen.json":"77e9da4e886d6e31fc58d02315e582df639942a9e679e80c2797d897fcef0916",
        "pair-design.json":"f80534f21da9d14706d7aaca1d1ce5cf094187785bbff7e45f2ef4f895c9a0ae",
        "pilot.npz":"352d1225227df7a342acfc87efd10595acfa374cbb1a1a03667aa64ce77eeca6",
        "keep.npz":"d54380957dc8e2a05f095ff92e9181054506f19d21d441bb49da785650133bd5",
        "../common-k2/wall-input.json":"28e51741bc4babba36f1689a1de0453207c66d77b4706b2494a70d6fe80b80ff",
        "../common-k2/wall-scaled.json":"efdcdebd9669b69f0901415388b8a7efb858f104ccdb56bd5f4655b1ae4dd1d2"
    }.items():assert digest(HERE/name)==sha,name
    old=HERE.parent/"masked-r0-response"
    sys.path.insert(0,str(old))
    from pin_bounds import certify,F
    from one_sided import report as prior
    pin=json.loads((old/"pin-certificate.json").read_text())
    for name,value in pin.items():check(certify(F(name)),value)
    check(prior(),json.loads((old/"one-sided-results.json").read_text()))
    reports=(("results",analyze.report),("pair-results",pair_report.report),
             ("margin-results",margin.report),("cap-results",cap.report),
             ("controls",pair_controls.controls),("time-controls",time_controls.controls))
    for name,fn in reports:
        check(fn(),json.loads((HERE/(name+".json")).read_text()))
    assert load("keep").size+load("pilot").size==143616
    print("Verified 96 chains, 6528 frames, 22 columns, two prior pin certificates and six reports.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["verify"])
    p.parse_args()
    verify()
