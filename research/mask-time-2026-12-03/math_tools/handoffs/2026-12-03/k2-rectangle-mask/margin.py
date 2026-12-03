"""Update the three z2 rows off the original two boxes. These never enter the y event."""
from fractions import Fraction as F
from math import ceil, isqrt, nextafter, inf
import json
from pathlib import Path


HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"common-k2"
PINS=HERE.parent/"masked-r0-response"


def report():
    inputs=json.loads((OLD/"wall-input.json").read_text())
    original=json.loads((OLD/"wall-scaled.json").read_text())
    beta="2.299188"
    qlo=F(str(json.loads((PINS/"pin-certificate.json").read_text())[beta]["baseline_q"][0]))
    rates=json.loads((PINS/"one-sided-results.json").read_text(),parse_float=F)
    eps=rates["couplings"][beta]["wall_by_microsteps"]["2"]["extra_lower"]
    alpha=1-qlo+eps
    k=F(1,4)
    assert alpha<F(1,2) and k<=2*(1-alpha)**2
    result={}
    def up(x):return ceil(x*10**12)/10**12
    for side,values in inputs["boxes"].items():
        old=original["boxes"][side]
        W=F.from_float(nextafter(float(values["w"][1]),inf))
        F0=F.from_float(nextafter(float(values["f_upper"]),inf))
        r=F0/W
        improved=(2*alpha-k/(1-alpha))*F0
        if r>=F(1,2):
            full=W*(F(1,2)-k)
        elif r*r>=k/2:
            full=W*(2*r*(1-r)-k)
        else:
            sqrt2lo=F(isqrt(2*10**40),10**20)
            full=(2-sqrt2lo)*F0
        assert 0<F(old["signed_upper"])<=improved<=full<=W/4
        result[side]=dict(low=-up(W/4),ordinary_wall_upper=up(F(old["signed_upper"])),
                          uniformly_improved_wall_upper=up(improved),full_mask_upper=up(full))
    return result


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
