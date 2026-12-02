"""Signed dimer envelope on the native Wilson plaquette, with rational field intervals."""

from fractions import Fraction as F
import json
from math import isqrt

from .dyadic_thermal_single_link import link_moments, shifted_budget
from .energy_range_loop_bound import round_up
from .ir_two_link_window import ALPHA, BETA, BOX, adjacent_bounds, geometry
from .ward_overlap_attack.adjacent import HERE, grouped


def sqrt_upper(q):
    denominator=10**11
    floor=isqrt((q.numerator*denominator**2)//q.denominator)
    return F(floor+1,denominator)


def bounds(beta):
    loss=1-link_moments(6*beta)[3]
    def upper(lo,hi):
        square=1-loss*(lo/(1+lo))**2
        return link_moments((1+hi)*beta)[1]*sqrt_upper(square)
    positive=max(upper(F(i,32),F(i+1,32)) for i in range(160))
    # On a negative conditional mean, r² < H²−β² ≤ 24β².
    negative=link_moments(F(49,10)*beta)[1]*(1-F(7,10)*loss)
    coarse=adjacent_bounds()
    assert positive < F(coarse["positive_conditional_upper"])
    assert negative < F(coarse["minus_mean_upper"])
    return positive,negative


def main():
    positive,negative=bounds(BETA)
    # Round the center to six decimal places. Bounds retain their rational endpoints.
    center=F(round((positive-negative)*500000),1000000)
    radius=max(positive-center,negative+center)
    second=shifted_budget(BETA,center)
    mix=grouped("mixed",BOX,1)
    shear=grouped("shear",BOX,1)
    weights={"mixed":(1,0),"shear":(0,1),"mixed+shear":(1,1),
             "mixed-shear":(1,-1),"shear+scalar/4":(F(1,4),F(3,4))}
    caps={}
    for name,(m,e) in weights.items():
        coeff={k:m*mix.get(k,0)+e*shear.get(k,0) for k in mix.keys()|shear.keys()}
        assert sum(coeff.values())==0
        other=sum(abs(v) for k,v in coeff.items() if geometry(k) is not None)
        same=sum(max(v,0) for k,v in coeff.items() if geometry(k) is None)
        cap=other*radius**2+same*second
        caps[name]={"W1_upper":str(cap),"L_upper":str(ALPHA*cap),
                    "L_upper_round_up":round_up(ALPHA*cap)}
    report={"positive":str(positive),"negative_absolute":str(negative),"center":str(center),
            "radius":str(radius),"second":str(second),"caps":caps}
    (HERE/"two_link_transverse_bounds.json").write_text(json.dumps(report,indent=2)+"\n")
    print("mean interval",-float(negative),float(positive))
    print({k:v["L_upper_round_up"] for k,v in caps.items()})


if __name__=="__main__":
    main()
