"""Outward bounds for the wall gain after shielding the past by one spatial column slice."""
from fractions import Fraction as F
from math import ceil, floor
import json

from pin_bounds import HERE, haar


def down(x):
    return F(floor(x*10**12),10**12)


def up(x):
    return F(ceil(x*10**12),10**12)


def tanh_upper(beta):
    total=term=F(1)
    for j in range(1,57):
        term*=2*beta/j
        total+=term
    ratio=2*beta/57
    assert 0<ratio<1
    upper=total+term*ratio/(1-ratio)
    return (upper-1)/(upper+1)


def report():
    pin=json.loads((HERE/"pin-certificate.json").read_text(),parse_float=F)
    rows={}
    for name,record in pin.items():
        beta=F(name)
        ql,qu=record["baseline_q"]
        # The trial p=1/4 at r=4 lower-bounds H for every r.
        n=haar(16*beta**2)[0]
        d=haar(F(49,4)*beta**2)[1]
        bottom=down(F(n-d,n+d))
        tm=tanh_upper(beta)
        lam=record["uniform_extra_lower"]
        assert 0<bottom<ql<qu<1 and tm<1
        data={}
        hit_gain=F(0)
        max_pin=F(19,1000)*(16-F(1,64))
        assert 0<lam<max_pin<ql
        for m in range(1,9):
            retained=1-qu**(2*m-2)*tm**2
            hit_gain=(ql-max_pin+(max_pin-lam)*retained)*hit_gain+ql**(m-1)*lam*retained
            if m not in (1,2,3,4,8):
                continue
            increment=down(lam*sum(bottom**(m-i)*ql**(i-1)*(1-qu**(2*i-2)*tm**2)
                                    for i in range(1,m+1)))
            extra=down(hit_gain)
            lower=down(1-qu**m+extra)
            assert 0<increment<=extra and lower<1
            data[str(2*m)]=dict(simple_extra_lower=float(increment),extra_lower=float(extra),
                                total_lower=float(lower))
        a=1-ql+F(str(data["2"]["extra_lower"]))
        assert 0<a<F(1,2)
        rows[name]=dict(q_min_lower=float(bottom),wall_by_microsteps=data,
                        new_uniform_wall_d1_ratio_cap=float(up(2*a*(1-a))))
    old=HERE.parent/"z2-color-paths"
    ref=json.loads((old/"reference.json").read_text(),parse_float=F)["boxes"]
    published=json.loads((old/"physical-results.json").read_text(),parse_float=F)["boxes"]
    cap=F(str(rows["2.299188"]["new_uniform_wall_d1_ratio_cap"]))
    targets={}
    for side in ("4","6"):
        N=ref[side]["z2_norm_sq"][1]
        targets[side]=dict(old_wall_margin=[float(x) for x in published[side]["signed_physical_margin"]],
            improved_wall_margin=[float(down(-N/4)),float(up((cap-F(1,4))*N))],
            whole_mask_margin=[float(down(-N/4)),float(up(N/4))])
    return dict(couplings=rows,old_z2_event_by_box=targets)


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
