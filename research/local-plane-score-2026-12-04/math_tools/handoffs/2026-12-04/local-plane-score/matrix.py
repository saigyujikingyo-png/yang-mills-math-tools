"""Rational verification of reader costs in all two-word directions."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
from scipy.stats import t as student
from analysis import work_interval

HERE=Path(__file__).resolve().parent
SCALE=10**9


def corners(entries):
    return [tuple(F.from_float(float(v)) for v in row) for row in product(*entries)]


def envelope(old, contact, add_diagonal=F(0)):
    # Checking the corners suffices since every quadratic form is affine in the entries.
    hs,cs=corners(old),corners(contact)
    for a,b,c in cs:
        if min(a,c)<=0 or a*c<=b*b:
            raise ValueError("contact metric has no positive lower certificate")
    def valid(n):
        k=F(n,SCALE)
        for h11,h12,h22 in hs:
            for a,b,c in cs:
                x,y,z=k*a-h11-add_diagonal,k*b-h12,k*c-h22-add_diagonal
                if min(x,z)<0 or x*z<y*y:
                    return False
        return True
    upper=SCALE
    while not valid(upper):
        upper*=2
    lower=-1
    while upper-lower>1:
        mid=(upper+lower)//2
        if valid(mid):
            upper=mid
        else:
            lower=mid
    assert valid(upper) and (upper==0 or not valid(upper-1))
    return float(F(upper,SCALE))


def end_fee(side):
    n0,r=(8,F(42,100)) if side==4 else (6,F(256,1000))
    return 32*r**(192//n0)


def read_primary(boxes):
    result={}
    for side,box in boxes.items():
        table=box["measurement"]
        def select(keys):
            return [table[key]["vacuum"] for key in keys]
        old=select(("K_face_face","K_face_pair","K_pair_pair"))
        cost=select(("face2","facepair","pair2"))
        result[side]={"old_ratio":envelope(old,cost),
                      "any_untouched_tangent_invariant_ends_ratio":envelope(old,cost),
                      "separate_ell96_comparison":envelope(old,cost,end_fee(int(side)))}
    return result


def validate_sites():
    count=18
    quantile=float(student.ppf(1-.01/(2*count),15))
    result={}
    with np.load(HERE/"frames.npz",allow_pickle=False) as f:
        primary={tuple(p) for a in f.values() for p in a[:,:,:2].reshape(-1,2)}
    with np.load(HERE/"site-frames.npz",allow_pickle=False) as archive:
        identities=set()
        for side in (4,6):
            a=archive[f"L{side}"]
            assert a.shape==(16,12,29) and np.isfinite(a).all()
            identities.update(tuple(p) for p in a[:,:,:2].reshape(-1,2))
            branches=a[:,:,5:].reshape(16,12,4,6)
            values=np.concatenate((a[:,:,2:5],branches.mean(axis=2)),axis=-1)
            table={}
            for group,label in enumerate(("contact","same_site","plane_average")):
                for k,name in enumerate(("11","12","22")):
                    whole_chains=values[:,:,3*group+k].mean(axis=1)
                    table[f"{label}_{name}"]=work_interval((whole_chains,1.),side,quantile)
            def select(label):
                return [table[f"{label}_{key}"]["vacuum"] for key in ("11","12","22")]
            costs=select("contact")
            result[str(side)]={"measurement":table}
            for group in ("same_site","plane_average"):
                intervals=select(group)
                k=envelope(intervals,costs)
                k_end=envelope(intervals,costs,end_fee(side))
                result[str(side)][group]={"old_ratio":k,"untouched_exterior_ratio":k,
                    "separate_ell96_comparison":k_end,
                    "remaining_contact_fraction":1-k,"remaining_contact_fraction_with_untouched_exterior":1-k}
        assert len(identities)==384 and not (identities & primary)
    return {"work":{"nominal_risk":.01,"scalar_intervals":count,"t_multiplier":quantile,
            "distinct_additional_parents":384,"distinct_additional_same_root_pairs":1536},
            "boxes":result}
