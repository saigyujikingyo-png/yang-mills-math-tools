"""Read-only checks of the original-field archive, two-arm costs, and actual rank witnesses."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json

import numpy as np

from analyze import WORDS, TIMES, report
from replay import HERE, HIST


def verify_witness(box):
    witness=box["common_frozen_null"]
    assert witness["found"]
    c=[F(n,4096) for n in box["c_numerators"]]
    base={}
    for g,(a,b) in zip(witness["basis"],witness["first_two_columns_numerators"]):
        x,y=F(a,witness["first_two_columns_denominator"]), F(b,witness["first_two_columns_denominator"])
        base[g]=[x,y,-c[0]*x-c[1]*y]
    for g,other in (("B","high_B"),("M","high_M")):
        base[other]=[a-b for a,b in zip(base[g],base["low_"+g])]
    base["SM"]=[a+F(3,5)*b for a,b in zip(base["T"],base["M"])]
    slacks=[]
    for g in WORDS:
        values=base[g]+[sum(a*b for a,b in zip(base[g],c))]
        assert values[-1]==0
        for j,v in zip(TIMES,values):
            row=box["statistics"][f"C_{g}_{j}"]
            slacks.extend((v-F(row["lo"]),F(row["hi"])-v))
    assert min(slacks)>0 and min(slacks)==F(witness["minimum_absolute_rational_slack"])
    minor=base["B"][0]*base["M"][1]-base["B"][1]*base["M"][0]
    assert minor<0
    ranges=[[F(box["statistics"][f"C_{g}_{j}"][e]) for e in ("lo","hi")]
            for g in ("B","M") for j in ("1","2")]
    extrema=[a*d-b*c for a,b,c,d in product(*ranges)]
    flo,fhi=map(F,box["old_two_time_minor"]["det_range"])
    assert flo<=min(extrema)<=minor<=max(extrema)<=fhi<0


def independent_fields(side,fields,old,box):
    cuts=fields[...,40:-2].reshape(24,24,4,28)
    factor=cuts[...,2:4].mean(axis=-1)
    trials=cuts[...,8:16].reshape(24,24,4,4,2)
    m=trials[...,1]
    cross=(m.sum(axis=-1)**2-(m**2).sum(axis=-1))/12
    results={"H_TT":((factor-.6)**2*cross).mean(),"H_SMSM":(factor**2*cross).mean(),
             "H_low_MM":((factor<.6)*cross).mean(),"H_high_MM":((factor>=.6)*cross).mean()}
    c=np.array(box["c_numerators"])/4096
    b,m=fields[...,0:3],fields[...,3:6]
    ctrl=old[...,0:9].reshape(24,24,3,3)/np.sqrt(side)
    cb,cm=ctrl[...,1],ctrl[...,0]
    low_b,low_m=fields[...,12:15],fields[...,15:18]
    for g,raw in (("B",cb),("M",cm),("T",fields[...,6:9]),("SM",fields[...,6:9]+.6*cm),
                  ("low_B",low_b+.5*(cb-b)),("low_M",low_m+.5*(cm-m)),
                  ("high_B",.5*(cb+b)-low_b),("high_M",.5*(cm+m)-low_m)):
        results[f"C_{g}_p"] = np.einsum("...i,i->...",raw,c).mean()
    for key,value in results.items():
        np.testing.assert_allclose(value,box["statistics"][key]["mean"],rtol=0,atol=1e-14)
    np.testing.assert_array_equal(fields[...,-2:],old[...,58:60])


def main():
    root=HERE.parents[3]
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest,location=line.split("  ",1)
        if sha256((root/location).read_bytes()).hexdigest()!=digest:
            raise ValueError(f"changed data or source: {location}")
    recorded=json.loads((HERE/"report.json").read_text())
    if report()!=recorded:
        raise ValueError("recorded statistics differ from complete outer-chain recalculation")
    with np.load(HERE/"frames.npz",allow_pickle=False) as archive, np.load(HIST,allow_pickle=False) as old:
        for k,s in enumerate(("4","6")):
            independent_fields(int(s),archive["frames"][k],old["frames"][k],recorded["boxes"][s])
            verify_witness(recorded["boxes"][s])
    print("48 outer chains; 130 registered intervals; both two-wall rank-two witnesses verified")


if __name__=="__main__":
    main()
