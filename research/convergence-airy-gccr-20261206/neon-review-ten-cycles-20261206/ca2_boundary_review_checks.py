#!/usr/bin/env python3
"""Independent CA2 boundary controls; finite exact algebra, no ETD count."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def require(b,msg):
    if not b:raise RuntimeError(msg)

def reference(mu,bias,g):
    require(sum(mu)==1 and len(mu)==len(bias)==len(g),"probability input")
    for m,p,a in zip(mu,bias,g):
        require(m>=0 and abs(p)<=1 and 0<=a<=1,"input range")
        require(a*a<=1-p*p,"certified pointwise domination")
    Ac=sum(m*a for m,a in zip(mu,g))
    if Ac<=0:raise ValueError("No positive certified affinity; reference undefined")
    lam=[m*a/Ac for m,a in zip(mu,g)]
    actual={(j,t):mu[j]*(1+t*bias[j])/2 for j,t in product(range(len(mu)),(-1,1))}
    ref={(j,t):lam[j]/2 for j,t in actual}
    require(sum(lam)==sum(ref.values())==1,"normalization")
    require(all(ref[x]==0 or actual[x]>0 for x in ref),"absolute continuity")
    require(sum(t*v for (j,t),v in ref.items())==0,"total fairness")
    for j in range(len(mu)):
        if lam[j]==0:
            require(ref[j,1]==ref[j,-1]==0,"zero fiber removed")
            continue
        cp=ref[j,1]/actual[j,1]
        cm=ref[j,-1]/actual[j,-1]
        require(cp*cm<=1/(Ac*Ac),"KL pair bound on retained support")
    return {"Ac":str(Ac),"lambda":list(map(str,lam))}

def main():
    positive_with_zero=reference([F(1,6),F(1,3),F(1,2)],
        [F(0),F(3,5),F(5,13)],[F(0),F(3,5),F(5,13)])
    # Abstract boundary example: p=1 is not a finite positive Wilson fiber.
    # It checks that its undefined within-parity repair is never needed when
    # the certificate gives that fiber zero reference mass.
    deterministic_excluded=reference([F(1,2),F(1,2)],
        [F(1),F(0)],[F(0),F(1)])
    rejected=0
    try:reference([F(1,2),F(1,2)],[F(0),F(0)],[F(0),F(0)])
    except ValueError:rejected+=1
    require(rejected==1,"zero normalizer must fail")
    rejected=0
    try:reference([F(1,2),F(1,2)],[F(1),F(0)],[F(1,2),F(1)])
    except RuntimeError as e:
        require(str(e)=="certified pointwise domination","expected certificate rejection")
        rejected+=1
    require(rejected==1,"false positive certificate must fail")
    out={"status":"EXACT-BOUNDARY-REVIEW-PASS",
         "strictly_positive_actual_with_zero_certificate":positive_with_zero,
         "abstract_deterministic_fiber_excluded":deterministic_excluded,
         "zero_normalizer":"rejected","invalid_positive_certificate":"rejected",
         "scope":"supplemental finite boundary review; no physical Wilson input and no new ETD cycle"}
    Path(__file__).with_name("CA2-BOUNDARY-REVIEW-CHECKS.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))

if __name__=="__main__":main()
