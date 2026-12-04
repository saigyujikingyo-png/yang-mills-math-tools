"""Exact controls for the free massive two-time limit, invisible mother components, and old prices."""
from fractions import Fraction as F
from pathlib import Path

import measure


def det(a):
    return a[0][0]*a[1][1]-a[0][1]*a[1][0]


def report():
    # pi^(-3/2) times the Gaussian norm of the two even mother columns.
    d = [[F(1),F(3,2)],[F(3,2),F(15,4)]]
    linear = [[F(3,2),F(15,4)],[F(15,4),F(105,8)]]
    for x in map(F,(0,1,2,5)):
        assert det([[linear[i][j]-x*d[i][j] for j in range(2)] for i in range(2)]) == det(d)*(x*x-5*x+F(15,4))
    assert det(d)/sum([d[0][0],d[1][1]])==F(6,19)
    assert F(31623,10000)**2 > 10
    gaussian_tail=F(33,2)*F(2,5)**18+F(6,64**3)
    surviving=(5-F(31623,10000))/6-2*F(19,6)*gaussian_tail
    assert surviving>F(306,1000)

    # Both shifts act on full real product chains. The common sign's retention changes only the mother.
    slow, fast = F(1,2), F(1,4)
    probe = [[F(4),F(2)],[F(2),F(4)]]   # includes the common sign with coefficient one
    cross = [[slow**j+2*fast**j for j in (1,2)],[fast**j for j in (1,2)]]
    odd = [[2*(slow**(i+j)+2*fast**(i+j)) for j in (1,2)] for i in (1,2)]
    def mother(v):
        return [[slow**(i+j)+2*fast**(i+j)+v**(i+j) for j in (1,2)] for i in (1,2)]
    assert det(probe)>0 and det(odd)>0 and det(cross)!=0
    assert mother(F(1,5))!=mother(F(4,5)) and det(mother(F(1,5)))>0 and det(mother(F(4,5)))>0

    # Feasible first four-box marginal point with zero determinant on the corrected table.
    z=F(0)
    candidate=[F("0.1735"),F("-0.0003"),F("0.00444"),z,F("0.00008"),z,F("0.00017"),z,F("0.000001")]
    box=measure.parent_report()["boxes"]["4"]["marginals"]
    assert all(lo<=float(q)<=hi for q,r in zip(candidate,box,strict=True) for lo,hi in [r["interval"]])
    c,w,dm=measure.assemble(candidate)
    a,b=w[0];e,f=c[0][0],c[1][0]
    assert det(c)==0 and 4*dm[0][0]*det(w)>=a*(e**2+f**2)-2*b*e*f and det(dm)>0
    # A fair two-sign channel with correlation r: H=r^2, direct mirror budget may pay r.
    r=F(14,100000)
    assert r*r<F(57183,10**10)<F(88717,10**10)<r
    return {"compact_free_floor_over_mass":float(surviving),"kept_floor":"306/1000",
            "gaussian_trace_tail":float(gaussian_tail),"spectator_determinant":str(det(cross)),
            "compatible_four_box_rank_one":True,"two_sign_price":float(r*r)}
