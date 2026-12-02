"""Exact independent checks for the Ward tail criterion and thermal guards."""
from fractions import Fraction as F
from math import log


def weight(j):
    return (j+1)*sum(F(1,i) for i in range(1,j+2))


def row(kind,x,z,K):
    if kind=="overlap":
        return z-2*x+x*x/(K*z)
    if kind=="curvature":
        return 2*z*x-3*x*x+x**4/(K*z*z)
    raise ValueError("unknown readout")


def protected(kind,z,K):
    if K<=1 or z<=0:
        raise ValueError("guard assumes K>1, z>0")
    minimum_before_one=(K*z<=1 if kind=="overlap" else K*z**3<=1)
    return minimum_before_one and row(kind,F(1),z,K)>=0


def check():
    for j in range(64):
        assert weight(j)*weight(j+2)<=weight(j+1)**2
    changes={}
    K=F(32)
    for kind,x,period in (("overlap",F(1,2),12),("curvature",F(2,3),16)):
        forward=row(kind,x,F(1),K)
        paired=forward+x**(period-6)*row(kind,1/x,F(1),K)
        assert forward>0>paired
        changes[kind]={"forward":str(forward),"paired":str(paired)}
    guard_count=0
    for K in map(F,(2,8,32,64)):
        for kind in ("overlap","curvature"):
            assert protected(kind,1/(2*K),K)
            for z in (1/(2*K),F(1,4),F(1,2),F(3,4),F(1)):
                if protected(kind,z,K):
                    assert all(row(kind,F(j,8),z,K)>=0 for j in range(8,84))
                    guard_count+=1
    # Fractions of the Haar source in the A1 and E representations.
    assert F((0+1+1)**2,3*2)==F(2,3)
    assert 1-F(2,3)==F(1,3)
    w=F(3,10)
    for alpha in (F(1,8),F(1,4)):
        assert alpha/w+1/(32*alpha)<2
        assert 2*alpha/w+1/(32*alpha**2)<=F(17,6)<3
    assert log(104)/log(2)>6.69
    return {"harmonic_weight_checks":64,"protected_rulers_checked":guard_count,
            "thermal_sign_changes":changes,"strong_box_curvature_sides_upper":"17/6"}


if __name__=="__main__":
    import json
    print(json.dumps(check(),indent=2))
