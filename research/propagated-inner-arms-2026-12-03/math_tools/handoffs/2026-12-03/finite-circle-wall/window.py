"""Rational checks for the single-column good window and the flat-wall obstruction."""
from fractions import Fraction as F
from math import factorial,log,sqrt
import json


def rational_inform():
    xi=F(1,1000)
    radii=[F(708,1000)]
    assert radii[0]**2>F(1,2)
    for i in range(10):
        radii.append(F(2,3)*radii[-1]+5*xi)
        assert radii[-1]<radii[-2]
    r=radii[-1]
    bulk=6-6*xi-2*r*r-(2*r+3*xi)**2
    alpha=F(43,250)
    assert bulk>alpha+1/alpha
    assert (2-6*xi)*F(3,8)>F(1,2)
    # 1/6 < 3-2sqrt(2) < 43/250, and the odd/even gains
    # both dominate (3-2sqrt(2))^(b-1). No irrational comparisons needed.
    assert F(1,6)+6>6 and alpha+1/alpha<6
    assert 2*(1-alpha)**2>1
    assert (1-alpha**2)**2/3>alpha
    beta=10**11
    b=24
    while 4*F(22,7)**2*beta*alpha**(b-23)>1-alpha:b+=1
    assert b==40
    # cap union at beta=10^11 with ten tighter radii. exp(x)>=x^8/8!.
    assert 16*(b-1)*24*50**3 < (beta//100)**8//factorial(8)
    assert 16*10*(b-1)*24*2000**3 < (beta//2_000_000)**8//factorial(8)
    # The older b=110 was a particular sufficient choice, not an optimum.
    assert 8*b*(24*30000**3)**4 < 2**300
    assert 400_000_000*(beta*xi**2/16-300)>19*beta
    # A rational example on the flat wall. v_{1/beta} >= 1/(24 beta^3).
    # 24*beta^3 < 2^120, log(2)<1, and lambda >1/6.
    assert 24*beta**3<2**120
    excluded=[]
    for n in range(1,40):
        if 2*F(beta,6**(n-1))-252*(n-1)>1:excluded.append(n)
    assert excluded==list(range(1,12))
    return dict(xi=str(xi),radius_10=str(r),bulk_curvature_over_beta=str(bulk),
                chosen_decay=str(alpha),beta=beta,certified_good_b=b,flat_excluded_through=excluded[-1],
                log_coefficients_descriptive=dict(old=1/log(4/3),improved=1/log(1/alpha),
                                                 limiting=1/log(3+2*sqrt(2))))


def max_principle():
    # Solve D_i a_i = a_(i-1)+a_(i+1) backwards from the center.
    # Test the comparison in exact arithmetic against the D_i=6 solution.
    def make(diag,odd):
        if not diag:return [F(1)]
        v=[-F(1) if odd else F(0),F(1)]
        for h in reversed(diag):
            v.append(h*v[-1]-v[-2])
        z=v[-1]
        return [x/z for x in v[:0:-1]]
    count=0
    for b in range(2,102):
        k=(b-1)//2
        ref=make([F(6)]*k,b%2)
        for j in range(9):
            g=[2+F((i*(j+1)+j*7)%13,3) for i in range(k)]
            seq=make(g,b%2)
            assert all(a>=r>0 for a,r in zip(seq,ref))
            assert all(a>=l for a,l in zip(seq,seq[1:]))
            count+=1
    return count


def report():
    return dict(constants=rational_inform(),recurrence_comparisons=max_principle())


if __name__=="__main__":
    print(json.dumps(report(),indent=2))
