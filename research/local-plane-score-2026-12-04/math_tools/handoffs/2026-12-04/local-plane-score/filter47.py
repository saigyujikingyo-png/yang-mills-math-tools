"""Exact checks of the positive-transfer stability bounds for the upstream majority filter."""
from fractions import Fraction as F
from math import comb


def cheb(n,x):
    if n==0:
        return F(1)
    a,b=F(1),x
    for _ in range(1,n):
        a,b=b,2*x*b-a
    return b


def coefficients(k):
    n=2*k-1
    peak=F(n*comb(n-1,k-1),4**(k-1))
    return peak,[(2*j+1,(-1)**j*peak*comb(n,k-1-j)/(2*4**(k-1)*(2*j+1)))
                for j in range(k)]


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def scale(t,a):
    return tuple(t*x for x in a)


def mul(a,b):
    a11,a12,a21,a22=a
    b11,b12,b21,b22=b
    return (a11*b11+a12*b21, a11*b12+a12*b22, a21*b11+a22*b21, a21*b12+a22*b22)


def tables(a,m):
    t=[(1,0,0,1),a]
    u=[(1,0,0,1),scale(2,a)]
    for _ in range(1,m):
        t.append(add(scale(2,mul(a,t[-1])),scale(-1,t[-2])))
        u.append(add(scale(2,mul(a,u[-1])),scale(-1,u[-2])))
    return t,u


def check():
    scalar_checks=0
    for k in range(1,65):
        peak,weights=coefficients(k)
        assert peak**2<=2*k-1
        assert sum(abs(a)*m*m for m,a in weights)==peak**2/2
        if k<=12:
            for x in map(F,("-1","-3/5","-1/4","0","2/7","3/5","1")):
                v=(1+x)/2
                direct=sum(comb(2*k-1,j)*v**j*(1-v)**(2*k-1-j) for j in range(k,2*k))
                assert direct==F(1,2)+sum(a*cheb(m,x) for m,a in weights)
                scalar_checks+=1
    matrix_checks=0
    for i in range(1,5):
        a=(F(i,7),F(1,9),F(1,9),F(-1,3))
        b=(F(0),F(1,4),F(1,4),F(i,9))
        assert mul(a,b)!=mul(b,a)
        a_t,a_u=tables(a,14)
        b_t,_=tables(b,14)
        diff=add(a,scale(-1,b))
        for m in range(1,15):
            rhs=mul(a_u[m-1],diff)
            for j in range(1,m):
                rhs=add(rhs,scale(2,mul(mul(a_u[m-1-j],diff),b_t[j])))
            assert rhs==add(a_t[m],scale(-1,b_t[m]))
            matrix_checks+=1
    for n in (2,3,17,87,123):
        assert sum((n-1-2*j)**2 for j in range(n))*3==n*(n*n-1)
    # From the unchanged upstream .036 event. All three comparisons round outwards.
    G,W,H=F(722181,10**6),F(264809,10**9),F(879067,10**10)
    A_floor=H**2/G
    assert A_floor>F(1070034,10**14)
    assert (F(75,64)**2*W/A_floor)<F(184353,1000)**2
    assert F(184353,1000*20000)<F(9218,10**6)
    coefficient=F(2*(2*123**2+1),3)
    assert coefficient==F(60518,3)
    assert 7200*coefficient==145243200
    # Same time eigenvalue, different spatial symmetry. Given the even sum the odd difference
    # has mean zero. Adding one site recovers the odd difference but gains no even signal.
    outcomes=[(s,u) for s in (-1,1) for u in (-1,1)]
    for s,u in outcomes:
        old=[a-b for a,b in outcomes if a+b==s+u]
        assert sum(old)==0
        assert 2*s-(s+u)==s-u
    return {"binomial_fourier_evaluations":scalar_checks,"exact_norm_sums":64,
            "noncommuting_recurrences":matrix_checks,"n123_cost_per_order":str(coefficient),
            "conditional_mirror_cells_multiplier":145243200,
            "four_box_A_lower":float(A_floor),"buffered_normalized_factor_upper":184.353,
            "relative_error_at_resolution_20002":.009218}
