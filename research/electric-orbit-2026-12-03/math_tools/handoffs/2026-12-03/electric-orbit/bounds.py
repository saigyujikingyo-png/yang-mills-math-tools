"""Outward rational estimates for the whole-column reflection certificate."""
from fractions import Fraction as Q
from math import factorial,isqrt
import json


def up_sqrt(x):
    unit=10**18
    return Q(isqrt(x.numerator*unit**2//x.denominator)+1,unit)


def down_sqrt(x):
    return up_sqrt(x)-Q(1,10**18)


def down(x):
    return (x*10**12).__floor__()/10**12


def up(x):
    return -down(-x)


def exp_upper(x):
    assert 0<=x<1
    return sum(x**i/factorial(i) for i in range(14))+x**14/factorial(14)/(1-x/15)


def exp_lower(x):
    return sum(x**i/factorial(i) for i in range(15))


p0=Q(15,16)
assert p0*p0>=Q(12,16)
q4=1/exp_lower(Q(2,3))
b=3*(1-q4)/4
alpha=1-b/(2*(1-b/3))
bare={l:(1-alpha**l)*p0**(2*l) for l in (4,6)}


def weak(L,degree,cap):
    sig=Q(cap)
    K=2*up_sqrt(sig*(1+sig/576))
    # pi < 355/113. R compares at one slice, U on a half arm, D on the full slab.
    R=L*Q(355,113)**2*K
    U=R/2+L*sig/3
    D=R+L*8*sig/3
    base=min(v for l,v in bare.items() if l<=degree)
    assert 0<R<D<1
    central=down_sqrt(base/exp_upper(D))
    sinh_hi=(exp_upper(U/2)-1/exp_upper(U/2))/2
    drift=sinh_hi*up_sqrt(exp_upper(R)*(1-p0**(2*degree)))
    assert central-drift>Q(1,2)
    row=dict(edges=L,max_length=degree,sigma=cap,curvature_upper=up(K),
             log_ratios=list(map(up,(R,U,D))),orbit_lower=down(central),
             drift_upper=up(drift),certificate=down((central-drift)**2))
    return row


def report():
    # Both trial spaces contain arbitrary signed mixtures with the stated support.
    rows=[(7,4,'0.00000001'),(7,4,'0.000001'),(7,4,'0.0000025'),
          (8,4,'0.0000019'),(6,6,'0.000002'),(12,6,'0.0000005')]
    return dict(q_m_upper=up(q4),transverse_lower=down(b),line_upper=up(alpha),
                pure={str(k):down(v) for k,v in bare.items()},weak=[weak(*x) for x in rows])


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
