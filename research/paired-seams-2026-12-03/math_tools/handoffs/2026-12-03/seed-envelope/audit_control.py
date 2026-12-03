from scalar.mixed_paired_fractional_scale import Interval as I
from decimal import Decimal
def R(x):
    r=(-x).exp();q=r*r
    return 2*(x*r/(1+r)-4*x*q/(1+q)-3*(1+r).ln())
def d2(x):
    r=(-x).exp();q=r*r
    return 2*(-5*r/(1+r).power(2)+x*r*(1-r)/(1+r).power(3)
              +16*q/(1+q).power(2)-16*x*q*(1-q)/(1+q).power(3))
x=I('4.42943','4.43223')
assert d2(x).high<0
C=3*I('3.14159265358979323846').power(2)/11
for u in (I(x.low),I(x.high)):
    v=C*R(u)
    assert v.low>Decimal('.0759731')
    print('x, exp x, lower',u.low,u.exp().low,v.low)
print('R second derivative upper',d2(x).high)
