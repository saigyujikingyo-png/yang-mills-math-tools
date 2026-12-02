"""Volume-independent zero-momentum vacuum shear and a periodic-time allowance."""
from fractions import Fraction as F

from .local_thermal_vacuum import certificate


def constants(beta_s, radius):
    _,alpha,both=certificate(F("2.299188"),beta_s,4,radius)
    vacuum=F(256,9)*both/2
    thermal=F(512,3)*both
    return alpha,vacuum,thermal


def allowance(volume, radius):
    reserve=0
    value=F(1)
    while value<volume:
        reserve+=1
        value*=radius
    return reserve


if __name__=="__main__":
    for b,r in ((F(1,200),F(11,10)),(F(1,130),F(101,100))):
        a,v,k=constants(b,r)
        print("beta_s up to",b,"R",r,"feedback",float(a),"vacuum",float(v),"circle residual",float(k))
        for side in (4,8,16,32):
            reserve=allowance(side**3,r)
            assert r**(reserve-1)<side**3<=r**reserve
            print("spatial side",side,"minimum N for v=16",3*16+4+2*reserve)
