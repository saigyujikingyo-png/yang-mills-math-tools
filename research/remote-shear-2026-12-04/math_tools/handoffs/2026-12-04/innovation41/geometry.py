"""Gauge cut support, loop independence and rational one-link bounds for the winding reader."""
from fractions import Fraction as F
from itertools import product


def shift(x,axis,length,l):
    return tuple((v+length)%l if k==axis else v for k,v in enumerate(x))


def edges(x,steps,l):
    origin=x
    out=set()
    for val in steps:
        d=abs(val)-1
        if val>0:
            out.add((x,d))
            x=shift(x,d,1,l)
        else:
            x=shift(x,d,-1,l)
            out.add((x,d))
    assert x==origin
    return out


def verify_support(l):
    points=list(product(range(l),repeat=3))
    # Fixed normal z, one near layer at z=1. Alternate longitudinal parities.
    pairs=[{(((j%2+k)%l,j,1),0) for k in (0,2)} for j in range(l)]
    chosen=set.union(*pairs)
    assert len(chosen)==2*l
    for x in points:
        for a in (1,2,3):
            for b in range(a+1,4):
                assert len(chosen & edges(x,(a,b,-a,-b),l))<=1
    # Temporal plaquettes contain <=1 chosen edge because all choices are on one time wall.
    for x in points:
        if x[2] in (1,2):
            for long,short in ((1,2),(2,1),(1,3),(2,3)):
                for length in (1,2):
                    local=edges(x,(long,)*length+(short,)+(-long,)*length+(-short,),l)
                    assert all(len(local & couple)<=1 for couple in pairs)
    for j in range(l):
        up=edges((0,j,1),(1,)*l,l)
        down=edges((0,j,2),(1,)*l,l)
        assert up&chosen==pairs[j] and not down&chosen
        assert {x[2] for x,a in up|down}=={1,2}
        old=edges((0,j,0),(1,)*l,l)|edges((0,(j+1)%l,0),(1,)*l,l)
        assert {x[2] for x,a in old}=={0} and not old&chosen
    return len(chosen)


def ratio_upper(x,start):
    # Odd convergent, positive-order Bessel ratio I_(start+1)/I_start.
    out=F(0)
    for k in range(start+18,start-1,-1):
        out=x/(2*(k+1)+x*out)
    return out


def one_link():
    axial,transverse=F(7,1000),F(63,1000)
    # Radial alignment arbitrary. On [0,1] Haar domination gives 1/(4 e²)>1/36.
    # m = I2/I1 increases by the variance identity. Above 1 use m'(r)=1-3m/r-m².
    minimum=1
    for k in range(50,700):
        a,b=F(k,50),F(k+1,50)
        m=ratio_upper(b,1)
        minimum=min(minimum,1-3*m/a-m*m)
    assert minimum>axial and F(1,36)>axial
    # I3/I2 is increasing as the tilted coordinate on S^5.
    assert 1/(4+14*ratio_upper(F(14),2))>transverse
    return axial,transverse


if __name__=="__main__":
    k,t=one_link()
    for l in (4,6):
        print(l,verify_support(l),"noninteracting links; residual against arbitrary old coefficients",
              2*l*t*t*(t+k),float(2*l*t*t*(t+k)))
