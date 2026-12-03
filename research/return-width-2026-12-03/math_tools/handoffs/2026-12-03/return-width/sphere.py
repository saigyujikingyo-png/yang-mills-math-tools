"""Exact one-sphere intertwining and potential controls. No fitted quadrature."""
from fractions import Fraction as Q
from math import comb
import json


def main():
    n=pot=0
    for z in (Q(i,12) for i in range(-11,12)):
        s=1-z*z
        for b in (Q(0),Q(1,4),Q(1),Q(7,3),Q(4),Q(8),Q(200),Q(1234,55)):
            for c in [1,2]:
                for g in [Q(0),Q(1,16),Q(1,4),min(b*b/64,Q(1,4))]:
                    a=(c-2*g)/(5-4*g)
                    assert Q(1,8)<=a<=Q(2,5) and a*(1-a)>=Q(7,64)
                    l=-a*b+2*g*z/s
                    lp=2*g*(1+z*z)/s**2
                    wave=3+c*b*z-s*(l*l+lp)-(b*s-5*z)*l
                    assert wave==3+a*(1-a)*b*b*s-2*g+(6*g-4*g*g)*z*z/s
                    if g==min(b*b/64,Q(1,4)):
                        assert wave>=3+min(b*b/16,b/4)
                    pot+=1
            for r in range(1,11):
                v=z**r
                dv=r*z**(r-1)
                ddv=(r*(r-1)*z**(r-2) if r>=2 else 0)
                A=s*ddv+(b*s-5*z)*dv
                # -d/dz L_0(primitive(v))
                assert -s*ddv+2*z*dv-(b*s-3*z)*dv+(2*b*z+3)*v == -A+(3+2*b*z)*v
                # -L_1(sqrt(s) v)/sqrt(s)
                assert -s*(ddv-2*z*dv/s-v/s**2)-(b*s-3*z)*(dv-z*v/s)+2*v/s == -A+(3+b*z)*v
                n+=2
    assert 4*35>=(7+4)**2 and 35*16>=((3+1-Q(5,4))*8)**2
    # Integrate [4t(1-t)]^r over [0,1] exactly in two ways.
    for r in range(1,33):
        area=sum(Q((-1)**j*4**r*comb(r,j),r+j+1) for j in range(r+1))
        assert area==Q(4**r,(2*r+1)*comb(2*r,r))
    print(json.dumps(dict(radial=n,quotient=pot,mixture_moments=32,uniform_gap=3),sort_keys=True))


if __name__=="__main__":main()
