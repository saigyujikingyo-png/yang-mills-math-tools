"""Angle cost and exact checks in a nonorthogonal two-line example."""
from fractions import Fraction as F
import json

def kappa(b):
    return (104-196/(b+2)+64/b+64/b**2)*3*(3+12*b)*(4+6*b)/(4*b*b)

def main():
    vals=[F(2)+F(n,d) for n in range(101) for d in (1,3,7,61)]
    for b in vals:
        expr=9*(b-2)*(303*b**4+1432*b**3+1190*b**2+480*b+64)
        assert (8343-kappa(b))*b**4*(b+2)==expr
        assert 1<kappa(b)<=8343
    count=0
    for t in (F(0),F(1,9),F(2,3),F(5),F(90)):
        K=1+t*t
        for a in range(-5,6):
            for b in range(-5,6):
                # Projections onto (1,t) and (0,1). Both extreme eigenvalues
                # of their sum solve (lambda-1)^2=t^2/(1+t^2).
                n=a*a+b*b
                p=(a+t*b)**2/K+b*b
                assert (p-n)**2<=t*t/K*n*n
                count+=1
    pairs={}
    for b in [F(2),F(2299188,10**6),F(2510363,10**6)]:
        k=kappa(b)
        # Ceil of the loss denominator is certified by rational squaring.
        less=[n for n in (16686,15192,14457) if n>=k and (n-k)**2>=k*k-k]
        bound=min(less)
        assert (bound-1-k)**2<k*k-k
        pairs[str(b)]=dict(kappa=str(k),denominator_upper=bound)
    return dict(polynomial_cases=len(vals),two_line_cases=count,couplings=pairs)

if __name__=='__main__':print(json.dumps(main(),sort_keys=True,indent=2))
