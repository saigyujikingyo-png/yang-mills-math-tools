"""Whole-cross pressure tests on the massless power kernel. Strict rational intervals."""
from fractions import Fraction as Q
from math import comb,isqrt
import json

def turn(a,b):
    return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])

def point(x,j):
    step=((1-x*x)/(1+x*x),2*x/(1+x*x))
    a=(Q(1),Q(0))
    for _ in range(abs(j)):a=turn(a,step)
    assert a[0]>0 and a[0]**2+a[1]**2==1
    return a[0],a[1] if j>0 else -a[1]

def cap(r,n,j):
    T=j*j
    coeff=[(-1)**k*comb(r,k) for k in range(r+1)]
    pts=[point(Q(1,T),r-2*k) for k in range(r+1)]
    # Normalize squared spacetime distances by T^2. Mirror the time, keep the x labels.
    def cross(L):
        return sum(a*b*(((t+u)/2)**2+((x-y)/2+Q(L,T))**2)**(-n-1)
                   for a,(t,x) in zip(coeff,pts) for b,(u,y) in zip(coeff,pts))
    full=cross(0)
    corr=cross(2*j)/full
    assert full>0 and -1<=corr<=1
    # Horizontal shift by L has odd parity at its own center, so overlap with reflection
    # about the shifted bisector is minus the normalized correlation at 2L.
    scale=10**10
    value=1-max(0,corr)**2
    root=isqrt((value.numerator*scale**2)//value.denominator)
    upper=min(Q(1),Q(scale+root+1,2*scale))
    assert (2*upper-1)**2>=value
    return dict(order=r,n=n,T=T,upper=str(upper),relative_D_exact=str(full),
                rescaled_D_exact=str(full*T**r/4**r))

def main():
    rows=[]
    for r in (1,3,5):
        for n in (0,10):
            seq=[cap(r,n,j) for j in (8,16,32,64,128,256,512,1024)]
            assert Q(seq[-1]['upper'])<Q(11,20)
            assert 0<Q(seq[-1]['rescaled_D_exact'])<Q(seq[0]['rescaled_D_exact'])
            rows.extend(seq)
    print(json.dumps(dict(exact_rows=len(rows),rows=rows),sort_keys=True))

if __name__=='__main__':main()
