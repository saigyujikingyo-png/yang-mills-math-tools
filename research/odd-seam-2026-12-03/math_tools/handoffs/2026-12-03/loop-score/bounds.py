"""Closed rational enclosures for both actual trials. No sampled value is used."""
import json
from fractions import Fraction as Q
from math import isqrt

def upper_sqrt(x):
    scale=10**15
    return Q(1+isqrt((x.numerator*scale**2)//x.denominator),scale)
def u(b):
    return max(1-Q(3,2)/b,Q(68,157))
def l(b,mode):
    return b*(u(b) if mode else 1-Q(3,2)/b)/(b+2)
def caps(a,b,mode):
    assert Q(2)<=a<=b
    U=u(a)
    lo,hi=l(a,mode),l(b,mode)
    r=1-1/(4*b)+1/(32*b*b)
    y=Q(2,3)/b
    q=upper_sqrt(1+y*y)-y
    I=b*(3*q-100*q*q/(60*q+4))
    h=upper_sqrt(I/(3+I))
    # Mean p over xz,yz. Each opposing path sees four copies /3
    # of its own plaquette, plus at most 4q/3.
    d=3/(3+Q(4,3)*b*(U+q))
    dc=3/(3+Q(8,3)*b*q)
    # Tangent of D(p) at U. Minimize the resulting affine form on [U,q].
    slope=4*b*d*d/9
    loss=d+2*lo*U+min(0,(2*lo-slope)*(q-U))
    first0=8*b*(2-loss+hi*hi)
    first1=b*(8*(1-2*lo*U+hi*hi)+16*(1-U*U)-12*dc)
    first=min(first0,first1)
    assert first>=0
    N=first+16*hi*hi+48+128/a+128/(a*a)
    B=r*first+16*hi*hi+32*min(h,r*r)+16*r*r+128*q/a+128/(a*a)
    return (N,B,N+B,2*B)
def ceiling(v):
    return str(-((-v*10**9)//1))
def heat(b):
    _,B,_,_=caps(b,b,1)
    s=1/(4+6*b)
    L=2*(2*s+3*s/(3+12*b))/(3+12*b)
    J=B/(b*b)
    # Lower root of d*(J+d)=L^2. Round its positive solution down.
    t=10**16
    lo,hi=0,t
    def ok(i):return Q(i,t)*(J+Q(i,t))<=L*L
    while hi-lo>1:
        k=(hi+lo)//2
        if ok(k):lo=k
        else:hi=k
    assert ok(lo) and not ok(hi)
    return lo
def run():
    assert 8*32*(1-Q(3,64))**2==Q(3721,16)>216
    assert Q(68,157)==1/(2+1/(3+1/(4+Q(1,5))))
    # Complete intervals. Above beta=20 use the diagonal analytic tail.
    tail=136+Q(92,20)+Q(128,400)-Q(108*20,9+8*20)
    assert tail<131
    result={'tail':str(tail),'trials':[], 'six_layer_e16':[heat(Q(i,10**6)) for i in (2299188,2510363)]}
    for mode in (0,1):
        intervals=[(Q(k,s),Q(k+1,s)) for x,y,s in ((2,3,1000),(3,6,200),(6,20,100)) for k in range(x*s,y*s)]
        rows=[caps(a,b,mode) for a,b in intervals]
        hi=[max(col) for col in zip(*rows)]
        assert hi[0]<167 and hi[1]<Q(263,2) and hi[2]<299
        if mode: assert hi[1]<Q(263,2) and hi[2]<298
        exact=[caps(b,b,mode) for b in (Q(2),Q(2299188,10**6),Q(2510363,10**6))]
        result['trials'].append(dict(mode=mode,intervals=len(rows),max_e9=list(map(ceiling,hi)),
              argmax=[str(intervals[col.index(max(col))][0]) for col in zip(*rows)],
              beta_2_coarse_fine_e9=[list(map(ceiling,row)) for row in exact]))
    return result
if __name__=='__main__':print(json.dumps(run(),indent=2))
