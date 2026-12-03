"""Rational checks of radial cancellation, repeated edges and the no-gap control."""
from fractions import Fraction as Q
from math import comb
from itertools import product
import json

def radial(ell,degree):
    coeff=[Q(1)]
    for j in range(1,degree+1):
        coeff.append(-coeff[-1]*(Q(ell,2)+j-1)/j)
    return coeff

def check():
    # (1+v)^ell Q_ell(v)^2 = 1 + O(v^(2D+1)).
    n=0
    for d in range(1,10):
        for ell in range(1,d+1):
            a=radial(ell,2*d)
            square=[sum(a[i]*a[k-i] for i in range(k+1)) for k in range(2*d+1)]
            for k in range(2*d+1):
                assert sum(comb(ell,i)*square[k-i] for i in range(min(k,ell)+1))==(k==0)
                n+=1
    # p=(1-u0)^2=5/4-2u0+(u0^2-|u|^2/4).
    # Uncorrected solid harmonics have nonzero radial derivative at the north pole.
    # After cancellation all terms except degree >=4 must vanish there.
    def poly_mul(p,q):
        ans={}
        for a,b in product(p,q):
            i,j=a[0]+b[0],a[1]+b[1]
            ans[i,j]=ans.get((i,j),0)+p[a]*q[b]
        return ans
    def poly_sum(terms):
        ans={}
        for c,p in terms:
            for k,v in p.items():
                ans[k]=ans.get(k,0)+c*v
        return {k:v for k,v in ans.items() if v}
    # u0=1+w, the second coordinate is the squared norm of the transverse part.
    u={(0,0):1,(1,0):1}
    v={(1,0):2,(2,0):1,(0,1):1}
    def representative(top):
        def rad(ell):
            parts=[]
            p={(0,0):1}
            for a in radial(ell,top):
                parts.append((a,p))
                p=poly_mul(p,v)
            return poly_sum(parts)
        h2=poly_sum([(Q(3,4),poly_mul(u,u)),(-Q(1,4),{(0,1):1})])
        return poly_sum([(Q(5,4),{(0,0):1}),(-2,poly_mul(u,rad(1))),(1,poly_mul(h2,rad(2)))])
    assert representative(0)[1,0]==-Q(1,2)
    adj=representative(4)
    assert min(i+2*j for i,j in adj)==4 and adj[0,2]==Q(1,4)
    # Explicit gapless geometric spectrum, finite truncations for display.
    out={}
    for k in (1,4,16,64,256):
        def pair(j):
            t=Q(1,2**j)
            return (1-t,t**7*(1-t)**(2*k))
        data=[pair(j) for j in range(1,23)]
        loss=sum((x-x*x)*w for x,w in data)
        h=sum((1-x*x)*w for x,w in data)
        norm=sum(w for x,w in data)
        assert 3*loss>=h and loss>0
        out[str(k)]=[int(loss*10**9/h),int(loss*10**9/norm)]
    return dict(jet_entries=n,north_radial='-1/2',corrected_lowest_order=4,
                truncation_22_in_1em9_ratio_then_absolute=out)
if __name__=='__main__':
    print(json.dumps(check(),indent=2))
