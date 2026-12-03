"""Finite, non-Wilson model of the two-interior-slice construction and rank cost."""
from itertools import product
import math,json
import numpy as np
from fractions import Fraction as F

def example():
    L=5
    coords=np.array(list(product(range(L),repeat=4)))
    h=len(coords)
    idx={tuple(x):i for i,x in enumerate(coords)}
    def mapping(a):return np.array([idx[tuple(x)] for x in (coords+np.array(a))%L])
    perm=mapping([1,2,0,0]);vert=mapping([1,1,0,0])
    roots=np.exp(2j*np.pi*coords/L)
    weights=np.sqrt([.6,.4])
    phi=math.sqrt(2)*np.real((roots[:,:2]*weights)@roots[:,2:].T)
    assert np.max(abs(sum(phi[np.ix_(p,p)] for p in
        (np.linalg.matrix_power(np.eye(h,dtype=int)[vert],0).argmax(axis=1),
         vert,vert[vert],vert[vert[vert]],vert[vert[vert[vert]]]))))<2e-13
    tau=.61
    # Matrix entries here are densities relative to uniform single-slice probability.
    K=lambda a:1+tau**a*(np.eye(h)*h-1)
    n,a=5,2
    z=1+(h-1)*tau**(2*n)
    raw=K(n)**2/z
    Fplus=math.sqrt(z)*phi/tau**(2*a)/K(n-2*a)
    m=K(a)@(Fplus*K(n-2*a))@K(a)/(h*h*K(n))
    assert abs(raw.mean()-1)<2e-13 and np.min(raw)>0
    assert np.max(abs(np.sqrt(raw)*m-phi))<5e-12
    D=(raw*m*m).mean()
    assert abs(D-1)<3e-13
    rows=[]
    for j in range(1,L):
        ix=np.ix_(perm,perm)
        diff=raw*(m*m-m[ix]**2)
        cov=np.mean(raw*m*m[ix])
        expect=.6*math.cos(2*math.pi*j/L)+.4*math.cos(4*math.pi*j/L)
        assert abs(cov-expect)<1e-12
        assert np.max(abs(diff.mean(axis=0)))<2e-12 and np.max(abs(diff.mean(axis=1)))<2e-12
        # Nonlinear classifier versus the complete dictionary of additive functions.
        tv=np.sum(np.maximum(diff,0))/h**2
        assert tv>.4
        sq=diff[::25,:25]/25
        # Left depends on first two coordinates, right only on last two.
        assert np.max(abs(np.repeat(np.tile(sq*25,(1,25)),25,axis=0)-diff))<1e-11
        largest=np.linalg.svd(sq,compute_uv=False)[0]
        assert largest<=2*.6+1e-11
        rows.append([round(t,9) for t in (cov,tv,largest)])
        perm=mapping([j+1,2*(j+1),0,0])
    return rows

def rank():
    table=[]
    # Full D is one for every multiplicity. Tests with rank <= r.
    for b in (2,8,32,128,512):
        for r in (1,4,16,64):
            # Single angular frequency distributed equally over b copies.
            bound=F(math.isqrt(r),b)
            assert bound**2==F(r,b*b)
            table.append([b,r,str(bound)])
    return table

def low():
    x=np.arange(12)*np.pi/6
    c=np.mean(np.cos(x)**2)
    assert abs(c-.5)<1e-14
    return [dict(negative_power=j,one_mode=round(1/math.pi,10),
                 full_contribution=round(2.**(-j)/math.pi,12)) for j in (2,8,16,32)]

if __name__=='__main__':
    print(json.dumps(dict(positive_matrix=example(),rank_rows=rank(),weight_error=low(),
                          gauge_field_data=False),sort_keys=True,indent=2))
