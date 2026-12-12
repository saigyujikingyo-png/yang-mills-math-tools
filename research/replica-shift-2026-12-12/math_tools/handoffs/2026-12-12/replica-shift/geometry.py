"""Exact checks on the original time-circle product and the rounded geometry."""
from fractions import Fraction as F
from math import comb, ceil, floor
import itertools
import numpy as np


def verify():
    count=0
    for N in range(256,6001,4):
        for p in (2,4,6,8,10,14,18,30,42,64):
            L=F(N,p)
            if L<96:continue
            ell0=2*(N//(16*p))
            ell=2*(N//(8*p))
            delta=1-F(4*p*ell,N)
            centers=[i*N//p for i in range(p+1)]
            assert centers[-1]==N
            assert 0<=delta<8/L and delta<1/2
            for n,m in zip(centers,centers[1:]):
                assert abs((m-n)-L)<1 and m-n-ell0>3*L/4
                assert m-n-ell-L/8-8-L/128>0
            for d in {ceil(L),N//2}:
                weights=[1/F(p),(d-L)/N,1/F(p),(N-d-L)/N]
                assert min(weights)>=0 and sum(weights)==1
            # 1/4 of the short trace and 3/4 of the long one
            assert (1-2*delta)/4+(3+delta)/4==1-delta/4
            assert 4*p*ell==(1-delta)*N and F(4*(N-p*ell),3)==(1+delta/3)*N
            count+=1
    # First k coefficients of the buffered difference must be 1,0,...,0.
    for k in range(1,65):
        z=[sum((-1)**i*comb(k,i)*comb(k+j-i-1,j-i)
               for i in range(max(0,j-k+1),min(k,j)+1)) for j in range(2*k)]
        assert z[:k]==[1]+[0]*(k-1)
        assert all(sum(a*comb(j,i) for j,a in enumerate(z))==0 for i in range(k))
        assert sum(map(abs,z))<=2**(3*k)
    # Counterexample to the uncorrected convex interpolation coefficient.
    delta=F(1,25)
    lhs=(1-delta)/4+(3+delta)/4
    small=1-delta/2+delta/4
    assert lhs==1 and lhs-small==delta/4
    # Enumerate an 8-layer positive circle with two full endpoints. P is read
    # in the opposite, old arm, and every shift of P*U after the first is old.
    T=np.array([[8.,3.],[3.,5.]])
    cells=np.array(list(itertools.product([0,1],repeat=8)))
    pr=np.prod(T[cells,np.roll(cells,-1,axis=1)],axis=1)
    pr/=pr.sum()
    def words(c):
        v=2*c-1
        p=np.column_stack([v[:,7],v[:,7]*v[:,0],v[:,0]])
        u=np.column_stack([v[:,1],v[:,1]*v[:,0],v[:,1]+v[:,0]])
        return p,u
    def square(x,w):return (x.T*w)@x
    p,u=words(cells)
    w=p*u
    # For k=1 use H=2. The shifted support is the old arm 4..7,0.
    pt,ut=words(np.roll(cells,2,axis=1))
    D=w-pt*ut
    covtotal=np.zeros((3,3))
    oldtotal=np.zeros((3,3))
    for idx in range(4):
        m=cells[:,0]+2*cells[:,4]==idx
        b=pr[m]/pr[m].sum()
        covtotal+=pr[m].sum()*square(u[m]-b@u[m],b)*square(p[m],b)
    for idx in range(32):
        m=cells[:,[0,4,5,6,7]]@np.array([1,2,4,8,16])==idx
        b=pr[m]/pr[m].sum()
        oldtotal+=pr[m].sum()*square(w[m]-b@w[m],b)
    assert np.max(abs(oldtotal-covtotal))<1e-14
    assert np.linalg.eigvalsh(square(D,pr)-oldtotal)[0]>-1e-14
    return dict(integer_layouts=count,buffered_differences=64,circle_atoms=len(pr),
                old_missing=str(lhs-small),trace=round(float(covtotal.sum()),10))
