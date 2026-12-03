"""Exact finite controls and floating diagnostics. No Monte Carlo."""
from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path
import sys
import numpy as np
from scipy.special import ive
sys.path.insert(0, str(Path(__file__).resolve().parents[4]))
from scalar.equilibrium_energy import surface_tree
from scalar.shell_flux import incidence, forest_chords, box_geometry


def bessel():
    checked = 0
    for b,l in product([.25,1.,2.299188,2.510363,4.,16.,32.,125.], range(1,36)):
        def a(n):
            return n+b*ive(n+1,b)/ive(n,b)
        u = a(l+1)-a(1)
        dot = l*(l+2)-(a(l+1)+a(1))*u
        assert u>0 and -2*u<=dot<=0 and u>=l-b-1e-12
        def ratio(t):
            return (ive(l+1,t*b)/ive(1,t*b))/(ive(l+1,b)/ive(1,b))
        for t in [.5,.6,.95,.99,1.05,1.6,2.]:
            assert np.log(ratio(t)) >= (1-t**-2)*u/2-1e-10
            if t<1:
                d = 1-t
                assert d*u-1e-11 <= -np.log(ratio(t)) <= (d+6*d*d)*u+1e-11
                p=2*d
                err=abs((1-p)+p*ratio(.5)-ratio(t))
                assert err<=6*d*.5*(u+u*u)+1e-12
            checked+=1
    return checked


def projection():
    edges,_,faces=box_geometry(1)
    full=incidence(faces,edges)
    interior=np.diff(full.indptr)==4
    tree=surface_tree(1)
    cols=[k for k in forest_chords(edges,1,0) if edges[k] not in tree]
    D=full[interior][:,cols].toarray()
    gram=D.T@D
    frame=np.linalg.solve(np.linalg.cholesky(gram), D.T)
    labels=[f[1:] for f,b in zip(faces,interior) if b]
    assert D.shape==(216,136)
    n=0
    for plane in combinations(range(4),2):
        sub=frame[:,[l==plane for l in labels]]
        ev=np.linalg.eigvalsh(sub@sub.T)
        assert min(ev)>-1e-11 and max(ev)<1+1e-11
        assert abs(sum(ev)-136/6)<1e-10
        for s in [-1.,-.2,.2,1.]:
            assert sum(np.log1p(np.expm1(s)*ev))>=s*sum(ev)-1e-11
            n+=1
    return dict(faces=len(labels),rank=len(cols),trace=str(Q(136,6)),tilts=n)


def finite():
    A=np.array([[4,1],[1,2]],dtype=object)
    B=np.array([[2,1],[1,5]],dtype=object)
    assert (A@B!=B@A).any()
    tests=0
    for word in product([A,B],repeat=4):
        L=np.identity(2,dtype=object)
        rhs=1
        for x in word:
            L=L@x
            rhs*=np.trace(np.linalg.matrix_power(x,4))
        assert np.trace(L)**4<=rhs
        tests+=1
    # Noncommuting arm, rational positive matrix with a null space.
    H=np.array([[1,2,-2],[-4,1,1],[1,0,1]],dtype=object)
    K=np.diag(np.array([Q(1),Q(4,5),Q(0)],dtype=object))
    T=np.diag(np.array([Q(1),Q(4,5),Q(1,32)],dtype=object))
    N=24
    power=np.linalg.matrix_power
    Z=np.trace(power(T,N))
    def c(F,n):
        return np.trace(power(F,n)@H@power(F,N//2-n)@H.T)/Z
    r=Q(9,10)
    n=3
    weights=[(K[i,i]/K[j,j], K[i,i]**n*K[j,j]**(N//2-n)*H[i,j]**2/Z)
             for i,j in product(range(2),repeat=2)]
    slow=sum(w for x,w in weights if x>=r)
    assert 0<slow<c(K,n)
    for k in range(1,5):
        assert c(K,n+k)==sum(w*x**k for x,w in weights)
        assert slow*r**k<=c(K,n+k)
        assert max(0,c(K,n+k)-r**k*c(K,n))**2<=slow*c(K,n+2*k)
    for j in range(1,N//2):
        # The arm norm is at most its Frobenius norm.
        assert abs(c(T,j)-c(K,j))<=N//2*Q(1,32)*sum((H*H).flat)
    # Omission fraction identical while a spectator approaches unit transfer.
    for l in [2,10,100,1000]:
        S=np.diag(np.array([Q(1),1-Q(1,l)],dtype=object))
        A1=np.kron(T,S)
        B1=np.kron(K,S)
        assert np.trace(power(A1-B1,N))*Z==np.trace(power(T-K,N))*np.trace(power(A1,N))
    return dict(noncommuting_products=tests,slow_weight=str(slow),shifts=4,spectators=4)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    print(json.dumps(dict(bessel_grid=bessel(),box=projection(),finite=finite()),indent=2,sort_keys=True))
