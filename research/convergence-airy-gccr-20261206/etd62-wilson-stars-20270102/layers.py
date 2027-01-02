"""LY: spatial walls, a finite conditional field, and scale overlaps."""
import numpy as np
from itertools import product

def walls():
    checks=0
    for L in (4,6,8,12,20,26,32,52):
        old=set(range(L))
        for j in range(1,(L-1).bit_length()+1):
            r=1<<j
            new=set(range(0,L,r))
            assert new<=old
            for a in range(L):
                for b in ((a-1)%L,(a+1)%L):
                    assert a in new or b in new or a//r==b//r
                    checks+=1
            old=new
    return checks

def conditional():
    # V is the last binary spin. A periodic Ising interior with a source.
    n=8
    X=np.array(list(product((-1.,1.),repeat=n+1)))
    Y=X[:,:n]
    p=np.exp(.38*(Y*np.roll(Y,1,axis=1)).sum(1)+.16*Y.sum(1)*X[:,n]+Y@np.linspace(-.2,.3,n))
    p/=p.sum()
    def cond(idx):
        label=((X[:,idx]>0)@(1<<np.arange(len(idx))))
        mass=np.bincount(label,weights=p)
        return np.column_stack([np.bincount(label,weights=p*y)/mass for y in Y.T])[label]
    def covariance(X):
        a=X-p@X
        return a.T@(p[:,None]*a)
    out=[]
    old=Y
    for r in (2,4,8,16):
        idx=list(range(0,n,r))+[n] if r<=n else [n]
        f=cond(idx)
        P=covariance(old)-covariance(f)
        assert np.max(abs(P-covariance(old-f)))<1.e-12
        for i,j in product(range(n),repeat=2):
            if i//r!=j//r or i in idx:
                assert abs(P[i,j])<1.e-12
        out.append(P)
        old=f
    out.append(covariance(old))
    assert np.max(abs(sum(out)-covariance(Y)))<1.e-12
    return out

def gram(P):
    R=[]
    for p in P:
        w,v=np.linalg.eigh(p)
        assert w.min()>-1e-11
        R.append((v*np.sqrt(np.maximum(0,w)))@v.T)
    G=np.array([[np.linalg.norm(i@j,2) for j in R] for i in R])
    norm=np.linalg.norm(G,2)
    assert np.linalg.norm(sum(P),2)<=norm+1.e-10<=G.sum(1).max()+2.e-10
    return norm

if __name__=="__main__":
    checks=walls()
    P=conditional()
    gram(P)
    for n in (4,7,12):
        p=[np.outer(e,e) for e in np.eye(n)]
        assert abs(gram(p)-1)<1.e-10 and abs(gram([p[0]]*n)-n)<1.e-10
    rng=np.random.default_rng(6214)
    for _ in range(50):
        E=[p@p.T for p in rng.normal(size=(5,8,5))]
        B=[.2*e for e in E]
        K=20.
        V=E[-1]
        R=.35*V
        cap=K*np.trace(R)+max(0.,gram(B)-K)*np.trace(V)+np.trace((sum(E)-sum(B))@V)
        assert np.trace(sum(E)@R)<=cap+1.e-10
    print(f"LY: {checks} wall incidences, 5 conditional increments incl. terminal, 6 direction controls, 50 weighted bounds.")
