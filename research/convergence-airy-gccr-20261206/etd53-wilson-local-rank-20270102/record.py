"""Same-record trace, reversal, rank and multiplicity checks in finite dimension."""
import numpy as np
from numpy.linalg import eigvalsh as ev, matrix_power as power
from math import exp,log
from itertools import product

def tr(A,k):
    return np.trace(power(A,k))

def window(H):
    # Orthogonal coordinates for the probability weighted record space.
    d,U=np.linalg.eigh(H)
    X=max(1.,2*log(tr(H,2)))
    cuts=sorted([0.,X]+[-4*log(v) for v in d if exp(-X/4)<v<1-1e-12])
    I=0.
    for a,b in zip(cuts,cuts[1:]):
        Y=U[:,d>=exp(-(a+b)/8)]
        D=Y.shape[1]
        P=Y@Y.T
        diag=P.diagonal()
        weight=diag[:,None]*diag[None,:]
        Q=np.sum(weight*(P/np.sqrt(weight))**32)
        assert D>=1 and Q>0 and D**2<=Q*tr(H,2)*exp(8*b)+1e-8
        I+=(b-a)*(D**6*Q)**.125
    assert log(tr(H,4))-log(tr(H,2))/8<=log(2+I)+1e-10

def one(seed,t,m,erase=False,fiber=False):
    rng=np.random.default_rng(seed)
    n=5
    X=rng.uniform(.02,1.,(n,n))
    K=X@X.T
    P=.73*np.eye(n)+.27*(K+np.diag(K.sum(axis=1).max()-K.sum(axis=1)))/K.sum(axis=1).max()
    T=power(P,t)
    # Paired signals satisfy W(a|x,y)=W(Ja|y,x).
    W=rng.lognormal(0,2.5,(8,n,n)) if not erase else np.ones((8,n,n))
    W+=W[::-1].transpose(0,2,1).copy()
    W/=W.sum(axis=0)
    if fiber:
        a=np.arange(n)%2
        W=np.array([((a[:,None]==i)&(a[None,:]==j)).astype(float)
                    for i in [0,1] for j in [0,1]])
    joint=W*T/n
    nu=joint.sum(axis=(1,2))
    C=joint.sum(axis=2)/nu[:,None]
    C0=np.sqrt(n*nu[:,None])*C
    rev=np.eye(4)[[0,2,1,3]] if fiber else np.eye(8)[::-1]
    B=C0.T@rev@C0
    G=C0.T@C0
    assert ev(G-B)[0]>-1e-10
    re=nu[:,None,None]*C[:,:,None]*(rev@C)[:,None,:]
    assert np.array_equal(re>0,joint>0)
    D=abs(np.log(np.divide(re,joint,out=np.ones_like(re),where=joint>0))).max(axis=(1,2))
    assert np.allclose(re.sum(axis=0)*n,B)
    A=power(P,m)
    H=C0@A@C0.T
    delta=max(abs(ev(T-B)))
    lam=ev(P)[::-1]
    h=np.r_[ev(H)[::-1],np.zeros(n)][:n]
    assert np.all(h<=lam**m+1e-10)
    assert np.all(h>=lam**m*np.maximum(0,lam**t-delta)-1e-10)
    F=lambda u:log(tr(P,u))
    for k in [2,4]:
        s=k*(m+t)
        ED=n*np.sum(D[:,None,None]*joint*power(P,s-t).T)/tr(P,s)
        a=F(s)-k*ED
        b=log(tr(B@A,k))
        c=log(tr(H,k))
        d=F(k*m)
        assert a<=b+1e-9 and b<=c+1e-9 and c<=d+1e-9
        assert d-c<=2*t/m*F(k*m//2)+k*ED+1e-9
    window(H)
    if erase: assert abs(h[1])<1e-10 and lam[1]>.5
    return ev(B)[0]<-1e-9

if __name__=='__main__':
    cases=list(product(range(12),[1,2,3],[1,2,5]))
    negatives=sum(int(one(*x)) for x in cases)
    assert negatives>0
    one(12,1,3,True)
    for i in range(12): one(i,2,3,fiber=True)
    print("12 singular record fibers, matched zero sets")
    print("RC1-4",len(cases),"reversible models with",negatives,"indefinite compressions; lost-mode control passed.")
