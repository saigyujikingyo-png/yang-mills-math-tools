"""Small continuous-time positive kernels with an endpoint cut that need not commute.

We use quadrature-free matrix derivatives. Regression tests only.
"""
from math import exp, log, sqrt
import numpy as np


def near(a,b):
    assert np.max(np.abs(a-b))<=3e-10*(1+np.max(np.abs(b))), (a,b)


def one(rng,n,R,b,tau):
    A = rng.uniform(.15,.6,(n,n))
    A = (A+A.T)/2
    A = A + np.diag(rng.uniform(-1.5,1.5,n))
    E,V = np.linalg.eigh(A)
    E = (E[-1]-E)*rng.uniform(.005,.8)
    E = E + log(sum(np.exp(-R*E)))/R
    def U(t,k=0):
        return (V*(np.exp(-t*E)*(-E)**k))@V.T
    rho = np.diag(U(R))
    near(np.sum(rho),1.)
    g = np.sqrt(rho)
    X = U(b)
    P = X*U(R-b)
    S = np.outer(rho,rho)
    keep = X<=exp(tau)*np.outer(g,g)
    B = X*keep
    p = P[~keep].sum()
    assert p<=P[np.log(P/S)>tau/2].sum()+exp(-tau/2)+1e-11
    assert np.sum(B*B)<=exp(tau)+1e-11
    F = lambda t,k=0: B@U(t,k)
    Z = lambda t,k=0: np.sum(B*F(t,k))
    r=R-2*b
    M=Z(r)
    assert 1-2*p-1e-11<=M<=1-p+1e-11
    if M<.5:
        return (0,0,0)
    noncommuting = int(np.max(np.abs(B@U(1)-U(1)@B))>1e-10)
    def triple(X,Y,d):
        return np.einsum('ij,jk,ik->ijk',X,U(d),Y)
    def ratio(Y,X):
        return np.divide(Y,X,out=np.zeros_like(X),where=X>0)
    def tv(P):
        return np.sum(abs(P-P.swapaxes(1,2)))/2
    def A2(t):
        return np.sum(F(t,1)*ratio(F(t,1),F(t))*F(r-t))/M
    V2=Z(r,2)/M
    bound = .5*log(np.sum(B**2)/M)
    assert -1e-10<=A2(2)-V2<=bound+1e-10
    for delta in (.01,.4,1.):
        d=r-4-delta
        old=triple(U(b+2),U(b+2+delta),d)
        new=triple(F(2),F(2+delta),d)
        near(new.sum(),M)
        assert np.min(old-new)>=-1e-11
        assert tv(old)<=2*p+tv(new)+1e-11
        assert tv(new)/M<=.5*delta*sqrt(max(0,2*bound))+1e-10
        f=ratio(F(2,1),F(2))[:,:,None]
        g=ratio(F(2+delta,1),F(2+delta))[:,None,:]
        near((new*f*g).sum(),Z(r,2))
        near((new*(f-g)**2).sum()/M,A2(2)+A2(2+delta)-2*V2)
        t=2.
        W=lambda u: (F(u)+F(u+delta))/2
        S=triple(W(t),W(t),d)
        s=ratio(F(t+delta)-F(t),delta*W(t))
        near(S*delta*(s[:,None,:]-s[:,:,None]),new-new.swapaxes(1,2))
        near(S.sum(),(Z(r-delta)+2*M+Z(r+delta))/4)
    return (1,noncommuting,int(p>1e-9))


def run():
    rng = np.random.default_rng(651116)
    vals=[]
    for n in (2,3,5,7,9):
        for b in (.5,1.,2.):
            for tau in (.025,.12,.5,.8,1.5,3.):
                for _ in range(12):
                    vals.append(one(rng,n,20,b,tau))
    a,b,c=map(sum,zip(*vals))
    assert b>=60 and c>=60
    return dict(total=len(vals),retained=a,noncommuting=b,cut=c)


if __name__=='__main__':
    print(run())
