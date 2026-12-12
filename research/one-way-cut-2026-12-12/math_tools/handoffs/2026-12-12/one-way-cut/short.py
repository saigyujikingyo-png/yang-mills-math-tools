#!/usr/bin/env python3
"""Endpoints, independent arms, common depth, and the orientation identity."""
from math import log, sqrt
import itertools
import numpy as np


def verify(test, tol=3e-11):
    assert abs(float(test)) < tol, test


def kl(p,q):
    return np.sum(p*np.log(p/q))


def aff(p,q):
    return float(np.sum(np.sqrt(p*q)))


def residual(p,q,t):
    return float(np.sum(p*q*t/(p+t*q))/(1+t))


def expand(pair):
    p=np.einsum('ij,kl->ijkl',pair,pair)
    q=p.swapaxes(1,3)
    return p,q


def run(k,N,D):
    # The matrix is in the flat Hilbert basis; pi and K implement the Doob form.
    w,h=np.linalg.eigh(k)
    assert w[0]>0 and k.min()>0
    g=abs(h[:,-1])
    pi=g*g
    k=k/w[-1]
    T=lambda j:np.linalg.matrix_power(k,j)
    K=lambda j:T(j)/(g[:,None]*g[None,:])
    Z=lambda j:np.trace(T(j))
    J=T(N)**2/Z(2*N)
    P,Q=expand(J)
    u=Z(4*N)/Z(2*N)**2
    verify(aff(P,Q)-u)
    S=np.einsum('ab,bc,cd,da->abcd',T(N),T(N),T(N),T(N))/Z(4*N)
    verify(np.max(abs(S-np.sqrt(P*Q)/u)))
    verify(kl(S,P)+log(u))
    verify(kl(S,Q)+log(u))
    tlist=[.01,.125,.625,1,2,10,99]
    raw=[residual(P,Q,t) for t in tlist]
    # Ordered forward/reverse endpoint fields at every depth.
    n=len(k)
    pts=np.indices((n,)*8,dtype=int).reshape(8,-1)
    left=pts[::2]
    right=pts[1::2]
    info={}
    dts={}
    for h in set((1,D)):
        B=T(2*h)
        V=T(N-2*h)
        W=np.prod(B[left,right],axis=0)
        def twisted(perm,den):
            return W*np.prod(V[right,left[list(perm)]],axis=0)/den
        p=twisted((1,0,3,2),Z(2*N)**2)
        q=twisted((3,2,1,0),Z(2*N)**2)
        plus=twisted((1,2,3,0),Z(4*N))
        minus=twisted((3,0,1,2),Z(4*N))
        for arr in (p,q,plus,minus):verify(arr.sum()-1)
        verify(np.max(abs(np.sqrt(p*q)-u*np.sqrt(plus*minus))))
        verify(aff(p,q)-u*aff(plus,minus))
        f=plus.reshape((n,)*8)
        verify(np.max(abs(f.transpose(1,0,3,2,5,4,7,6).ravel()-minus)))
        assert 1-aff(plus,minus)<=16*(1-aff(f,f.swapaxes(0,1)))+1e-11
        # One true arm x,u,v,y with the opposite arc of length N.
        joint=np.einsum('xu,uv,vy,yx->xuvy',T(h),T(N-2*h),T(h),T(N))/Z(2*N)
        xu=joint.sum(axis=(2,3))
        vy=joint.sum(axis=(0,1))
        xy=joint.sum(axis=(1,2))
        verify(np.max(abs(xy-J)))
        ref=np.einsum('xy,xu,vy->xuvy',J,xu/xu.sum(axis=1)[:,None],
                     vy/vy.sum(axis=0)[None,:])
        I=kl(joint,ref)
        mi=kl(joint,np.einsum('xu,vy->xuvy',xu,vy))-kl(J,np.outer(J.sum(axis=1),J.sum(axis=0)))
        verify(I-mi)
        R=K(h)*pi[None,:]
        ref0=np.einsum('xy,xu,yv->xuvy',J,R,R)
        ratio=np.sum(joint*joint/ref0)
        verify(ratio-Z(2*N-4*h)/Z(2*N))
        assert -1e-13<=I<=kl(joint,ref0)+1e-13<=log(ratio)+2e-13
        assert log(ratio)<=4*h/N*log(Z(N)/Z(2*N))+1e-13
        dts[h]=[r-residual(p,q,t) for r,t in zip(raw,tlist)]
        assert min(dts[h])>=-2e-13 and max(dts[h])<=2*I+2e-13
        info[h]=I
    # Local erasure reports: A is calibrated on this finite fair experiment only.
    pdrop=.04
    C=np.concatenate(((1-pdrop)*np.eye(n),pdrop*np.ones((n,1))),axis=1)
    reports=C.T@J@C
    p,q=expand(reports)
    B=np.sqrt(reports)
    verify(aff(p,q)-np.sum((B@B.T)**2))
    a0=raw[3]
    a1=residual(p,q,1)
    E=a1-a0
    assert E>=-1e-13 and dts[1][3]>0
    A=max(1,E/dts[1][3])
    bound=4*a1-8*A*info[1]-16*sqrt(A*info[1]*info[D])
    assert bound<=u+2e-12
    assert 1>u and aff(p,q)>u
    # Two iid draws of the first interior time conditional on a common pair.
    arm=np.einsum('xu,uy->xyu',T(1),T(N-1))/T(N)[:,:,None]
    assert np.max(abs(arm.sum(axis=2)-1))<1e-11
    F=arm[:,:,0]
    one=(F*J).sum()
    verify(one-T(2*N)[0,0]/Z(2*N))
    same=(F*F*J).sum()
    assert same>one**2+1e-10
    return u,aff(p,q),info[1],bound,same-one**2


def main():
    # When 4h>N the secant from (26) points the other way.
    z=lambda s:1+.8**s
    assert log(z(8)/z(20))>1.2*log(z(10)/z(20))
    print("N=10 h=3 excluded: last inequality of (26) reverses")
    W=(np.array([[3.,.2],[.2,2.6]]),np.array([[5.,.5,.4],[.5,4.,.6],[.4,.6,3.4]]))
    n=0
    for k,N,D in itertools.product(W,(14,16,18),(2,3)):
        u,ar,i,b,d=run(k,N,D)
        n+=1
        if (N,D)==(14,3):
            print("states",len(k),"N",N,"D",D,"u %.10f report Aff %.10f I1 %.10f fair lower %.10f arm cost %.10f"%(u,ar,i,b,d))
    # Mixing depth before square root can err in both directions.
    w=np.array([.5,.5])
    J0=np.array([[.5,0],[0,.5]])
    J1=np.array([[0,.5],[.5,0]])
    V=lambda M:aff(*expand(M))
    verify(V((J0+J1)/2)-1)
    verify((V(J0)+V(J1))/2-.5)
    B=np.diag(w)
    x=np.diag([1.,0])
    y=np.diag([0.,1])
    verify((V(x)+V(y))/2-V(B)-.5)
    print("depth-averaged and pooled affinities (1/2,1), (1,1/2)")
    print("OK",n,"layouts;",2*n*7,"posterior increments; common-arm and reversed-band checks")


if __name__=="__main__":
    main()
