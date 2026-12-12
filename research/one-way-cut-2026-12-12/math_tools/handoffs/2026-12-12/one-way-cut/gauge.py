#!/usr/bin/env python3
"""Noncommuting quaternion-group check of the mark, partial row replacement and flips."""
from itertools import product
import numpy as np


def group():
    e=np.eye(4,dtype=int)
    g=np.concatenate((e,-e))
    d={tuple(u):j for j,u in enumerate(g)}
    tab=np.empty((8,8),dtype=int)
    for i,v in enumerate(g):
        for j,w in enumerate(g):
            a,b,c,f=v
            x,y,z,h=w
            tab[i,j]=d[(a*x-b*y-c*z-f*h,a*y+b*x+c*h-f*z,
                        a*z-b*h+c*x+f*y,a*h+b*z-c*y+f*x)]
    inv=np.array([d[tuple(u*[1,-1,-1,-1])] for u in g])
    assert tab[1,2]!=tab[2,1] and np.all(tab[np.arange(8),inv]==0)
    return g,tab,inv


def main():
    g,t,inv=group()
    i=np.arange(8)
    re=g[:,0]
    sign=np.where(g[:,0]**2+g[:,1]**2==1,1,-1)
    assert np.all(sign[t]==sign[:,None]*sign)
    val=8+7*re+6*sign
    cut=8+7*re
    assert min(val)>0 and min(cut)>0
    # F and Fo have integer tables in units of 1/8.
    diff=t[i[:,None],inv[None,:]]
    F=val[diff]
    J=cut[diff]
    fullK=F@F.T
    lowK=J@J.T
    assert np.linalg.eigvalsh(fullK-lowK)[0]>-1e-10
    a,b=np.indices((8,8)).reshape(2,-1)
    ad=t[t[a[:,None],i[None,:]],inv[b[:,None]]]
    m=1+3*re/16+sign/8
    assert np.all(m[t[t[i[:,None],i[None,:]],inv[i[:,None]]]]==m)
    def step(k,flip=0):
        tree=t[4 if flip&1 else 0,ad[:,0]]
        y=t[4 if flip&2 else 0,ad]
        out=(fullK[0,tree,None,None]*k[i[None,:,None],y[:,None,:]]).sum(0)
        return m[:,None]*out*m[None,:]/(64*8*512**2)
    def half(f):
        A=(F[ad[:,0],0,None,None]*f[ad[:,:,None],i[None,None,:]]).sum(0)
        return A,A*m[:,None]/(8*64*64)
    T=step(fullK)
    TJ=step(lowK)
    rhs,A=half(F)
    raw,B=half(J)
    assert np.max(abs(T-A@A.T))<1e-14
    assert np.max(abs(TJ-B@B.T))<1e-14
    # Check extraction on actual X,U,Y by enumerating Haar root and tree symbol.
    # The two spatial links are parallel. With tree symbol z and Haar root r the
    # second frame is r*z. A common frame, not a frame per edge, acts on both.
    u,r,z=np.indices((64,8,8)).reshape(3,-1)
    hv=t[r,z]
    X1=t[t[r[:,None],i[None,:]],inv[hv,None]]
    Y1=t[t[r[:,None],ad[u]],inv[hv,None]]
    tree_weight=F[0,z]*F[ad[u,0],z]
    assert np.all(F[t[r,inv[hv]],0]*F[Y1[:,0],0]==tree_weight)
    # Original price times K_J/K cancels both posterior denominators.
    for j in range(8):
        sample=(J[X1,j].T*tree_weight)@J[Y1,j]
        assert np.array_equal(sample,np.outer(raw[:,j],raw[:,j]))
    print("8^3 marked entries from 4096 choices each, checked in integers")
    P=np.linalg.matrix_power
    n=3
    Z=np.trace(P(T,2*n))
    u0=np.trace(P(T,4*n))/Z**2
    C=A.T@P(T,n-1)@A/np.sqrt(Z)
    assert np.max(abs(C-P(A.T@A,n)/np.sqrt(Z)))<1e-13
    assert abs(np.trace(P(C,4))-u0)<1e-13
    assert np.linalg.norm(T@TJ-TJ@T)>1e-8
    M=B.T@P(T,n-1)@B/np.sqrt(Z)
    assert np.linalg.norm(M-P(B.T@B,n)/np.sqrt(Z))>1e-7
    assert abs(np.trace(P(M,4))-np.trace(P(T@TJ@T,4))/Z**2)<1e-13
    assert np.trace(P(M,4))<=u0+1e-14
    print("true u %.10f two-cut mass %.10f naive-power error %.8g"%(
        u0,np.sum(M*M),np.linalg.norm(M-P(B.T@B,n)/np.sqrt(Z))))
    # Independent public rotations at the two cuts, repeated A,B,A,B in the long circle.
    nodes=np.array([0,1,3])
    omega=np.array([.625,.125,.25])
    terms=[A[:,t[z,nodes]]*np.sqrt(8*omega) for z in range(8)]
    assert np.linalg.norm(sum(H@H.T for H in terms)/8-T)<1e-13
    q=[]
    for X,Y in product(terms,repeat=2):
        D=X.T@P(T,n-1)@Y/np.sqrt(Z)
        z=np.sum(D*D)
        h=np.trace(P(D@D.T,2))
        assert abs(h-np.trace(P(X@X.T@P(T,n-1)@Y@Y.T@P(T,n-1),2))/Z**2)<1e-13
        q.append((z,h,h/z**2))
    z,h,pr=np.array(q).T
    assert abs(z.mean()-1)<1.e-14 and h.mean()>=u0-1e-14
    assert h.mean()+1.e-14>=np.mean(z*np.sqrt(pr))**2
    print("64 rotation pairs, E z %.9f E h %.9f E conditional purity %.9f"%(
        z.mean(),h.mean(),pr.mean()))
    # Every subset of the 12 temporal plaquettes on a six-step circle.
    transfer=[step(fullK,j) for j in range(4)]
    vals=[]
    for order in product(range(4),repeat=6):
        M=np.eye(8)
        for j in order:
            M=M@transfer[j]
        vals.append(np.trace(M)/Z)
    assert min(vals)>0 and max(vals)<=1+1e-13
    print("4096 electric sign patterns min %.10f max %.10f"%(min(vals),max(vals)))
    print("OK noncommuting finite control, not a production Wilson chain")


if __name__=="__main__":
    main()
