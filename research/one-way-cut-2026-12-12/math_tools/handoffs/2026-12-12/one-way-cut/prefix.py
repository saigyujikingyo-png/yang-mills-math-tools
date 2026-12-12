#!/usr/bin/env python3
"""Small finite experiments for the order of observing Haar rotations and (54)."""
import math
from fractions import Fraction as F
import numpy as np
from scipy.special import ive, roots_jacobi


def check_prefix():
    # A strictly positive symmetric Gram followed by a nonuniform Markov background.
    n=5
    x=np.arange(n*n)
    t=((x[:,None]+3)*(2*x[None,:]+5)%31+2).astype(float)
    C=t@t.T
    C/=np.linalg.norm(C)
    joint=C*C
    a=joint.sum(1)
    p=joint/a[:,None]
    l=np.linalg.eigvalsh(C)[-1]**2
    u=np.sum((C@C.T)**2)
    I=np.sum(joint*np.log(p/a[None,:]))
    assert -math.log(l)<=I+1e-14 and u+1e-14>=l*l
    w=np.array([.125,.375,.5])
    nodes=np.array([0,1,3])
    r,i=np.indices((n,len(w)))
    v=(r+nodes[i])%n
    table=p.reshape(n*n,n,n)[:,v[:,:,None,None],v[None,None,:,:]]
    table*=w[None,None,:,None,None]*w[None,None,None,None,:]
    enc=table.reshape(n*n,-1)
    assert np.max(abs(enc.sum(1)-1))<1e-14
    assert np.max(abs(np.sqrt(enc)@np.sqrt(enc.T)-np.sqrt(p)@np.sqrt(p.T)))<2e-14
    encoded=np.sqrt(enc*a[:,None])
    assert abs(np.sum((encoded@encoded.T)**2)-u)<1e-13
    erased=table.sum((1,3)).reshape(n*n,-1)
    assert np.max(abs(erased-w[:,None].dot(w[None,:]).reshape(1,-1)))<1e-14
    q=np.empty_like(table)
    second=np.einsum("x,xijkl->ijkl",a,table)
    # Trial chain with uniform public rotations and the true unrooted private labels.
    for j in range(n):
        for l0 in range(n):
            qi=second[j].sum((1,2))/second[j].sum()
            z=second[j,:,l0,:]
            q[:,j,:,l0,:]=(qi[:,None]/n**2)*(z/z.sum(1)[:,None])
    assert np.max(abs(q.reshape(len(a),-1).sum(1)-1))<1e-12
    q=q[0].ravel()
    response=np.sqrt(enc)@np.sqrt(q)
    lam1=a@response**2
    assert (a@response)**2<=lam1+1e-13<=l+2e-13
    Cpriv=Cr=privKL=rotKL=0.
    minbound=0.
    for k in range(4):
        b=table.reshape((n*n,math.prod(table.shape[1:1+k]),table.shape[1+k],-1)).sum(-1)
        h=b.sum(-1)
        law=b/h[:,:,None]
        for j in range(law.shape[1]):
            z=law[:,j,:]
            sq=np.sqrt(z)
            loss=1-sq@sq.T
            cost=(h[:,j]*a)@loss@a
            if k%2==0:
                assert law.shape[-1]==n
                v1=np.max(((n*z-1)**2).mean(1))
                lo=n*np.min(z)
                assert np.max(loss)<=min(2*v1,v1/(2*lo))+1e-14
                assert np.max(1-sq.sum(1)/math.sqrt(n))<=v1/(2*(1+math.sqrt(lo))**2)+1e-14
                Cr+=cost
                minbound+=min(2*v1,v1/(2*lo))*(a@h[:,j])
                rotKL+=(a*h[:,j])@np.sum(z*np.log(n*z),axis=1)
            else:
                zbar=(a*h[:,j])@z/(a@h[:,j])
                privKL+=(a*h[:,j])@np.sum(z*np.log(z/zbar),axis=1)
                Cpriv+=cost
    KL=np.sum(a[:,None]*enc*np.log(enc/q))
    assert abs(KL-rotKL-privKL)<1e-12 and KL>=I-1e-12
    assert minbound>=Cr-1e-12
    assert u>=max(0,1-Cpriv-Cr)**2-1e-12
    print("rooted example u, lambda, I, KL %.10f %.10f %.10f %.10f"%(u,l,I,KL))
    print("private, rotation, local rotation bound %.10f %.10f %.10f"%(Cpriv,Cr,minbound))
    print("erasing rotations incorrectly gives purity one")


def check_shadow():
    w=np.array([2.,3.,5.,7.])/17.
    f=np.array([[1,2,7],[1,8,1],[3,3,4],[2,1,7]],float)/10
    p=w@f
    q=np.array([.25,.40,.35])
    KL=p@np.log(p/q)
    # Deliberately non-reversible K with the prescribed invariant weights.
    K=np.eye(4)+(np.roll(np.eye(4),1,1)-np.eye(4))/(17*w[:,None])
    assert np.max(abs(w@K-w))<1e-14
    assert np.max(abs(K*w[:,None]-K.T*w[None,:]))>.01
    cases=0
    for ell in (q,p,np.array([.04,.23,.46]),np.array([1.1,1.5,3.2])):
        prev=1e10
        for n in (0,1,2,3,8,32,200):
            M=np.linalg.matrix_power(K,n)
            adj=M.T*w[None,:]/w[:,None]
            estimate=p@np.log(ell/q)-1+np.sum(w[:,None]*f*((adj@M)@f)/ell)
            tangent=p@(p/ell-1-np.log(p/ell))
            excess=np.sum(w[:,None]*(M@(f-p))**2/ell)
            assert abs(estimate-KL-tangent-excess)<1e-12
            assert estimate+1e-12>=KL and estimate<prev+1e-11
            prev=estimate
            cases+=1
    # Hidden variable example. Reversibility alone does not imply positive spectrum.
    a=F(9,10)
    bad=4*a*(1-a)-1
    assert bad==-F(16,25) and 2*(a*a+(1-a)**2)-1==-bad
    print("shadow-sweep identities",cases,"single reversible swap",bad,"true KL 0")


def check_wait():
    for B in (1,2,8,64,127):
        for k in range(101):
            p=k/100.
            entropy=cost=calls=0.
            for z in (p,1-p):
                if z==0: continue
                entropy-=z*math.log(z)
                calls+=z/z
                cost+=z*sum((1-z)**j/j for j in range(1,B+1))
            assert calls<=2
            assert -1e-14<=entropy-cost<=(p**(B+1)+(1-p)**(B+1))/(B+1)+1e-14
    print("505 truncated entropy bounds, zeros included")


def check_sphere():
    def a(x):
        return 1. if x==0 else 2*ive(1,abs(x))*math.exp(abs(x))/abs(x)
    z,w=roots_jacobi(80,.5,.5)
    w/=w.sum()
    for s,t in ((0.,0.),(3.1,-3.1),(-.5,1.2),(2.7,4.8),(13.75,-12.2)):
        d,b,c=.25,-.42,1.2
        fs=np.exp(s*z)/a(s)
        ft=np.exp(t*z)/a(t)
        q=np.exp(d*z)/a(d)
        ell=c*np.exp(b*z)
        exact=np.sum(w*fs*(np.log(ell/q)+ft/ell-1))
        mean=0 if s==0 else math.copysign(ive(2,abs(s))/ive(1,abs(s)),s)
        formula=math.log(c*a(d))+(b-d)*mean+a(s+t-b)/(c*a(s)*a(t))-1
        assert abs(exact-formula)<1e-11*(1+abs(formula))
    print("5 six-staple analytic costs including antipodal fields")


if __name__=="__main__":
    check_prefix()
    check_shadow()
    check_wait()
    check_sphere()
    print("OK sequential and one-shadow calculations")
