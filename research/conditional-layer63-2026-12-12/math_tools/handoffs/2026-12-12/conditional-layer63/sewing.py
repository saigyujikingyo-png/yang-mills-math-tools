"""Short-circle swap, one-sided and relative-entropy identities (31)--(41)."""
from fractions import Fraction as F
from itertools import product
from math import log, sqrt
import numpy as np


def kl(p,q):
    return sum(float(x)*log(float(x/y)) for x,y in zip(p,q) if x)


def fair(p,q):
    return sum((x-y)**2/(2*(x+y)) for x,y in zip(p,q) if x+y)


def h(p,s,t):
    return sum(x*y/(x+t*y) for x,y in zip(p,s) if x+t*y)


def logsum_aff(p,q):
    return sum(sqrt(float(x*y)) for x,y in zip(p,q))


def compare4(T,ell):
    # Fixed four-word assignment before moving any cut.
    K=np.linalg.matrix_power(T,ell)
    Z=int(np.trace(K@K))
    A=int(np.trace(K@K@K@K))
    u=F(A,Z*Z)
    P=[]; Q=[]; S=[]
    for i,j,k,l in product(range(len(K)),repeat=4):
        a=int(K[i,j]*K[k,l])
        b=int(K[i,l]*K[k,j])
        P.append(F(a*a,Z*Z))
        Q.append(F(b*b,Z*Z))
        S.append(F(a*b,A))
    assert sum(P)==sum(Q)==sum(S)==1
    assert all(x*y==u*u*z*z for x,y,z in zip(P,Q,S))
    for p in (P,Q):
        assert h(p,S,u)==F(1,2)
        assert abs(kl(S,p)+log(float(u)))<3e-14
        D=fair(p,S)
        assert u>=1-2*D/(1-D)
        assert float(u)+1e-13>=2*logsum_aff(p,S)**2-1
    for t in [u,F(1,100),F(1,2),F(1),F(12)]:
        assert h(P,S,t)+h(Q,S,u*u/t)==1
    # Once the four end-slices are opened on both sides, the paired law
    # consists of four powers, two of length 2j and two of length ell-2j.
    L=len(T)
    for j in range((ell+1)//2):
        short=np.linalg.matrix_power(T,2*j)
        long=np.linalg.matrix_power(T,ell-2*j)
        C=np.zeros((L*L,L*L))
        for a,b,c,d in product(range(L),repeat=4):
            C[a*L+b,c*L+d]=sqrt(float(F(int(short[a,b]*long[b,c]*short[c,d]*long[d,a]),Z)))
        assert abs(np.sum(C*C)-1)<2e-14
        sw1=np.einsum("ij,kl->ijkl",C*C,C*C)
        sw2=sw1.transpose(0,3,2,1)
        truth=np.sqrt(sw1*sw2).sum()
        assert abs(truth-np.trace(np.linalg.matrix_power(C@C.T,2)))<5e-14
        assert truth<=float(u)+2e-14
        if not j:
            assert abs(truth-float(u))<2e-14
    return u


def compare3(T,b,c):
    B=np.linalg.matrix_power(T,b); C=np.linalg.matrix_power(T,c)
    Zp=int(np.trace(B@B)); Zq=int(np.trace(C@C)); Zs=int(np.trace(B@C))
    p=[F(int(x)**2,Zp) for x in B.flat]
    q=[F(int(x)**2,Zq) for x in C.flat]
    s=[F(int(x*y),Zs) for x,y in zip(B.flat,C.flat)]
    assert sum(p)==sum(q)==sum(s)==1
    u2=F(Zs**2,Zp*Zq)
    assert abs(kl(s,p)+kl(s,q)+log(float(u2)))<1e-13
    for t in [F(1,100),F(1,2),F(12)]:
        assert h(p,s,t)+h(q,s,u2/t)==1
    delta=(fair(p,s)+fair(q,s))/2
    assert u2>=max(0,1-2*delta/(1-delta))**2
    # Read the two moving frontiers by disclosing j steps, common other arm.
    for j in range((b+1)//2):
        Bj=np.linalg.matrix_power(T,b-2*j); Cj=np.linalg.matrix_power(T,c-2*j)
        Bp=np.linalg.matrix_power(T,b+2*j); Cp=np.linalg.matrix_power(T,c+2*j)
        P=[F(int(x*y),Zp) for x,y in zip(Bj.flat,Bp.flat)]
        Q=[F(int(x*y),Zq) for x,y in zip(Cj.flat,Cp.flat)]
        S1=[F(int(x*y),Zs) for x,y in zip(Cj.flat,Bp.flat)]
        S2=[F(int(x*y),Zs) for x,y in zip(Bj.flat,Cp.flat)]
        assert min(map(sum,(P,Q,S1,S2)))==max(map(sum,(P,Q,S1,S2)))==1
        J=kl(S1,P)+kl(S2,Q)
        pqr=[log(float(F(int(x),int(y)))) for x,y in zip(Cj.flat,Bj.flat)]
        diff=sum(float(x-y)*r for x,y,r in zip(S1,S2,pqr))
        assert abs(J+log(float(u2))-diff)<1e-13
        assert -1e-13<=diff<=max(pqr)-min(pqr)+1e-13
        delta=(fair(P,S1)+fair(Q,S2))/2
        assert u2>=max(0,1-2*delta/(1-delta))**2


def finite_readers(T,ell):
    # Test the distinction between averaging a conditional joint table and
    # independently averaging the four factors over public positions.
    K=np.linalg.matrix_power(T,ell)
    J=np.array(K*K,dtype=float)/float(np.trace(K@K))
    R=np.sqrt(J)
    val=np.trace(np.linalg.matrix_power(R,4))
    ind=np.outer(J.sum(1),J.sum(0))
    I=np.sum(J*np.log(J/ind))
    assert val+1e-13>=np.exp(-2*I)
    v0=(val+1)/2
    v1=np.trace(np.linalg.matrix_power(np.sqrt((J+ind)/2),4))
    return v0,v1


def run():
    count=0
    for d in (F(1,50000),F(1,1000),F(1,20),F(1,5),F(2,3)):
        # Two-point sharpness of the one-number lower bound (36).
        P=(F(0),F(1)); S=(2*d/(1+d),(1-d)/(1+d))
        assert fair(P,S)==d
        for t in [F(1,17),F(1,3),F(1)]:
            assert h(P,S,t)==(1-d)/(1+d+(1-d)*t)
        count+=1
    assert (1-F(94636,100000))/(3-F(94636,100000))==F(1341,51341)
    tests=cases=0
    for pts in [[[5,1],[1,4]],[[9,2,1],[2,6,1],[1,1,6]],
                [[4,1,1],[1,4,1],[1,1,4]]]:
        T=np.array(pts,dtype=object)
        for n in range(1,9):
            compare4(T,n);tests+=1
            for k in range(1,7):
                compare3(T,n,n+k)
                cases+=1
    true,false=finite_readers(np.array([[5,1],[1,4]],dtype=object),1)
    assert true!=false
    print("purity short-circle tests",tests,"three-circle KL tests",cases,
          "sharpness",count,"shared reader vs mixed table",true,false)


if __name__=="__main__":
    run()
