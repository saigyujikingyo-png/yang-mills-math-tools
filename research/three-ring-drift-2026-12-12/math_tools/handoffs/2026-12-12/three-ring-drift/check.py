#!/usr/bin/env python3
"""Read-only audit of drift, signed mutual increments and the polynomial truncation."""
from fractions import Fraction as F
from itertools import combinations
import math
import numpy as np
import mpmath as mp

def entropy(p,q):
    return float(np.sum(p*np.log(p/q)))

def setup(T,R):
    P=[np.eye(len(T))]
    for _ in range(2*R):
        P.append(P[-1]@T)
    Z=np.trace(P,axis1=1,axis2=2)
    G=np.log(Z)
    p={i:P[i]*P[R-i].T/Z[R] for i in range(1,R)}
    f={i:float((p[i]*np.log(P[i]/P[R-i])).sum()) for i in p}
    m=np.diag(P[R])/Z[R]
    inf={i:entropy(p[i],m[:,None]*m[None,:]) for i in p}
    def omega(i,l):
        a=P[i][:,:,None]*P[l][None,:,:]*P[R-i-l][:,None,:]/Z[R]
        b=P[R-i][:,:,None]*P[l][None,:,:]*P[i+l][:,None,:]/Z[R+2*l]
        assert max(abs(a.sum()-1),abs(b.sum()-1))<1e-12
        return a,b
    def cost(i,l):
        return f[i]-f[i+l]+G[R+2*l]-G[R]
    def J(i):
        return G[i]+G[2*R-i]-2*G[R]
    return P,G,Z,p,f,inf,omega,cost,J

def direct(T,R):
    P,G,Z,p,f,inf,omega,cost,J=setup(T,R)
    count=counts=count4=0
    for i in range(1,R//2):
        for l in range(1,R//2-i+1):
            a,b=omega(i,l)
            assert abs(cost(i,l)-entropy(a,b))<1.1e-12
            assert -1e-11<=cost(i,l)<=J(2*i)+1e-11
            count+=1
            for v in range(i+1,R//2-l+1):
                # AB, BC, CD, DA, with A=-l, B=0, C=i, D=v.
                x=np.einsum("ab,bc,cd,da->abcd",P[l],P[i],P[v-i],P[R-v-l])/Z[R]
                independent=x.sum(1,keepdims=True)*x.sum(2,keepdims=True)/x.sum((1,2),keepdims=True)
                C=entropy(x,independent)
                inc=inf[i]-inf[i+l]-inf[v]+inf[v+l]
                assert abs(2*C-cost(i,l)+cost(v,l)-inc)<1.1e-12
                assert -1e-11<=2*C<=J(2*i)+inc+1e-11 and inc>=-1e-11
                count4+=1
            if (R-2*i)%l==0:
                total=sum(entropy(*omega(t,l)) for t in range(i,R-i,l))
                assert abs(total-(2*f[i]+(R-2*i)/l*(G[R+2*l]-G[R])))<3e-12
                assert total<=2*J(2*i)-2*entropy(p[i], P[i]**2/Z[2*i])+2e-11
                counts+=1
    return np.array([count,counts,count4])

def matrices():
    rng=np.random.default_rng(613)
    n=0
    for d in (2,3,5,6):
        for k in (1,2,3):
            U=rng.uniform(.01,1,(d,d+1))**k
            T=U@U.T+np.diag(rng.uniform(.1,.3,d))
            T/=np.linalg.eigvalsh(T)[-1]
            n+=direct(T,24)
    print("Triple comparisons, complete telescoping intervals, four-slice tests",*n)

def reversal():
    # Same continuous-time graph kernel at different mesh sizes, fixed R=1.
    H=np.array([[.8,-.5,-.2],[-.5,1.8,-.6],[-.2,-.6,1.2]])
    E,U=np.linalg.eigh(H)
    def res(n):
        T=(U*np.exp(-E/n))@U.T
        P,G,Z,p,f,inf,omega,cost,J=setup(T,n)
        a=b=c=0.
        for i in range(n//4,3*n//4):
            q,r=omega(i,1)
            a+=np.sum((np.sqrt(q)-np.sqrt(q.swapaxes(1,2)))**2)
            b+=np.sum((np.sqrt(r)-np.sqrt(q.swapaxes(1,2)))**2)
            c+=entropy(q,r)
        assert np.sqrt(a)<=np.sqrt(c)+np.sqrt(b)+1e-10
        assert c<=2*J(n//2)+1e-10
        return a,b,c,2*J(n//2)
    prev=None
    print("N, sum H2 actual vs swap, sum H2 shifted vs swap, sum KL, 2J")
    for n in (16,32,64,128,256,512):
        z=res(n)
        if prev is not None:
            assert .46<z[1]/prev<.52
        prev=z[1]
        print(n,*["%.10f"%w for w in z])

def red():
    mp.mp.dps=100
    R=48
    print("b v l copies  total J  total conditional information")
    for b,v,l in ((6,18,1),(12,16,4)):
        c=lambda t:mp.expm1(mp.mpf(t)/R)
        ff=lambda x:c(x)*c(R-x)
        k=ff(b+l)-ff(b)-ff(v+l)+ff(v)
        assert k>0
        old=0
        for j in (2,6,12,24,48):
            d=mp.mpf(10)**j
            def h(x):
                p=(d-1)*ff(x)/(d*(d+c(R)))
                return (1-p)*mp.log1p(c(x)/d)+p*mp.log(c(x)/d)
            C=d*(h(b)-h(b+l)-h(v)+h(v+l))
            J=d*mp.log((d+c(2*b))*(d+c(2*R-2*b))/(d+c(R))**2)
            assert C/J>old
            old=C/J
            print(b,v,l,"1e%d"%j,*[mp.nstr(q,12) for q in (J,C)])
        assert C>J and abs(C/(k*mp.log(d))-1)<.05

def holder():
    n=0
    for R in (32,64,96):
        w=3
        for d in range(w+1,R//2+1):
            th=F(d-w,R//2-w)
            for k in range(1,5):
                m=math.ceil(k/th)
                # Sum over four time characters, integer products with exact spectral factors.
                weights=[(F(1,23),F(4,5),F(3,5),0),
                         (F(1,5),F(2,3),F(9,10),2),
                         (F(2,7),F(9,10),F(5,7),4),
                         (F(1,9),F(3,4),F(4,5),2)]
                def moment(j,d):
                    return sum(c*x**(d-2)*y**(R-d-2)*a**j for c,x,y,a in weights)
                assert moment(k,d)**m<=moment(m,R//2)**k
                n+=1
    print("Exact variable moment order checks",n)

def cert():
    # Upper bounds using pi^2>9, 16sqrt2<23, (1-exp(-x))^-1 <=1+1/x.
    # exp(-x) <= 2^-floor(x) for x>=0. For the positive exponential use e<3.
    for B,L in ((14,12),(16,12),(128,2**30)):
        h=F(1,16)
        m=2*L**3+1
        K=(4*B+160)*16
        degree=(1+4*B)*(4*B+256)
        term1=46*B*F(1,2)**144
        term2=4*F(1,2)**160
        ep=128*(2+4*B)**4*F(1,2)**(4*B+256)
        term3=(2*K+1)*h*(1+3**(4*B+160))*ep**2
        total=8*m*(term1+term2+term3)
        assert total<F(1,10**9)
        print("B L steps degree total error less than",B,L,2*K+1,degree,
              "2^(-%d)"%int(-math.log2(float(total))))

if __name__=="__main__":
    holder()
    matrices()
    reversal()
    red()
    cert()
    print("PASS")
