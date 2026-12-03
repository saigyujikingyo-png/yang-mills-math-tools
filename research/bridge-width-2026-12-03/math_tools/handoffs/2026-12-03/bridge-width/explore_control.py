import math
from itertools import product
import numpy as np
from scipy.special import ndtr, ive

mass=np.array([.2,.5,.3])
score=np.array([-1.5,.1,2.])
old=0.
for k in range(1,9):
    pair=np.zeros((3,3))
    for sample in product(range(3),repeat=k):
        idx=sorted(sample)
        prob=np.prod(mass[idx])/k
        for i,j in zip(idx,idx[::-1]): pair[i,j]+=prob
    assert np.max(abs(pair-pair.T))<1e-12
    assert np.max(abs(pair.sum(1)-mass))<1e-12
    if k==2: assert np.max(abs(pair-np.outer(mass,mass)))<1e-12
    now=np.sum(pair*np.exp((score[None,:]-score[:,None])/2))
    assert now>=old-1e-12
    print('pool, affinity numerator',k,now)
    old=now
    if k%2==0:
        cross=2*sum(i*(k+2-i) for i in range(1,k//2+1))/(k*(k+1)*(k+2))
        assert abs(12*cross-3+(k-2)/(k+1))<1e-12

V,p,b,B=1728,.95,1.,4.
beta=2.299188
theta=1-2*.03158*(1-.03158)
Delta=12*beta*V*ive(2,6*beta)/ive(1,6*beta)
eps=(p-theta)*(B-p)/(2*p*B)
print('threshold, endpoint bound, sufficient loss, N',theta,Delta,eps,math.ceil(Delta/(4*eps)))
def gauss(n,rho):
    v=V*b*b/n**2*(n+2*math.fsum((n-j)*rho**j for j in range(1,n)))
    if v==0: return v,1.,p
    r=math.log(B/p)
    cap=p*ndtr((r-v/2)/math.sqrt(v))+B*ndtr(-(r+v/2)/math.sqrt(v))
    A=math.exp(-v/8)
    assert 0<=p-cap+1e-14 and p-cap<=2*p*B/(B-p)*(1-A)+1e-14
    return v,A,cap
for n in (128,4096):
    for rho in (1,.95,0,-.95,-1):
        print(n,rho,gauss(n,rho))
assert gauss(128,-.95)[2]>theta>gauss(128,0)[2]

rng=np.random.default_rng(20261203)
def kernel(u):
    # Reversible independent uniform proposal with a positive refresh component.
    pi=u*u
    P=np.minimum(1,pi[None,:]/pi[:,None])/len(u)
    P+=np.diag(1-P.sum(1))
    P=.8*P+.2*pi[None,:]
    H=u[:,None]*P/u[None,:]
    assert np.max(abs(H-H.T))<1e-12
    return P,H
def check(N):
    size=11
    base=np.exp(rng.normal(size=size))
    S=rng.normal(size=size)
    S-=math.log((base@np.exp(S))/base.sum())+.06
    Z=lambda t:base@np.exp(t*S)
    u=lambda t:np.sqrt(base*np.exp(t*S)/Z(t))
    h=.5/N
    x=u(0.)
    a=x*x
    sq=a.copy()
    rows=[]
    C=[]
    prev=None
    for j in range(N):
        left,mid,right=u(j/N),u((j+.5)/N),u((j+1)/N)
        M,H=kernel(mid)
        K,J=kernel(right)
        joint=mid[:,None]**2*M
        plus=(S[:,None]+S[None,:])/2
        minus=(S[:,None]-S[None,:])/2
        c=left@H@right
        denom=math.sqrt((mid**2@np.exp(h*S))*(mid**2@np.exp(-h*S)))
        nu=joint*np.exp(-h*minus)
        assert 1/denom<=c+1e-12 and abs(c-nu.sum()/denom)<1e-12
        nu/=nu.sum()
        assert abs(1/c**2-(nu*np.exp(h*plus)).sum()*(nu*np.exp(-h*plus)).sum())<1e-12
        C.append(c)
        g=H@right-c*left
        assert abs(left@g)<1e-12
        if prev is not None:
            P=prev
            pg=P@g
            inv=np.linalg.solve(np.eye(size)-P@P+np.outer(left,left),pg)
            D=pg@inv
            finite=sum(np.linalg.norm(np.linalg.matrix_power(P,l)@g)**2 for l in (1,2))
            tail=np.linalg.norm(np.linalg.matrix_power(P,5)@g)
            rows.append((j,D,finite,tail))
        prev=J
        x=J@H@x
        e=np.exp(h*S)
        a=(((a*e)@M)*e)@K
        sq=(((sq*np.sqrt(e))@M)*np.sqrt(e))@K
    A=x@u(1.)
    R=np.prod(C)
    assert abs(a.sum()-Z(1.)/Z(0.))<1e-12
    assert abs(A-sq.sum()/math.sqrt(a.sum()))<1e-12
    D=Ds=T=0.
    for i,d,finite,tail in rows:
        rr=np.prod(C[i+1:])
        D+=rr**2*d
        Ds+=rr**2*finite
        T+=rr*tail
    assert abs(A-R)<=math.sqrt(max(0,(1-A*A)*Ds))+T+1e-12
    assert (A-R)**2<=(1-A*A)*D+1e-12
    print('finite-state segments, A, R, D, D2, tail',N,A,R,D,Ds,T)
for N in (1,2,5,16,41): check(N)
