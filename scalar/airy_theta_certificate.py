"""Exact interval certificate for the isolated two-plaquette physical Wilson transfer.
Integer-rounded Poisson walks, positive Bessel series; no floating input to gates.
"""
from fractions import Fraction as F
from math import factorial
import numpy as np
from scipy.sparse import csr_matrix
from airy_theta_network import labels,dim,moves
Q=1<<30

def floor(x): return x.numerator//x.denominator
def ceil(x): return -floor(-x)

def exp_bounds(x,J=150):
    term=s=F(1)
    for k in range(1,J+1):term*=x/k;s+=term
    ratio=x/(J+1);assert ratio<1
    return s,s+term*ratio/(1-ratio)

def bessel_bounds(beta,d,J=90):
    term=s=(beta/2)**d/factorial(d)
    for k in range(1,J+1):term*=beta**2/(4*k*(d+k));s+=term
    ratio=beta**2/(4*(J+1)*(d+J+1));assert ratio<1
    return s,s+term*ratio/(1-ratio)

def k_bounds(beta,n):
    lo,hi=bessel_bounds(beta,n+1);denlo,denhi=bessel_bounds(beta,1)
    return lo/denhi,min(F(1),hi/denlo)

def poisson(beta,J):
    lo,hi=exp_bounds(2*beta);elo,ehi=1/hi,1/lo
    v=F(1);wl=[];wu=[]
    for k in range(J+1):
        wl.append(floor(Q*elo*v));wu.append(ceil(Q*ehi*v));v*=2*beta/(k+1)
    rat=2*beta/(J+2);assert rat<1
    tail=ceil(Q*ehi*v/(1-rat))
    return wl,wu,tail

def cert(beta,N,J):
    R=N+J//2
    a=labels(N);b=labels(R);idx={x:i for i,x in enumerate(b)};sel=np.array([idx[x] for x in a]);n=len(a);nr=len(b)
    ii=[];jj=[];ll=[];uu=[]
    for i,x in enumerate(b):
        for f in (0,1):
            for y,p in moves(x,f):
                if y in idx:
                    ii.append(i);jj.append(idx[y]);ll.append(floor(Q*p/2));uu.append(ceil(Q*p/2))
    L=csr_matrix((np.array(ll,dtype=np.int64),(ii,jj)),shape=(nr,nr))
    U=csr_matrix((np.array(uu,dtype=np.int64),(ii,jj)),shape=(nr,nr))
    # int64 products safe: row sums <= Q+8, entries <= Q
    assert U.sum(axis=1).max()<=Q+8 and Q*(Q+8)+Q < 2**63
    vl=np.zeros((nr,n),dtype=np.int64);vl[sel,np.arange(n)]=Q;vu=vl.copy()
    el=np.zeros((n,n),dtype=np.int64);eu=el.copy()
    wl,wu,tail=poisson(beta,J)
    for k in range(J+1):
        el+=wl[k]*vl[sel]//Q;eu+=(wu[k]*vu[sel]+Q-1)//Q
        if k<J:
            vl=(L@vl)//Q;vu=np.minimum(Q,(U@vu+Q-1)//Q)
    eu=np.minimum(Q,eu+tail)
    assert np.all(el<=eu)
    kb=[k_bounds(beta,k) for k in range(N+2)]
    kl=[];ku=[]
    for v,w,p in a:
        d0,d1,d2=v+w,v+p,w+p
        kl.append(floor(Q*kb[d0][0]*kb[d1][0]**3*kb[d2][0]**3))
        ku.append(ceil(Q*kb[d0][1]*kb[d1][1]**3*kb[d2][1]**3))
    kl=np.array(kl,dtype=np.int64);ku=np.array(ku,dtype=np.int64)
    # Floating point only proposes a trial vector; acceptance uses rational bounds.
    M=(el.astype(float)+eu)/(2*Q)*((kl.astype(float)+ku)/(2*Q))[None,:]
    x=np.ones(n)
    for _ in range(10):x=M@x;x/=x.max()
    x=[max(0,int(round(y*(1<<20)))) for y in x]
    d=[dim(v) for v in a];klo=list(map(int,kl));khi=list(map(int,ku))
    num=sum(d[i]*klo[i]*klo[j]*int(el[i,j])*x[i]*x[j] for i in range(n) for j in range(n))
    den=sum(d[i]*khi[i]*x[i]**2 for i in range(n));assert den>0
    lower=F(num,Q**2*den)
    sq=F(sum(khi[i]*khi[j]*int(eu[i,j])*int(eu[j,i]) for i in range(n) for j in range(n)),Q**4)
    # high shared spin forces a high outer spin by triangle; high outer spin is cubed
    r=(N+2)//2
    assert beta/(2*(r+2))<1
    u=kb[N+1][1];v=kb[r][1]
    tau=max(u**3,u*v**3)
    # spectral comparison with T=M K M and K-truncated T_N
    threshold=F(1,10);margin=threshold*lower-tau
    assert margin>0 and sq-lower**2<margin**2
    import math
    rho=(math.sqrt(max(0,float(sq-lower**2)))+float(tau))/float(lower)
    print(f'beta={float(beta):g}, N={N}, R={R}, J={J}, dims={n}/{nr}, lower={float(lower):.10g}, trace2={float(sq):.10g}, tail={float(tau):.3g}, rho_upper~{rho:.8f}, exact_gate rho<1/10 PASS',flush=True)
    return lower,sq,tau
if __name__=='__main__':
    for beta,N,J in [(F(1),4,22),(F('2.299188'),5,29),(F(4),7,38),(F(8),9,53)]:cert(beta,N,J)
