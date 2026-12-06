"""NEON III controls: exact CG and GF(2), floating neutral free and one-site spectrum.
Run without -O. The finite magnetic cutoff is NOT the full exponential compression.
No proof or estimate of the four-dimensional physical gap is encoded here.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import math
import random
import numpy as np
import sympy as sp
from sympy.physics.wigner import clebsch_gordan,wigner_3j,wigner_6j,wigner_9j
from scipy.linalg import eigh,eigvalsh
from scipy.special import ive
from threadpoolctl import threadpool_limits

def free_neutral(rho,N):
    ks=np.stack(np.meshgrid(*[np.arange(-N,N+1)]*3,indexing='ij'),-1)
    E=[];O=[]
    for shift in ((0,.5,.5),(0,0,.5),(0,.5,0)):
        x=np.exp(-2*np.pi*rho*np.linalg.norm(ks+np.array(shift),axis=-1))
        z=-2*np.sum(np.log1p(-x)); c=-2*np.sum(np.log1p(x))
        E.append(math.exp(c)*(1+math.expm1(z-c)/2))
        O.append(math.exp(c)*math.expm1(z-c)/2)
    return math.prod(E)+math.prod(O)
def free_check():
    for rho in [.5,1,1.5,2,2.5,3]:
        p=[2*math.log(free_neutral(rho,N))-math.log(free_neutral(2*rho,N)) for N in (10,12)]
        print('free psi',rho,p[1],'refinement',abs(p[1]-p[0]))
    p=2*math.log(free_neutral(2,12))-math.log(free_neutral(4,12))
    print('single step illustrative p budget',-.5*math.expm1(-(1/4097-p)/2))

def rank_bits(rows):
    piv={}
    for a in rows:
        while a:
            p=a.bit_length()-1
            if p not in piv:piv[p]=a;break
            a^=piv[p]
    return len(piv)
def center_check():
    rng=random.Random(231);checks=forced=free=0
    for _ in range(256):
        n=3;p=5
        D=[rng.randrange(1<<n) for i in range(p)]
        t=[rng.randrange(2) for i in range(p)]
        z=[rng.randrange(2) for i in range(p)]
        v=[F(rng.randrange(5),rng.randrange(1,6)) for i in range(p)]
        direct=[F(0),F(0)]
        for m in range(2):
            for x in range(1<<n):
                w=F(1)
                for i in range(p):
                    if (D[i]&x).bit_count()%2==z[i]^m*t[i]:w*=1+v[i]
                direct[m]+=w/(1<<n)
        aug=[F(0),F(0)];bias=F(0)
        for mask in range(1<<p):
            B=[i for i in range(p) if mask>>i&1]
            d=[D[i] for i in B];tt=[D[i]|(t[i]<<n) for i in B]
            rd=rank_bits(d);rt=rank_bits(tt)
            ok=[rank_bits([D[i]|((z[i]^m*t[i])<<n) for i in B])==rd for m in range(2)]
            common=math.prod(v[i] for i in B)*F(1,1<<rd)
            for m in range(2):
                if ok[m]:aug[m]+=common
            ext_ok=rank_bits([tt[j]|(z[i]<<(n+1)) for j,i in enumerate(B)])==rt
            assert ext_ok==any(ok)
            if ext_ok:
                w=math.prod(v[i] for i in B)*F(1,1<<rt)
                assert w==common*F(sum(ok),2)
                if rt==rd:assert all(ok);free+=1
                else:
                    assert sum(ok)==1;forced+=1;bias+=w*(1 if ok[0] else -1)
            checks+=1
        assert aug==direct and bias==(direct[0]-direct[1])/2
    print('exact active subsets',checks,'compatible free',free,'forced',forced)
    N=(2,2,2,2);xs=list(product(*(range(n) for n in N)))
    edges={(x,mu):i for i,(x,mu) in enumerate(product(xs,range(4)))};E=len(edges)
    def plus(x,mu):
        y=list(x);y[mu]=(y[mu]+1)%N[mu];return tuple(y)
    rows=[];tw=[];pp=[]
    for x in xs:
        for i in range(4):
            for j in range(i+1,4):
                d=(1<<edges[x,i])^(1<<edges[plus(x,i),j])^(1<<edges[plus(x,j),i])^(1<<edges[x,j])
                seam=int(x[i]==N[i]-1 and x[j]==N[j]-1)
                if i==0:d|=seam<<(E+j-1)
                rows.append(d);tw.append(d|((seam and i==2 and j==3)<<(E+3)));pp.append((i,j))
    assert (rank_bits(rows),rank_bits(tw))==(48,49)
    assert (rank_bits([r for r,p in zip(rows,pp) if p!=(2,3)]),rank_bits([r for r,p in zip(tw,pp) if p!=(2,3)]))==(45,45)
    print('2^4 torus incidence passed: 48,49 and 45,45')

@lru_cache(None)
def cg(j1,j2,J,m1,m2,M):
    return clebsch_gordan(j1,j2,J,m1,m2,M) if m1+m2==M else sp.S(0)
def mvals(j):return [-j+i for i in range(int(2*j)+1)]
def phase(a):return sp.S.NegativeOne**a
@lru_cache(None)
def Tco(j,k,q):
    return [(m,n,sp.sqrt(2*j+1)*phase(j-n)*cg(j,j,k,m,-n,q)) for m,n in product(mvals(j),repeat=2) if m-n==q and cg(j,j,k,m,-n,q)!=0]
@lru_cache(None)
def mult_T(j,k,q,l,L,M,jp,kp,qp):
    if q+M!=qp:return sp.S(0)
    out=0
    cmap={(m,n):c for m,n,c in Tco(jp,kp,qp)}
    for a,b,c in Tco(j,k,q):
        for d,e,f in Tco(l,L,M):
            m=a+d;n=b+e
            if (m,n) in cmap:out+=c*f*cg(j,l,jp,a,d,m)*cg(j,l,jp,b,e,n)*cmap[m,n]/(2*jp+1)
    return sp.simplify(out)
@lru_cache(None)
def Rneon(j,k,jp,kp):
    return sp.sqrt(15*(2*j+1)*(2*jp+1)*(2*k+1)*(2*kp+1))*wigner_9j(1,1,2,j,j,k,jp,jp,kp)
def valid(a,ap):
    return abs(a[0]-1)<=ap[0]<=a[0]+1 and (ap[0]-a[0]).is_integer and abs(a[1]-2)<=ap[1]<=a[1]+2 and (a[1]-ap[1])%2==0
def cg_check():
    count=0
    for j0,jp0 in product(range(5),repeat=2):
        j=sp.Rational(j0,2);jp=sp.Rational(jp0,2)
        for k,kp in product(range(j0+1),range(jp0+1)):
            if not valid((j,k),(jp,kp)):continue
            r=Rneon(j,k,jp,kp)
            for q,M in product(range(-k,k+1),range(-2,3)):
                qp=q+M
                if abs(qp)>kp:continue
                c=cg(k,2,kp,q,M,qp)
                if c!=0:
                    assert sp.simplify(mult_T(j,k,q,sp.S(1),2,M,jp,kp,qp)-c*r/sp.sqrt(2*kp+1))==0
                    count+=1;break
    print('exact rank2 checks',count)
    rng=random.Random(20261206);states=[(sp.Rational(j,2),k) for j in range(5) for k in range(j+1)];seen=set()
    while len(seen)<32:
        a,b,c,ap,bp=rng.choices(states,k=5)
        if not valid(a,ap) or not valid(b,bp):continue
        if not(abs(a[1]-b[1])<=c[1]<=a[1]+b[1] and abs(ap[1]-bp[1])<=c[1]<=ap[1]+bp[1]):continue
        key=(a,b,c,ap,bp)
        if key in seen:continue
        j,k=a;h,l=b;jp,kp=ap;hp,lp=bp;q=c[1];s=0
        for x,y in product(range(-k,k+1),range(-l,l+1)):
            z=-x-y
            if abs(z)>q:continue
            o=wigner_3j(k,l,q,x,y,z)
            if not o:continue
            for M in range(-2,3):
                xp=x+M;yp=y-M
                if abs(xp)>kp or abs(yp)>lp:continue
                n=wigner_3j(kp,lp,q,xp,yp,z)
                if n:s+=o*n*phase(M)*mult_T(j,k,x,sp.S(1),2,M,jp,kp,xp)*mult_T(h,l,y,sp.S(1),2,-M,hp,lp,yp)
        yf=phase(k+lp+q)*Rneon(j,k,jp,kp)*Rneon(h,l,hp,lp)*wigner_6j(kp,lp,q,l,k,2)
        assert sp.simplify(s-yf)==0;seen.add(key)
    print('exact coupled Y checks',len(seen))

def make_blocks(N):
    labels=[(n,k) for n in range(N+1) for k in range(n+1)];blocks={}
    for a,b,c in product(labels,repeat=3):
        if abs(a[1]-b[1])<=c[1]<=a[1]+b[1] and c[0]%2==0:
            key=(a[0]%2,b[0]%2,a[1]%2,b[1]%2,c[1]%2);blocks.setdefault(key,[]).append((a,b,c))
    return blocks
@lru_cache(None)
def Xval(a,ap):
    n,k=a;nn,kp=ap
    if kp!=k or (nn-n)%2 or not abs(n-2)<=nn<=n+2:return 0.
    j=sp.Rational(n,2);jp=sp.Rational(nn,2)
    return float(phase(j+jp+k+1)*sp.sqrt((n+1)*(nn+1))*wigner_6j(jp,jp,k,j,j,1))
@lru_cache(None)
def Rval(a,ap):
    n,k=a;nn,kp=ap
    if (nn-n)%2 or not abs(n-2)<=nn<=n+2 or (k-kp)%2 or not abs(k-2)<=kp<=k+2:return 0.
    return float(Rneon(sp.Rational(n,2),k,sp.Rational(nn,2),kp))
@lru_cache(None)
def yval(a,b,q,ap,bp):
    r=Rval(a,ap)*Rval(b,bp)
    if not r or not abs(ap[1]-bp[1])<=q<=ap[1]+bp[1]:return 0.
    return r*((-1)**(a[1]+bp[1]+q))*float(wigner_6j(ap[1],bp[1],q,b[1],a[1],2))
def face_matrix(labels,N,face):
    idx={v:i for i,v in enumerate(labels)};W=np.eye(len(labels))*.25;i,j,k=face
    for col,s0 in enumerate(labels):
        a,b,c=[s0[t] for t in face]
        def add(ap,bp,v):
            s=list(s0);s[i]=ap;s[j]=bp;ix=idx.get(tuple(s))
            if ix is not None:W[ix,col]+=v
        xas=[(n,a[1]) for n in range(abs(a[0]-2),min(N,a[0]+2)+1,2) if a[1]<=n]
        xbs=[(n,b[1]) for n in range(abs(b[0]-2),min(N,b[0]+2)+1,2) if b[1]<=n]
        for ap in xas:add(ap,b,.25*Xval(a,ap))
        for bp in xbs:add(a,bp,.25*Xval(b,bp))
        for ap,bp in product(xas,xbs):add(ap,bp,-Xval(a,ap)*Xval(b,bp)/12)
        yas=[(n,l) for n in range(abs(a[0]-2),min(N,a[0]+2)+1,2) for l in range(abs(a[1]-2),min(n,a[1]+2)+1,2)]
        ybs=[(n,l) for n in range(abs(b[0]-2),min(N,b[0]+2)+1,2) for l in range(abs(b[1]-2),min(n,b[1]+2)+1,2)]
        for ap,bp in product(yas,ybs):add(ap,bp,yval(a,b,c[1],ap,bp)/6)
    return W
def build_all(N):
    data=[]
    for key,labels in make_blocks(N).items():
        ws=[face_matrix(labels,N,f) for f in [(0,1,2),(1,2,0),(2,0,1)]]
        for W in ws:
            assert np.max(abs(W-W.T))<1e-12
            assert max(abs(eigvalsh(W)))<=1+1e-10
        low=np.array([max(x[0] for x in lab)<=N-2 for lab in labels])
        if np.any(low):assert np.max(abs((ws[0]@ws[1]-ws[1]@ws[0])[:,low]))<1e-11
        if ((0,0),(0,0),(0,0)) in labels:
            v=labels.index(((0,0),(0,0),(0,0)))
            for W in ws:assert abs(W[v,v]-.25)<1e-14 and abs(W[:,v]@W[:,v]-1/3)<1e-14
        data.append((key,np.array([[x[0] for x in lab] for lab in labels]),ws))
    return data
def spec_rows(data,beta,shadow=False):
    out=[]
    for k1,k3 in product(range(2),repeat=2):
        vals=[[],[]]
        for key,ns,ws in data:
            W=ws[0]+(-1)**k3*ws[1]+(-1)**k1*ws[2]
            if shadow:
                original=W;W=np.abs(W);np.fill_diagonal(W,np.diag(original))
            e,v=eigh(W);e=np.exp(beta*(e-3));ke=np.sqrt(np.prod(ive(ns+1,beta)/ive(1,beta),axis=1))
            B=ke[:,None]*v*np.sqrt(e)[None,:];ev=eigvalsh(B@B.T);vals[key[1]].extend(np.maximum(ev,0))
        lmax=[max(v) for v in vals];z=[[sum(np.array(v)**n) for v in vals] for n in (2,4)]
        out.append((k1,k3,lmax[1]/lmax[0],*(v[1]/sum(v) for v in z),*map(sum,z)))
    return out
def spectrum_check():
    with threadpool_limits(limits=1):
        a=build_all(2);b=build_all(4)
        print('basis counts',sum(len(d[1]) for d in a),sum(len(d[1]) for d in b))
        for beta in [1,2.3,4,8,16]:
            r2=spec_rows(a,beta);r4=spec_rows(b,beta);sh=spec_rows(b,beta,True)
            print('beta',beta)
            for r,s,t in zip(r4,r2,sh):print(r[:2], 'true j1',s[2],'true j2',r[2],'shadow j2',t[2],'p2',r[3],'p4',r[4])
            print('aggregate p2',sum(r[3]*r[5] for r in r4)/sum(r[5] for r in r4),'p4',sum(r[4]*r[6] for r in r4)/sum(r[6] for r in r4))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('run without -O')
    free_check();center_check();cg_check();spectrum_check()
