"""ETD37 checks: exact finite bridge and adaptive filtering; actual quaternion incidence.
Synthetic kernels and fixed fields, not Wilson Gibbs samples or physical spectra.
"""
from fractions import Fraction as F
from itertools import product
from random import Random
import json, math
import numpy as np
rng=Random(3719); nrng=np.random.default_rng(3719)

def mm(A,B): return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def eye(n): return [[F(i==j) for j in range(n)] for i in range(n)]
def powm(A,n):
    B=eye(len(A))
    for _ in range(n): B=mm(B,A)
    return B

def tilt_checks():
    cases=entry=0; maxratio=0.
    for it in range(40):
        d=[[0]*3 for _ in range(3)]
        for i in range(3):
            for j in range(i,3):d[i][j]=d[j][i]=rng.randrange(0,5)
        A=[[F(1,2)**(2*d[i][j]) for j in range(3)] for i in range(3)]
        Ahalf=[[F(1,2)**d[i][j] for j in range(3)] for i in range(3)]
        N=5
        for left,L,D in [(0,2,4),(1,3,5),(2,3,7),(1,1,2)]:
            B=[[F(0) for j in range(3)] for i in range(3)]
            for h in product(range(3),repeat=N+1):
                if sum(d[h[t]][h[t+1]] for t in range(left,left+L))>=D:
                    B[h[0]][h[-1]]+=math.prod(A[h[t]][h[t+1]] for t in range(N))
            Z=mm(mm(powm(A,left),powm(Ahalf,L)),powm(A,N-left-L))
            assert all(B[i][j] <= F(1,2)**D*Z[i][j] for i,j in product(range(3),repeat=2))
            # Floating norm diagnostic, not exact spectral certificate
            f=lambda x:np.array(x,dtype=float)
            lam=np.linalg.norm(f(A),2);la=np.linalg.norm(f(Ahalf),2)
            b=np.linalg.norm(f(B),2)/lam**N
            cap=2.**(-D)*(la/lam)**L
            assert b<=cap*(1+1e-12)
            maxratio=max(maxratio,b/cap); cases+=1;entry+=9
    return {'cases':cases,'exact_entrywise_checks':entry,'max_norm_to_bound':maxratio}

def diag(v):return [[x if i==j else F(0) for j in range(len(v))] for i,x in enumerate(v)]
def norm(v): z=sum(v);return [x/z for x in v]
def chain(K,g,a,b):
    M=diag(g[a])
    for t in range(a,b):M=mm(mm(M,K[t]),diag(g[t+1]))
    return M

def cr(M):return max(M[i][j]*M[k][l]/(M[i][l]*M[k][j]) for i,j,k,l in product(range(2),repeat=4))
def rev(K,g):return [list(map(list,zip(*x))) for x in K[::-1]],g[::-1]
def full(K,g):
    A=chain(K,g,0,len(K));z=sum(map(sum,A));return z,[[x/z for x in row] for row in A]
def adaptive_z(K,g,L,cap):
    N=len(K);zh=sum(g[0]);short=long=0
    for t in range(1,N+1):
        s=max(0,t-1-L)
        M=chain(K,g,s,t-1)
        if s and cr(M)>cap:
            M=chain(K,g,0,t-1);long+=1
        else: short+=1
        p=norm([sum(col) for col in zip(*M)])
        zh*=sum(p[i]*K[t-1][i][j]*g[t][j] for i,j in product(range(2),repeat=2))
    return zh,short,long

def adaptive_checks():
    cases=short=long=good=bad=0; endpoints=0; sym=0
    # Measured rational cross-ratios act as a substitute for the proven analytic guard.
    c=F(1001,1000);N=10;L=3
    for k in range(120):
        K=[];g=[]
        for t in range(N):
            if k%3==0:K.append([[F(rng.randint(1,5)) for j in range(2)] for i in range(2)])
            elif k%3==1:K.append([[F(100),F(1)],[F(1),F(100)]])
            else:K.append([[F(rng.randint(10,12)) for j in range(2)] for i in range(2)])
        g=[[F(rng.randint(1,7)) for i in range(2)] for t in range(N+1)]
        z,J=full(K,g)
        zh,s,l=adaptive_z(K,g,L,c);short+=s;long+=l
        assert z/c**N<=zh<=z*c**N
        Kr,gr=rev(K,g);zr,s,l=adaptive_z(Kr,gr,L,c);short+=s;long+=l
        assert z/c**N<=zr<=z*c**N
        assert z*z/c**(2*N)<=zh*zr<=z*z*c**(2*N);sym+=1
        P=chain(K,g,0,L);R=chain(K,g,N-L,N)
        if cr(P)<=c and cr(R)<=c:
            # Actual endpoints conditional on H; compare to independent prefix/suffix marginals.
            a=norm([sum(row) for row in P]);b=norm([sum(col) for col in zip(*R)])
            assert cr(chain(K,g,0,N))<=c
            for i,j in product(range(2),repeat=2):
                assert a[i]*b[j]/c**3<=J[i][j]<=a[i]*b[j]*c**3
                endpoints+=1
            good+=1
        else:
            # Exact residual joint retained, rather than deleting bad lines.
            bad+=1
        cases+=1
    return {'cases':cases,'short_increments':short,'retained_long_increments':long,'good_endpoint_cases':good,'bad_endpoint_cases':bad,'exact_endpoint_checks':endpoints,'symmetric_weight_checks':sym}

def mul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate([(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def inv(a):return a*np.array([1.,-1,-1,-1])
def qexp(v):
    n=np.linalg.norm(v,axis=-1)
    return np.concatenate([np.cos(n)[...,None],np.sinc(n[...,None]/np.pi)*v],axis=-1)
def geometry_checks():
    ell=5;r=2;L=12;V=4**3;S=V//2
    coords=np.array(list(product(range(4),repeat=3))); vi={tuple(x):i for i,x in enumerate(coords)}
    def shift(i,d,z): x=coords[i].copy();x[d]=(x[d]+z)%4;return vi[tuple(x)]
    sh=np.array([[shift(i,d,1) for i in range(V)] for d in range(3)]);sm=np.array([[shift(i,d,-1) for i in range(V)] for d in range(3)])
    sel=np.flatnonzero((coords[:,0]+coords[:,1])%2==0);assert len(sel)==S
    sl=set(sel);facechecks=0
    for i in range(V):
        for d,e in [(0,1),(0,2),(1,2)]:
            edges=[(i,d),(sh[d,i],e),(sh[e,i],d),(i,e)]
            assert sum(e0==2 and j in sl for j,e0 in edges)<=1;facechecks+=1
    alpha=1/math.sqrt(5);rho=(math.sqrt(5)-1)/2
    G=lambda j:math.sqrt(5)*rho**abs(j)
    Gsum=1/(1-2*alpha);max_ratio=0.;cases=0;blockchecks=0;anglechecks=0
    for rep in range(90):
        scale=[.003,.03,.15,.8][rep%4]; beta=[8.,32.,128.][rep%3]; K=[.1,1.,10.,100.][(rep//3)%4]
        U=qexp(scale*nrng.normal(size=(L+1,3,V,3)));T=qexp(scale*nrng.normal(size=(L,V,3)))
        # transverse pins on simple nonwrapping x0/x1 skeleton; optional coherent/random cases
        U[:,0,(coords[:,1]==0)&(coords[:,0]<3)]=np.array([1.,0,0,0]);U[:,1,(coords[:,0]==0)&(coords[:,1]<3)]=np.array([1.,0,0,0])
        u=U[:,2,sel];staples=[]
        for d in [0,1]:
            staples.append(mul(mul(U[:,d,sel],U[:,2,sh[d,sel]]),inv(U[:,d,sh[2,sel]])))
            t=sm[d,sel]
            staples.append(mul(mul(inv(U[:,d,t]),U[:,2,t]),U[:,d,sh[2,t]]))
        M=np.sum(staples,axis=0);h=np.linalg.norm(M,axis=-1);m=M/4
        sp=sum(1-np.sum(u*v,axis=-1) for v in staples)
        O=lambda v:mul(mul(T[:,sel],v),inv(T[:,sh[2,sel]]))
        dt=1-np.sum(u[:-1]*O(u[1:]),axis=-1);al=np.sum((m[:-1]-O(m[1:]))**2,axis=-1)
        assert np.max(4-h-sp)<1e-11
        assert np.max(al-1.5*(sp[:-1]+sp[1:])-6*dt)<1e-11
        anglechecks+=al.size
        # full slab deficit (spatial endpoint half weights, all time faces)
        D=0.
        for d,e in [(0,1),(0,2),(1,2)]:
            p=mul(mul(mul(U[:,d],U[:,e,sh[d]]),inv(U[:,d,sh[e]])),inv(U[:,e]))
            defs=1-p[...,0];D+=defs[1:-1].sum()+.5*(defs[0].sum()+defs[-1].sum())
        for d in [0,1,2]:
            temp=mul(mul(T,U[1:,d]),inv(T[:,sh[d]]));D+=(1-np.sum(U[:-1,d]*temp,axis=-1)).sum()
        cnt=0;sumj=np.zeros_like(al)
        for b in range(L-ell+1):
            for jj in [b+r,b+r+1]:
                J=sum(G(jj-t)*( (al[t-1] if t-1>=b+1 else 0)+(al[t] if t<=b+ell-2 else 0)) for t in range(b+1,b+ell))
                if jj==b+r:J1=J
                else:J2=J
            fail=(np.min(h[b+1:b+ell],axis=0)<3)|(J1>K/beta)|(J2>K/beta)
            cnt+=np.count_nonzero(fail);blockchecks+=S
        budget=(ell-1+24*beta*Gsum/K)*D
        assert cnt<=budget+1e-8
        max_ratio=max(max_ratio,cnt/max(budget,1e-30));cases+=1
    return {'fixed_field_cases':cases,'exact_spatial_face_incidences':facechecks,'alignment_checks':anglechecks,'block_guard_checks':blockchecks,'max_bad_count_to_budget':max_ratio}

def rare():
    out=[]
    for p in [1e-2,1e-4,1e-6,1e-8]:
        pi=np.array([1-p,p]); P=(1-p)*np.eye(2)+p*np.ones((2,1))*pi
        S=np.sqrt(pi)[:,None]*P/np.sqrt(pi)[None,:]
        # tensor product with independent perfectly mixing private factors leaves slow mode intact
        J=np.ones((3,3))/3
        vals=np.linalg.eigvalsh(np.kron(S,J));q=vals[-2]
        assert abs(q-(1-p))<1e-14
        out.append({'p':p,'nonvacuum_ratio':float(q)})
    return out

if __name__=='__main__':
    print(json.dumps({'status':'PASS','tilt':tilt_checks(),'adaptive':adaptive_checks(),'geometry':geometry_checks(),'rare':rare()},indent=2))
