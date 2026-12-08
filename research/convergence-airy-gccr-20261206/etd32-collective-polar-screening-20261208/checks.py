import itertools, json, math, random
from fractions import Fraction as F
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq
rng=np.random.default_rng(321208)

def mul(a,b):
    a,b=np.asarray(a),np.asarray(b)
    return np.concatenate([(a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1))[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],axis=-1)
def inv(a):
    return np.asarray(a)*np.array([1,-1,-1,-1])
def prod(xs):
    v=np.array([1.,0,0,0])
    for x in xs:v=mul(v,x)
    return v

def unit(shape):
    z=rng.normal(size=(*shape,4));return z/np.linalg.norm(z,axis=-1,keepdims=True)
I=np.array([1.,0,0,0]);
L=(4,4,3,3); verts=list(itertools.product(*(range(n) for n in L))); Fv=list(itertools.product(range(L[0]),range(L[1]))); Bv=list(itertools.product(range(L[2]),range(L[3]))); M=len(Fv); A=len(Bv)
def step(v,d):
    w=list(v);w[d]=(w[d]+1)%L[d];return tuple(w)
def bstep(x,d):
    w=list(x);w[d-2]=(w[d-2]+1)%L[d];return tuple(w)
def tree_edge(y,d):
    # parent path increases y0 then y1
    return (d==0 and y[1]==0 and y[0]<L[0]-1) or (d==1 and y[1]<L[1]-1)
def qface(U,v,i,j):
    return prod([U[v,i],U[step(v,i),j],inv(U[step(v,j),i]),inv(U[v,j])])
maxerrs={k:0. for k in ['gauge','tree','change','polar','mixed','tree_independence','sign_invariance','full_action']}
counts={k:0 for k in ['plaquette_gauge','tree_links','coordinate','mixed','base_bound','action','sign_flip']}
max_base_ratio=0.;max_full_ratio=0.; max_cycle_ratio=0.
for rep in range(12):
    orig={(v,d):unit(()) for v in verts for d in range(4)}
    gauge={}
    for x in Bv:
        gauge[(0,0)+x]=I
        for y in Fv:
            if y==(0,0):continue
            d=1 if y[1]>0 else 0; yp=list(y);yp[d]-=1;yp=tuple(yp)
            gauge[y+x]=mul(gauge[yp+x],orig[yp+x,d])
    U={(v,d):prod([gauge[v],orig[v,d],inv(gauge[step(v,d)])]) for v in verts for d in range(4)}
    for v in verts:
        for i,j in itertools.combinations(range(4),2):
            err=abs(qface(orig,v,i,j)[0]-qface(U,v,i,j)[0]);maxerrs['gauge']=max(maxerrs['gauge'],err);counts['plaquette_gauge']+=1
        for d in (0,1):
            if tree_edge(v[:2],d):
                maxerrs['tree']=max(maxerrs['tree'],np.linalg.norm(U[v,d]-I));counts['tree_links']+=1
    R={}; C={}; S={}
    for x in Bv:
        for d in (2,3):
            base=U[(0,0)+x,d]; rel=np.array([mul(U[y+x,d],inv(base)) for y in Fv]); sm=rel.sum(axis=0);a=np.linalg.norm(sm);v=sm/a if a>0 else I
            C[x,d]=mul(v,base);S[x,d]=M-a; rel=mul(rel,inv(v))
            maxerrs['polar']=max(maxerrs['polar'],np.linalg.norm(rel.sum(axis=0)-a*I))
            for y,z in zip(Fv,rel):
                R[y,x,d]=z;maxerrs['change']=max(maxerrs['change'],np.linalg.norm(mul(z,C[x,d])-U[y+x,d]));counts['coordinate']+=1
    Ebase=0.;Ecycle=0.; refbase=[0.,0.];actualbase=[0.,0.];refmixed=0.;actualmixed=0.
    Uflip=U.copy(); flip={(x,d):int(rng.integers(2)) for x in Bv for d in (2,3)}
    for y in Fv:
        for x in Bv:
            for d in (2,3):Uflip[y+x,d]=(-1)**flip[x,d]*U[y+x,d]
    for x in Bv:
        a=prod([C[x,2],C[bstep(x,2),3],inv(C[bstep(x,3),2]),inv(C[x,3])])[0]
        b=sum(qface(U,y+x,2,3)[0] for y in Fv)
        err=abs(b-M*a);bound=4*(S[x,2]+S[bstep(x,2),3]+S[bstep(x,3),2]+S[x,3]);assert err<=bound+1e-10;max_base_ratio=max(max_base_ratio,err/max(bound,1e-100));counts['base_bound']+=1;Ebase+=bound
        for m in (0,1):
            sign=(-1)**(m*(x==(L[2]-1,L[3]-1)))
            refbase[m]+=M*sign*a;actualbase[m]+=sign*b
    for y in Fv:
        for x in Bv:
            for d in (0,1):
                z=step(y+x,d)[:2]
                for e in (2,3):
                    xp=bstep(x,e);X=prod([inv(R[y,x,e]),U[y+x,d],R[z,x,e]]);D=inv(U[y+xp,d]);v=C[x,e]
                    # Static t01 irrelevant; include arbitrary coordinate mixed twist t02.
                    sig=-1 if (d,e)==(0,2) and y[0]==L[0]-1 and x[0]==L[2]-1 else 1
                    true=sig*qface(U,y+x,d,e)[0];pred=sig*prod([X,v,D,inv(v)])[0]
                    maxerrs['mixed']=max(maxerrs['mixed'],abs(true-pred));counts['mixed']+=1
                    if tree_edge(y,d):
                        const=sig*X[0];maxerrs['tree_independence']=max(maxerrs['tree_independence'],abs(true-const));assert abs(true-const)<1e-12
                    else:
                        const=sig*X[0]*D[0];bound=np.linalg.norm(X[1:])*np.linalg.norm(D[1:]);assert abs(true-const)<=bound+1e-12;Ecycle+=bound;max_cycle_ratio=max(max_cycle_ratio,abs(true-const)/max(bound,1e-100))
                    refmixed+=const;actualmixed+=true
                    maxerrs['sign_invariance']=max(maxerrs['sign_invariance'],abs(true-sig*qface(Uflip,y+x,d,e)[0]));counts['sign_flip']+=1
    assert abs(Ebase-8*sum(S.values()))<1e-8
    for m in (0,1):
        err=abs(actualbase[m]+actualmixed-refbase[m]-refmixed);bound=Ebase+Ecycle;assert err<=bound+1e-10;max_full_ratio=max(max_full_ratio,err/bound);counts['action']+=1
    for k in maxerrs:assert maxerrs[k]<1e-10,(k,maxerrs[k])

# Exact rational plaquette parity enumeration, 2x2 periodic positive links.
rg=random.Random(321208)
B=list(itertools.product(range(2),repeat=2));edges=[(x,d) for x in B for d in range(2)];idx={e:i for i,e in enumerate(edges)}
def ss(x,d):
    z=list(x);z[d]^=1;return tuple(z)
faces=[sum(1<<idx[e] for e in [(x,0),(ss(x,0),1),(ss(x,1),0),(x,1)]) for x in B]
parity_checks=0
for rep in range(120):
    wplus=[F(rg.randint(1,20),rg.randint(1,20)) for x in B];wminus=[F(rg.randint(1,20),rg.randint(1,20)) for x in B]
    Z=[]
    for m in (0,1):
        zz=F(0)
        for x in range(1<<len(edges)):
            a=F(1)
            for j,mask in enumerate(faces):
                bit=((x&mask).bit_count()%2)^(m if j==0 else 0);a*=wminus[j] if bit else wplus[j]
            zz+=a
        Z.append(zz/(1<<len(edges)))
    bv=math.prod((a-b)/(a+b) for a,b in zip(wplus,wminus))
    assert (Z[0]-Z[1])/(Z[0]+Z[1])==bv
    parity_checks+=2*(1<<len(edges))

# Torus reference: log-domain all-sign-positive character sums.
def torus(beta, A, M, group, nmax=256):
    k=beta*group; G=M//group
    d=np.arange(1,nmax+1);rat=ive(d,k)/ive(1,k);logc=np.full_like(rat,-np.inf);np.log(rat,out=logc,where=rat>0);a=np.exp(A*logc)
    so=sum(a[::2]);se=sum(a[1::2]);q=rat[1];x=np.exp(A*np.log(q)); b=se/so
    total=np.tanh(G*np.arctanh(b)) if b<1 else 1.
    if x<1:
        assert x*(1-x*x)-1e-12<=b<=min(1.,x/(1-x*x))+1e-12
    return dict(group=group,G=G,kappa=k,q_power=float(x),single_bias=float(b),pooled_bias=float(total),tail_last=float(a[-1]),Gq=float(G*x))
rows=[torus(64,4096,4096,g) for g in [1,2,4,8,16,32,64,128,256,512,1024,2048,4096]]
for g in [1,2,4,8,16,32,64,128,256,512,1024,2048,4096]:
    a=torus(64,4096,4096,g,128);b=torus(64,4096,4096,g,256);assert abs(a['single_bias']-b['single_bias'])<1e-13
# Check combinatorial majority threshold exactly for discrete deficit values.
majority_cases=0
for g in range(1,8):
    for xs in itertools.product([F(0),F(1,4),F(1,2),F(1),F(2)],repeat=g):
        D=sum(xs);n=sum(z>=F(1,2) for z in xs);n2=sum(z>=F(1,4) for z in xs)
        if D>=g:assert n>=math.ceil(g/3)
        if D>=F(g,2):assert n2>=math.ceil(g/7)
        majority_cases+=1
# Fourier-zero Gaussian split: exact integer fields for periodic two-layer+base lattice.
# Use unnormalized sums and verify quadratic identity with rational means.
gauss_checks=0
for rep in range(200):
    n=4; vals={(y,x,d):F(rg.randint(-7,7)) for y in B for x in B for d in range(2)}
    mean={(x,d):sum(vals[y,x,d] for y in B)/n for x in B for d in range(2)}
    curl=lambda V,x:V[x,0]+V[ss(x,0),1]-V[ss(x,1),0]-V[x,1]
    lhs=F(0);rhs=n*sum(curl(mean,x)**2 for x in B)
    for y in B:
        v={(x,d):vals[y,x,d] for x in B for d in range(2)};r={e:v[e]-mean[e] for e in v}
        lhs+=sum(curl(v,x)**2 for x in B);rhs+=sum(curl(r,x)**2 for x in B)
    assert lhs==rhs;gauss_checks+=1
print(json.dumps(dict(status='PASS',counts=counts,max_errors=maxerrs,max_base_ratio=max_base_ratio,max_full_ratio=max_full_ratio,max_cycle_ratio=max_cycle_ratio,exact_parity_path_states=parity_checks,majority_cases=majority_cases,gaussian_split_cases=gauss_checks,reference_rows=rows),indent=2))
