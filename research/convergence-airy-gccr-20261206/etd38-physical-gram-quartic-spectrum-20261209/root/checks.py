#!/usr/bin/env python3
"""GI1--GI5 finite exact/algebraic and floating diagnostics; no Wilson Gibbs run."""
from __future__ import annotations
from fractions import Fraction as F
from itertools import product
import json, math, pathlib, sys
import numpy as np
from scipy.linalg import eigh, expm

ROOT = pathlib.Path(__file__).resolve().parent
rng = np.random.default_rng(20261209)
report = {"scope":"Exact finite algebra/incidence plus deterministic floating diagnostics; not interval verification, full Wilson sampling or a physical spectral proof", "checks":{}}

def advance(x, mu, n):
    y=list(x);y[mu]=(y[mu]+1)%n[mu];return tuple(y)

def face_links(x,mu,nu,n):
    return [(x,mu),(advance(x,mu,n),nu),(advance(x,nu,n),mu),(x,nu)]

geom=[]
for n,q in [((4,8,4,4),4),((8,12,4,8),6),((4,16,8,4),8)]:
    private=[]; own=[]
    for j in range(q//2):
        x=(0,4*j,0,0)
        for nu in [1,3]:
            e=(advance(x,nu,n),0);private.append(e)
            own.append(set(face_links(x,0,nu,n)))
    ps=set(private); hits={e:0 for e in ps}; faces=0
    for x in product(*(range(a) for a in n)):
        for mu in range(4):
            for nu in range(mu+1,4):
                z=ps.intersection(face_links(x,mu,nu,n))
                assert len(z)<=1
                for e in z:hits[e]+=1
                faces+=1
    assert all(z==6 for z in hits.values())
    assert all(f.intersection(ps)=={e} for f,e in zip(own,private))
    assert all(e[1]==0 for e in ps) # all direction-1 stems avoid P
    geom.append({"periods":n,"holonomies":q,"original_faces":faces,"six_faces_per_private":True})
report["checks"]["original_geometry"]=geom

def eye_f(n):return [[F(int(i==j)) for j in range(n)]for i in range(n)]
def mul(a,b):return [[sum(a[i][k]*b[k][j] for k in range(len(b)))for j in range(len(b[0]))]for i in range(len(a))]
def trans(a):return list(map(list,zip(*a)))
def rational_quat(t):
    d=1+sum(x*x for x in t)
    return [F(1-sum(x*x for x in t),d)]+[F(2*x,d)for x in t]
def rotation(q):
    w,x,y,z=q
    return [[1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],
            [2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],
            [2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)]]

for case in range(96):
    q=rational_quat([int(x)for x in rng.integers(-12,13,3)])
    R=rotation(q); I=eye_f(3)
    B=[[I[i][j]-R[i][j] for j in range(3)]for i in range(3)]
    H=mul(trans(B),B);a=q[1:];s=sum(x*x for x in a)
    assert H==[[4*(s*I[i][j]-a[i]*a[j])for j in range(3)]for i in range(3)]
    assert mul(trans(R),R)==I
report["checks"]["rational_gram_identity"]={"cases":96,"status":"EXACT-FINITE"}

max_err=0.0
for q in [2,3,4,6,8]:
    for case in range(240):
        u=rng.normal(size=(q,4));u/=np.linalg.norm(u,axis=1)[:,None]
        if case%3==0:
            u[:,2:]*=1e-3;u/=np.linalg.norm(u,axis=1)[:,None]
        if case%7==0:
            u[:,1:]*=1e-3;u/=np.linalg.norm(u,axis=1)[:,None]
        a=u[:,1:];r2=np.sum(a*a,axis=1)
        H=4*(r2.sum()*np.eye(3)-a.T@a)
        lam=float(eigh(H,eigvals_only=True)[0]);j=int(np.argmax(r2));nj=a[j]/math.sqrt(r2[j])
        proj=np.sum(np.cross(a,nj)**2,axis=1)
        err=float(proj.max()-lam);max_err=max(max_err,err)
        assert err<=2e-12
report["checks"]["largest_vector_axis"]={"cases":1200,"largest_positive_residual":max_err,"status":"FLOATING-DETERMINISTIC"}

# Exact guard: entrywise domination is not Loewner domination.
A=[[F(5),F(1)],[F(1),F(5)]]; A2=mul(A,A); AP=mul(mul(A,[[F(0),F(0)],[F(0),F(1)]]),A)
C=max(AP[i][j]/A2[i][j]for i in range(2)for j in range(2))
dif=[[C*A2[i][j]-AP[i][j]for j in range(2)]for i in range(2)]
det=dif[0][0]*dif[1][1]-dif[0][1]*dif[1][0]
assert C==F(25,26) and det==F(-3600,169)
report["checks"]["pointwise_not_form_order"]={"C":str(C),"difference_determinant":str(det),"status":"EXACT-FINITE"}

worst=0.
for case in range(90):
    X=rng.uniform(.03,1,(7,7));A=X@X.T
    phi=np.exp(rng.uniform(-3,3,7));APA=(A*phi[None,:])@A
    A2=A@A;C=float(np.max(APA/A2))
    val,U=eigh(A);lam=val[-1]
    assert eigh(APA,eigvals_only=True)[-1]<=C*lam**2*(1+1e-12)
    theta=float(rng.uniform(.005,.4));P=U[:,val>=theta*lam]
    test=eigh(P.T@(phi[:,None]*P),eigvals_only=True)[-1]
    worst=max(worst,test/(C/theta**2));assert test<=C/theta**2*(1+1e-12)
report["checks"]["spectral_source_domination"]={"cases":90,"max_fraction_of_bound":worst,"status":"FLOATING-FINITE-MATRIX"}

def connection_laplacian(n, links, cut=None):
    coords=list(product(*(range(s)for s in n)));index={x:i for i,x in enumerate(coords)}
    V=len(coords);L=np.zeros((3*V,3*V));D=np.zeros((V,V))
    for x in coords:
        for mu in range(3):
            y=list(x);y[mu]+=1
            if y[mu]>=n[mu]:continue
            y=tuple(y)
            if cut and cut(x)!=cut(y):continue
            i=index[x];j=index[y];R=links[(x,mu)]
            L[3*i:3*i+3,3*i:3*i+3]+=np.eye(3);L[3*j:3*j+3,3*j:3*j+3]+=np.eye(3)
            L[3*i:3*i+3,3*j:3*j+3]-=R;L[3*j:3*j+3,3*i:3*i+3]-=R.T
            D[i,i]+=1;D[j,j]+=1;D[i,j]-=1;D[j,i]-=1
    return L,D

n=(4,4,4);links={}
for x in product(*(range(s)for s in n)):
    for mu in range(3):
        u=rng.normal(size=4);u/=np.linalg.norm(u)
        links[(x,mu)]=np.array(rotation(u),dtype=float)
L,D=connection_laplacian(n,links)
LN,_=connection_laplacian(n,links,lambda x:x[0]//2)
assert eigh(L-LN,eigvals_only=True)[0]>=-2e-12
assert eigh(LN,eigvals_only=True)[0]>0
Li=np.linalg.inv(L);LNi=np.linalg.inv(LN)
assert eigh(LNi-Li,eigvals_only=True)[0]>=-5e-12
heats=[]
for t in [.001,.05,.4,2.,8.]:
    K=expm(-t*L);S=expm(-t*D);maxratio=0.
    for i in range(np.prod(n)):
        for j in range(np.prod(n)):
            if S[i,j]>1e-13:
                z=np.linalg.norm(K[3*i:3*i+3,3*j:3*j+3],2)/S[i,j]
                maxratio=max(maxratio,float(z));assert z<=1+1e-8
    assert np.trace(K)<=3*np.trace(S)+1e-10
    heats.append({"t":t,"max_block_domination_ratio":maxratio})
report["checks"]["vector_heat_and_neumann"]={"geometry":n,"cases":heats,"inverse_trace_ratio":float(np.trace(Li)/np.trace(LNi)),"status":"FLOATING-DETERMINISTIC"}

scalars=[]
for lengths in [(8,8,8),(12,16,20),(24,30,46),(52,60,80)]:
    assert max(lengths)<=2*min(lengths)
    for t in [.001,.1,1,5,20,100,1000,1e5]:
        h=1.
        for ell in lengths:
            k=np.arange(ell);h*=float(np.exp(-4*t*np.sin(np.pi*k/(2*ell))**2).sum()/ell)
        b=32/math.prod(lengths)+t**(-1.5)
        assert h<=b*(1+1e-12)
    scalars.append(lengths)
c2=3*4**(2/3)
Cstar=1+4*math.sqrt(2)+131104/6+1024*math.sqrt(2)*(320*math.sqrt(c2)*(160/3)**(5/3)*math.exp(-5/3)+24*(128/3)**(4/3)*math.exp(-4/3))
for beta in [0,.1,1,4,16,64,256,1024]:
    Cb=32*(1+6*beta);r=math.ceil(math.sqrt(Cb))
    good=1+4*math.sqrt(2)+131104/r
    bad=1024*math.sqrt(2)*r**3*(320*math.sqrt(c2)*r*r+24*r)*math.exp(-r**3/32) if r<200 else 0.
    assert good+bad<=Cstar
report["checks"]["scalar_heat_trace"]={"rectangles":scalars,"times_per_rectangle":8,"Cstar_conservative":Cstar,"status":"FLOATING-FORMULA"}

massless=[]
for n in [8,16,32,64]:
    one=4*np.sin(np.pi*np.arange(n)/n)**2
    ev=one[:,None,None]+one[None,:,None]+one[None,None,:]
    g=float((1/ev[ev>0]).sum()/n**3)
    massless.append({"period":n,"first_positive_eigenvalue":float(one[1]),"normalized_pseudoinverse_trace":g})
assert massless[-1]["first_positive_eigenvalue"]<.01
assert all(z["normalized_pseudoinverse_trace"]<.3 for z in massless)
report["checks"]["massless_gaussian_guard"]={"results":massless,"scope":"Scalar spatial Gaussian Fourier control; bounded trace while spectral bottom tends zero"}
report["status"]="PASS"
(ROOT/'checks.json').write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
