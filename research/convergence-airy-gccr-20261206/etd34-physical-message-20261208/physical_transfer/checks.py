#!/usr/bin/env python3
"""PT1--PT5 controls. Exact finite algebra and floating SU2 diagnostics separate.

No interacting four-dimensional Gibbs samples, no interval SU2 spectrum claim.
Run from any directory. JSON report is deterministic except environment versions.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, comb, exp
import json
import platform
import numpy as np
import scipy
import mpmath as mp
from scipy.special import ive
from scipy.stats import poisson

OUT={"status":"PASS","python":platform.python_version(),"numpy":np.__version__,
     "scipy":scipy.__version__,"mpmath":mp.__version__,"scope":"Exact finite algebra plus floating continuous SU2 controls; no full Wilson Gibbs or interval certification"}

def mm(A,B):
    return [[sum((A[i][k]*B[k][j] for k in range(len(B))),F(0))
             for j in range(len(B[0]))] for i in range(len(A))]
def tr(A): return [list(x) for x in zip(*A)]
def add(A,B): return [[a+b for a,b in zip(ar,br)] for ar,br in zip(A,B)]
def scale(A,c): return [[c*x for x in row] for row in A]
def sub(A,B): return add(A,scale(B,-1))
def eye(n): return [[F(int(i==j)) for j in range(n)] for i in range(n)]
def asnp(A): return np.array([[float(v) for v in row] for row in A])
def inertia(A):
    """Exact rational symmetric congruence with 1x1 or 2x2 pivots."""
    A=[row[:] for row in A]; pos=neg=zero=0
    while A:
        n=len(A); p=next((i for i in range(n) if A[i][i]),None)
        if p is not None:
            if p:
                A[0],A[p]=A[p],A[0]
                for row in A: row[0],row[p]=row[p],row[0]
            a=A[0][0]; pos+=int(a>0); neg+=int(a<0)
            A=[[A[i][j]-A[i][0]*A[0][j]/a for j in range(1,n)] for i in range(1,n)]
        else:
            edge=next(((i,j) for i in range(n) for j in range(i+1,n) if A[i][j]),None)
            if edge is None: zero+=n;break
            i,j=edge; ix=[i,j]+[k for k in range(n) if k not in (i,j)]
            A=[[A[i][j] for j in ix] for i in ix]; b=A[0][1]
            pos+=1;neg+=1
            A=[[A[i][j]-(A[i][0]*A[1][j]+A[i][1]*A[0][j])/b
                for j in range(2,n)] for i in range(2,n)]
    return [pos,neg,zero]

def moment(a):
    if any(v%2 for v in a): return F(0)
    h=[v//2 for v in a]; ans=F(1,factorial(sum(h)+1))
    for v in h: ans*=F(factorial(2*v),4**v*factorial(v))
    return ans

# PT5 exact S3 moments: norm relation for all low-degree even monomials.
n_moment=0
for h in product(range(5),repeat=4):
    if sum(h)>8: continue
    a=tuple(2*v for v in h)
    lhs=sum((moment(tuple(v+2*(i==j) for j,v in enumerate(a))) for i in range(4)),F(0))
    assert lhs==moment(a);n_moment+=1
assert moment((2,0,0,0))==F(1,4)
assert moment((4,0,0,0))==F(1,8)
assert moment((2,2,0,0))==F(1,24)
OUT["exact_s3_moment_recursions"]=n_moment

# PT2 guard: a compression is not in general ordered below its parent.
A=[[F(1),F(1,2)],[F(1,2),F(1)]]
PAP=[[F(1),F(0)],[F(0),F(0)]]
assert inertia(sub(A,PAP))==[1,1,0]
OUT["compression_loewner_counterexample"]={"difference_inertia":[1,1,0]}

# PT3 intertwiner admissibility and the bridged non-Abelian network control.
def inv_mult(ns):
    spins={0:1}
    for n in ns:
        nxt={}
        for k,m in spins.items():
            for r in range(abs(k-n),k+n+1,2): nxt[r]=nxt.get(r,0)+m
        spins=nxt
    return spins.get(0,0)
assert inv_mult([1])==0
assert inv_mult([1,1])==1
assert inv_mult([1,1,2])==1
assert inv_mult([1,1,4])==0
admissible=0
for ns in product(range(5),repeat=4):
    if inv_mult(ns):
        assert sum(ns)%2==0 and max(ns)<=sum(ns)-max(ns)
        admissible+=1
OUT["exact_vertex_admissibility_cases"]=admissible
OUT["bridge_control"]={"loop_highest_weights":1,"bridge_highest_weight":2,
                       "endpoint_invariant_multiplicity":inv_mult([1,1,2]),
                       "scalar_current_through_bridge":0}

def cn(beta,n): return float(ive(n+1,beta)/ive(1,beta))
def tail(beta,J):
    n=J+1;q,r=divmod(n,5)
    g=cn(beta,n)*(cn(beta,q)**(5-r)*cn(beta,q+1)**r)**2
    return min(cn(beta,1)**4,g)

# Test exact discrete balancing against exhaustive five-neighbor partitions.
balancing=0;max_ratio=0.
for beta in [.25,1.,4.,16.,64.]:
    cs=[cn(beta,n) for n in range(22)]
    for n in range(1,21):
        q,r=divmod(n,5); bound=cs[q]**(5-r)*cs[q+1]**r
        for ns in product(range(5),repeat=5):
            if sum(ns)!=n:continue
            v=np.prod([cs[j] for j in ns]);ratio=v/bound
            assert ratio<=1+5e-13
            max_ratio=max(max_ratio,float(ratio));balancing+=1
    for n in range(1,20):
        assert cs[n]**2>=cs[n-1]*cs[n+1]*(1-5e-13)
OUT["floating_gauss_balance"]={"cases":balancing,"max_ratio":max_ratio,
   "tail_examples":[{"beta":b,"J":j,"raw":cn(b,j+1),"physical_bound":tail(b,j)}
                    for b in [1.,8.,32.] for j in [0,2,5,10]]}

# PT1 exact finite Z2 physical graph. A cube, four side magnetic faces;
# all links and gauge invariance retained; one remaining center character.
verts=list(product(range(2),repeat=3)); vi={v:i for i,v in enumerate(verts)}
edges=[]
for v in verts:
    for d in range(3):
        if v[d]==0:
            w=list(v);w[d]=1;edges.append((vi[v],vi[tuple(w)]))
E=len(edges)
def boundary(mask):
    b=0
    for j,(u,v) in enumerate(edges):
        if mask>>j&1:b^=(1<<u)^(1<<v)
    return b
cycles=[x for x in range(1<<E) if boundary(x)==0]
assert len(cycles)==32 and min(x.bit_count() for x in cycles if x)==4
# A tree and chords, for exact uniform gauge orbit coordinates.
par=list(range(8))
def root(v):
    while par[v]!=v:v=par[v]
    return v
tree=[];chords=[]
for i,(u,v) in enumerate(edges):
    u0,v0=root(u),root(v)
    if u0!=v0:par[u0]=v0;tree.append(i)
    else:chords.append(i)
reps=[sum(((z>>j)&1)<<e for j,e in enumerate(chords)) for z in range(32)]
chars=[[F((-1)**((c&z).bit_count()%2)) for c in cycles] for z in reps]
assert mm(tr(chars),chars)==scale(eye(32),F(32))
faces=[]
for fixed in range(3):
    for val in range(2):
        mask=sum(1<<j for j,(u,v) in enumerate(edges)
                 if verts[u][fixed]==val and verts[v][fixed]==val)
        assert mask.bit_count()==4 and boundary(mask)==0;faces.append(mask)
magfaces=faces[:4]
B=[]
for z in reps:
    v=F(1)
    for f in magfaces:v*=1+F(1,4)*((-1)**((f&z).bit_count()%2))
    B.append(v)
GB=[[sum((chars[z][i]*B[z]*chars[z][j] for z in range(32)),F(0))/32
     for j in range(32)] for i in range(32)]
ks=[F(1,4)**c.bit_count() for c in cycles]
sqrtks=[F(1,2)**c.bit_count() for c in cycles]
H=[[sqrtks[i]*GB[i][j]*sqrtks[j] for j in range(32)] for i in range(32)]
low=[i for i,c in enumerate(cycles) if c.bit_count()<=4]
high=[i for i in range(32) if i not in low]
M=[[H[i][j] for j in low] for i in low]
C=[[H[i][j] for j in low] for i in high]
D=[[H[i][j] for j in high] for i in high]
tau=max(B)*max(ks[i] for i in high)
assert inertia(sub(scale(eye(len(high)),tau),D))[1]==0
Gamma=mm(tr(C),C)
x=F(1,20);L=M[0][0]
assert tau<x<L
Fplus=add(M,scale(Gamma,1/(x-tau)))
cert=inertia(sub(Fplus,scale(eye(len(low)),x)))
assert cert[0]==1 and cert[2]==0
# Verify the center action that preserves all four magnetic faces.
center=next(z for z in reps if z and all((z&f).bit_count()%2==0 for f in magfaces))
sign=[(-1)**((c&center).bit_count()%2) for c in cycles]
assert all(H[i][j]==0 for i in range(32) for j in range(32) if sign[i]!=sign[j])
sectors={sg:[i for i in range(32) if sign[i]==sg] for sg in [1,-1]}
evals=np.linalg.eigvalsh(asnp(H))[::-1]
assert evals[1]/evals[0]<float(x/L)
OUT["exact_z2_physical_schur_certificate"]={"graph":"cube with four retained side plaquette weights",
   "edges":E,"physical_dimension":32,"finite_low_dimension":len(low),"center_dimensions":{str(k):len(v) for k,v in sectors.items()},
   "tau":str(tau),"x":str(x),"neutral_rayleigh_lower":str(L),"inertia":cert,
   "certified_ratio_upper":str(x/L),"floating_actual_ratio":float(evals[1]/evals[0]),
   "scope":"finite Z2 algebra control, not SU2 physical lattice certificate"}

# PT1 magnetic cross ratio cancellation, finite Z2 full kernel and spectrum.
K=np.array([[sum(float(ks[i])*float(chars[a][i]*chars[b][i]) for i in range(32))
            for b in range(32)] for a in range(32)])
BN=np.array([float(v) for v in B]);T=np.sqrt(BN)[:,None]*K*np.sqrt(BN)[None,:]/32
assert np.max(np.abs(np.linalg.eigvalsh(T)-np.linalg.eigvalsh(asnp(H))))<3e-14
cross=0.; cancellation=0.
for a,b,c,d in product(range(4),repeat=4):
    cr=np.log(K[a,b])+np.log(K[c,d])-np.log(K[a,d])-np.log(K[c,b])
    tratio=np.log(T[a,b])+np.log(T[c,d])-np.log(T[a,d])-np.log(T[c,b])
    cancellation=max(cancellation,abs(cr-tratio));cross=max(cross,cr)
assert cancellation<3e-14
OUT["magnetic_cancellation"]={"checks":256,"max_error":cancellation,"sample_cross_ratio_log":cross}

# Exact polynomial character algebra on one SU2 plaquette loop.
def padd(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,v in enumerate(a):c[i]+=v
    for i,v in enumerate(b):c[i]+=v
    return c
def pmul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def pscale(a,s):return [s*x for x in a]
chi=[[F(1)],[F(0),F(2)]]
for n in range(1,60):chi.append(padd([F(0)]+pscale(chi[-1],2),pscale(chi[-2],-1)))
def pint(p): return sum((v*moment((i,0,0,0)) for i,v in enumerate(p)),F(0))
orth=0
for i in range(16):
    for j in range(16):assert pint(pmul(chi[i],chi[j]))==int(i==j);orth+=1
closure=0
for gamma in [F(1,2),F(1),F(3)]:
    for R in [0,1,2,4,8]:
        poly=[F(0)]*(R+1)
        for n in range(R+1):
            for r in range(n+1):poly[r]+=gamma**n*comb(n,r)/factorial(n)
        for j in range(6):
            for i in range(j+R+1,j+R+4):
                assert pint(pmul(pmul(chi[i],poly),chi[j]))==0;closure+=1
OUT["exact_su2_character_checks"]={"orthogonality":orth,"generated_mode_closure":closure}

def bg(beta,n):return float((n+1)*ive(n+1,beta)*2/beta*exp(beta))
def bmatrix(gamma,n):
    coeff=[bg(gamma,i) for i in range(2*n+1)]
    return np.array([[sum(coeff[r] for r in range(abs(i-j),i+j+1,2)) for j in range(n)] for i in range(n)])

# Original SU2 loop with all four electric links and exact magnetic plaquette.
# This is a one-plaquette graph control, not the target growing 3D slice.
su2=[]; residual_cases=0; worst_loewner=0.
for beta in [.5,1.,2.,4.,8.,16.]:
    nref=60; gamma=beta
    G=bmatrix(gamma,nref); k=np.array([cn(beta,n)**4 for n in range(nref)])
    sq=np.sqrt(k);Hn=sq[:,None]*G*sq[None,:]
    vals=np.linalg.eigvalsh(Hn)[::-1];ratio=vals[1]/vals[0]
    for J in [0,1,2,4,8,12]:
        n=J+1;M=Hn[:n,:n];C=Hn[n:,:n];D=Hn[n:,n:]
        t=cn(beta,J+1)**4;tau=exp(gamma)*t
        assert np.linalg.eigvalsh(D)[-1]<=tau*(1+1e-11)+1e-12
        G2=bmatrix(2*gamma,n)
        Gam=t*(sq[:n,None]* (G2-G[:n,:n]@G[:n,:n])*sq[None,:n])
        err=np.linalg.eigvalsh((Gam-C.T@C+(Gam-C.T@C).T)/2)[0]
        worst_loewner=min(worst_loewner,float(err/max(1.,np.linalg.norm(Gam))));assert err>=-3e-9*max(1.,np.linalg.norm(Gam))
        nu=np.linalg.eigvalsh(M)[::-1];L=nu[0]
        coarse=(nu[1] if len(nu)>1 else 0)+tau
        assert ratio<=coarse/L+1e-10
        x0=.5*(vals[0]+vals[1])
        if tau<x0:
            Fp=M+Gam/(x0-tau)
            if np.sum(np.linalg.eigvalsh(Fp)>x0)==1 and L>x0:
                assert ratio<=x0/L+1e-10
                residual_cases+=1
    # Positive tails must not be reported as zero after floating underflow.
    with mp.workdps(60):
        tail_mp=mp.exp(gamma)*(mp.besseli(nref+1,beta)/mp.besseli(1,beta))**4
        loss_mp=2/(mp.exp(8*mp.mpf(beta))+1)
        su2.append({"beta":beta,"reference_modes":nref,"floating_ratio":float(ratio),
                    "reference_omitted_operator_tail_upper_numeric":mp.nstr(tail_mp,12),
                    "projective_upper_formula":"tanh(4 beta)",
                    "one_minus_projective_upper_numeric":mp.nstr(loss_mp,12)})
OUT["floating_continuous_su2_loop"]={"cases":su2,"successful_schur_margins":residual_cases,
    "worst_relative_loewner_roundoff":worst_loewner,
    "scope":"ordinary floating calculations with displayed analytic tail, not interval enclosures"}

# PT5 paid polynomial allowance: the exact finite generated modes are compared
# with the full reference kernel, keeping the one-sided residual correction.
poly_cases=0;poly_worst=0.; envelope_worst=0.
for beta in [1,2,4]:
    nref=60; G=bmatrix(beta,nref)
    k=np.array([cn(beta,n)**4 for n in range(nref)]);sq=np.sqrt(k)
    Hn=sq[:,None]*G*sq[None,:]
    for R in [2,6,12,20]:
        poly=[F(0)]*(R+1)
        for n in range(R+1):
            for r in range(n+1):poly[r]+=F(beta)**n*comb(n,r)/factorial(n)
        cr=[exp(-beta)*float(pint(pmul(chi[n],poly))) for n in range(R+1)]
        GR=np.array([[sum(cr[r] for r in range(abs(i-j),min(i+j,R)+1,2))
                      for j in range(nref)] for i in range(nref)])
        HR=sq[:,None]*GR*sq[None,:]
        eps=float(poisson.sf(R,2*beta));bstar=exp(beta)
        for v in np.linspace(-1,1,101):
            br=exp(-beta)*sum(float(a)*v**n for n,a in enumerate(poly))
            bv=exp(beta*v)
            envelope_worst=max(envelope_worst,max(br-bv,(1-eps)*bv-br)/max(1.,bv))
        for J in [1,3,7]:
            n=J+1;tp=cn(beta,J+1)**4;kp=np.diag(k[:n])
            M=Hn[:n,:n];MR=HR[:n,:n];C=Hn[n:,:n];CR=HR[n:,:n]
            # Closure is exact before conversion to float, by the proved degree
            # and the separate Fraction-based character tests above.
            assert np.count_nonzero(CR[max(0,J+R+1-n):,:])==0
            theta=.5
            allowance=(1+1/theta)*tp*eps**2*bstar**2*kp
            GammaR=(1+theta)*(CR.T@CR)+allowance
            tests=[MR+eps*bstar*kp-M,
                   tp*eps**2*bstar**2*kp-(C-CR).T@(C-CR),
                   GammaR-C.T@C]
            for delta in tests:
                err=float(np.linalg.eigvalsh((delta+delta.T)/2)[0])
                rel=err/max(1.,np.linalg.norm(M),np.linalg.norm(GammaR))
                poly_worst=min(poly_worst,rel)
                assert rel>=-3e-12
            poly_cases+=1
assert envelope_worst<3e-12
OUT["floating_su2_polynomial_allowance"]={"matrix_cases":poly_cases,
    "pointwise_envelope_checks":3*4*101,"worst_relative_loewner_roundoff":poly_worst,
    "worst_relative_pointwise_envelope_excess":envelope_worst,
    "scope":"one SU2 plaquette-loop diagnostic; all generated polynomial modes retained; no target-lattice interval certificate"}

print(json.dumps(OUT,indent=2,sort_keys=True))
