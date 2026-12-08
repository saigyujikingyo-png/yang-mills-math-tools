#!/usr/bin/env python3
"""ETD34 cycle physics checks: exact finite algebra and continuous diagnostics.
No interacting Wilson Gibbs sampling, interval enclosure, or formal proof.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json, math, random, time
import numpy as np
from scipy.special import ive, roots_chebyu, ndtr
from scipy.integrate import quad

OUT=Path(__file__).resolve().parent
rng=random.Random(34011208)
np_rng=np.random.default_rng(34011208)
res={"scope":"exact finite Fraction identities and floating continuous diagnostics; no Gibbs/Lean/interval", "seed":34011208}
t0=time.time(); count=0

def assert_(x):
    global count
    assert x
    count+=1

def mm(A,B):
    return [[sum((a*b for a,b in zip(row,col)),F(0)) for col in zip(*B)] for row in A]
def tr(A): return [list(x) for x in zip(*A)]
def power(A,k):
    R=[[F(i==j) for j in range(len(A))] for i in range(len(A))]
    for _ in range(k): R=mm(R,A)
    return R

def quadf(A,f,pi):
    return sum(pi[i]*f[i]*sum(A[i][j]*f[j] for j in range(len(f))) for i in range(len(f)))

exact_cases=0
max_improvement=1.
for trial in range(48):
    nx=2+trial%3; ny=2+(trial//3)%3
    J=[[F(rng.randint(1,17)) for _ in range(ny)] for _ in range(nx)]
    Z=sum(sum(x) for x in J); J=[[x/Z for x in row] for row in J]
    px=[sum(row) for row in J]; py=[sum(J[i][j] for i in range(nx)) for j in range(ny)]
    Q=[[J[i][j]/px[i] for j in range(ny)] for i in range(nx)]
    T=[[Q[i][j]*F(rng.randint(-9,9),10) for j in range(ny)] for i in range(nx)]
    Qa=[[J[i][j]/py[j] for i in range(nx)] for j in range(ny)]
    Ta=[[px[i]*T[i][j]/py[j] for i in range(nx)] for j in range(ny)]
    B=mm(Ta,T); D=mm(Qa,Q); C=[[abs(x) for x in row] for row in B]
    f=[F(rng.randint(-9,9),10) for _ in range(ny)]
    m=sum(p*x*x for p,x in zip(py,f)); b=quadf(B,f,py)
    assert_(b>=0)
    for k in range(1,7):
        Bk=power(B,k); Dk=power(D,k); Ck=power(C,k)
        u=[sum(abs(x) for x in row) for row in Bk]
        old=[sum(row) for row in Ck]
        hs=[1-x for x in u]
        signed_m=sum(py[i]*f[i]*f[i]*u[i] for i in range(ny))
        assert_(b**k<=m**(k-1)*signed_m)
        assert_(b<=m-sum(py[i]*hs[i]*f[i]*f[i] for i in range(ny))/k)
        for i in range(ny):
            # D and B in transition rather than density convention.
            Jk=sum(Bk[i][j]**2/Dk[i][j] for j in range(ny))
            Ak=sum(Ck[i][j]**2/Dk[i][j] for j in range(ny))
            kap=(Ak-Jk)/2
            assert_(F(0)<=u[i]<=old[i]<=1)
            assert_(u[i]**2<=Jk<=1)
            assert_(0<=kap<=F(1,2))
            assert_(hs[i]*(2-hs[i])>=2*kap)
            if 1-old[i]>0: max_improvement=max(max_improvement,float(hs[i]/(1-old[i])))
        exact_cases+=1
res['CP1']={'joint_models':48,'power_source_cases':exact_cases,'exact_fraction':True,'max_signed_loss_over_unsigned_loss_in_controls':max_improvement}

# Bessel / all-spin complete-tail diagnostics. Analytic tails remain nonzero.
def a_d(beta,d): return float(ive(d,beta)/ive(1,beta))
def S(z): return (1+z)/(1-z)**3-1

def density(beta,n,x,L=96):
    x=np.asarray(x); ans=np.ones_like(x); prev=np.ones_like(x); curr=2*x
    for d in range(2,L+1):
        if d>2: prev,curr=curr,2*x*curr-prev
        ans += d*a_d(beta,d)**n*curr
    return ans

bessel_cases=0; max_orth=0.; law_rows=[]
xs,ws=roots_chebyu(400); ws=ws*2/math.pi
for beta in [.5,1.,2.,4.,8.,16.,32.,64.,128.]:
    a2=a_d(beta,2)
    for d in range(2,65):
        assert_(a_d(beta,d)<=a2**(d-1)*(1+2e-12)+1e-290)
        bessel_cases+=1
    for n in [4,16,64]:
        a=a2**n
        if a>.2: continue
        f=density(beta,n,xs)
        chi=float(np.sum(ws*(f-1)**2)); exact=sum(d*d*a_d(beta,d)**(2*n) for d in range(2,97))
        max_orth=max(max_orth,abs(chi-exact))
        assert_(abs(chi-exact)<1e-11)
        assert_(chi<=S(a*a)+1e-12)
for beta,w,M in [(8,2,16),(16,4,256),(32,8,1024),(64,16,4096),(128,32,65536)]:
    r=a_d(beta,2)**(2*w); k=max(1,math.ceil(2*math.log(4*math.sqrt(M))/abs(math.log(r))))
    a=r**k; chi_bound=math.expm1(M*math.log1p(S(a*a)))
    # cancellation-aware S evaluated near zero to avoid catastrophic subtraction
    z=a*a; sz=z*(4-3*z+z*z)/(1-z)**3
    chi_bound=math.expm1(M*math.log1p(sz))
    ub=min(1.,math.sqrt(chi_bound)); norm_bound=ub**(1/k)
    assert_(M*a*a<=1/8)
    assert_(r<=norm_bound+1e-12)
    assert_(norm_bound<=math.sqrt(r)+1e-12)
    law_rows.append({'beta':beta,'w':w,'M':M,'k':k,'exact_B_norm':r,'signed_power_upper_B_norm':norm_bound,'guaranteed_gap':1-norm_bound,'explicit_sqrt_r_upper':math.sqrt(r)})
res['CP2_full_tail']={'bessel_order_cases':bessel_cases,'orthogonality_max_abs_error':max_orth,'examples':law_rows,'omitted_tail_bound':'sum_{d>96} d^2 a^(d-1) for uniform density and sum d^2 a^(2d-2) for L2; all theorem series untruncated'}

# Likelihood moment diagnostics at the actual continuous density.
cutoff=[]
for beta,n in [(8,12),(8,20),(16,28),(16,44),(32,60),(32,90)]:
    a=a_d(beta,2)**n; f=density(beta,n,xs); fm=density(beta,n,-xs)
    assert_(f.min()>0 and fm.min()>0)
    ll=np.log(f/fm); mean=float(np.sum(ws*f*ll)); var=float(np.sum(ws*f*(ll-mean)**2))
    tv=float(.5*np.sum(ws*np.abs(f-fm)))
    cutoff.append({'beta':beta,'steps':n,'a':a,'mean_over_a2':mean/a**2,'variance_over_a2':var/a**2,'one_coordinate_TV':tv,'M_near_tau1':round(1/a**2),'profile_TV_tau1':float(2*ndtr(2)-1)})
    assert_(abs(mean/a**2-8)<1.0)
    assert_(abs(var/a**2-16)<2.)
res['CP2_likelihood']={'target_limits':[8,16],'rows':cutoff,'method':'deterministic SU2 trace quadrature; not product sampling'}

# Quaternion functions and original 4D geometry.
def mul(a,b):
    return np.r_[a[0]*b[0]-np.dot(a[1:],b[1:]),a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def conj(a): return np.r_[a[0],-a[1:]]
ONE=np.array([1.,0.,0.,0.])
def unit():
    a=np_rng.normal(size=4); return a/np.linalg.norm(a)
def add(x,d,N,step=1):
    y=list(x); y[d]=(y[d]+step)%N[d]; return tuple(y)
def face(x,d,e,N):
    return [((x,d),1),((add(x,d,N),e),1),((add(x,e,N),d),-1),((x,e),-1)]

def enumerate_faces(N):
    return [face(x,d,e,N) for x in product(*(range(n) for n in N)) for d in range(4) for e in range(d+1,4)]
max_action=0.; face_count=0; geom=[]
N=(8,8,4,8); faces=enumerate_faces(N); face_count+=len(faces)
centers=[(0,0),(0,4),(4,0),(4,4)]
for w in [2,3,4]:
    P={((t,x1,0,x3),2) for t in range(w+1) for x1,x3 in centers}
    E0={((0,x1,0,x3),2) for x1,x3 in centers}; Ew={((w,x1,0,x3),2) for x1,x3 in centers}
    affected=[]; shared=0; single=0; cap_counts={e:0 for e in E0|Ew}
    for pf in faces:
        pe=[e for e,s in pf if e in P]
        if not pe:continue
        affected.append(pf)
        assert_(len(pe)<=2)
        if len(pe)==2:
            shared+=1
            x,y=pe[0][0],pe[1][0]
            assert_(x[1:]==y[1:])
        else:
            single+=1
            if pe[0] in cap_counts:cap_counts[pe[0]]+=1
        assert_(sum(e in E0|Ew for e,s in pf)<=1)
    assert_(shared==len(centers)*w and single==len(centers)*(4*w+6))
    assert_(all(v==5 for v in cap_counts.values()))
    for _ in range(12):
        cfg={e:unit() for e in P}; actual=0.
        for pf in affected:
            z=ONE
            for e,sgn in pf:
                u=cfg.get(e,ONE)
                z=mul(z,u if sgn==1 else conj(u))
            actual+=z[0]
        expected=0.
        for x1,x3 in centers:
            us=[cfg[((t,x1,0,x3),2)] for t in range(w+1)]
            expected+=sum(np.dot(us[t],us[t+1]) for t in range(w))+4*sum(u[0] for u in us[1:-1])+5*(us[0][0]+us[-1][0])
        err=abs(actual-expected); max_action=max(max_action,err); assert_(err<2e-12)
    geom.append({'w':w,'M':len(centers),'affected_faces':len(affected),'shared_faces':shared,'one_private_faces':single,'cap_external_faces':5})
# Broader interacting private rectangle: four corners have p=4,q=2.
P={((t,x1,0,0),2) for t in range(1,5) for x1 in range(1,5)}
marks={((t,x1,0,0),2) for t in [1,4] for x1 in [1,4]}
counts={e:[0,0] for e in P}
for pf in faces:
    pe=[e for e,s in pf if e in P]
    assert_(sum(e in marks for e,s in pf)<=1)
    for e in pe:counts[e][int(len(pe)>1)]+=1
assert_(all(counts[e]==[4,2] for e in marks))
res['CP3_CP5_original_geometry']={'original_faces_enumerated':face_count,'corridor_geometries':geom,'full_action_configurations':36,'max_full_action_discrepancy':max_action,'rectangle_p_q_histogram':{str(c):list(counts.values()).count(c) for c in ([4,2],[3,3],[2,4])}}

# F0 ratio formulas versus independent one-dimensional spherical quadrature.
def logF(h):
    return 0. if h==0 else h+math.log(2*float(ive(1,h))/h)
def l_sinhc(z):
    if abs(z)<1e-5:return math.log1p(z*z/6+z**4/120)
    return z-math.log(2*z)+math.log1p(-math.exp(-2*z))

def mgf_quad(h,q,c,t):
    Hpar=h+q*c; Hper=q*math.sqrt(max(0,1-c*c)); H=math.hypot(Hpar,Hper)
    den=logF(H)
    def fun(x):
        ss=math.sqrt(max(0,1-x*x))
        if ss==0:return 0.
        return (2/math.pi)*ss*math.exp((Hpar-t)*x+l_sinhc(Hper*ss)-den)
    return quad(fun,-1,1,epsabs=1e-12,epsrel=1e-12,limit=200)[0]
mgfs=[]; max_mgf=0.; max_geom=-1e9; gram_cases=0; max_gauge=0.
for _ in range(600):
    us=[unit() for j in range(6)]; u=us[5]; v=us[:5]
    assert_(5-np.linalg.norm(sum(v))<=sum(1-np.dot(u,x) for x in v)+2e-12)
    gl,gr=unit(),unit(); rotate=lambda z:mul(mul(gl,z),conj(gr))
    B=sum(v); Br=sum(rotate(x) for x in v)
    max_gauge=max(max_gauge,abs(np.dot(B,u)-np.dot(Br,rotate(u))))
    gram_cases+=1
for beta in [.5,2.,8.]:
    for c in [-.8,-.2,.4,.9]:
        h=4.3*beta;q=beta;t=h
        H=math.sqrt(h*h+q*q+2*h*q*c)
        formula=math.exp(logF(q)-logF(H)); qbound=math.exp(logF(beta)-logF(3*beta))
        numerical=mgf_quad(h,q,c,t)
        err=abs(formula-numerical);max_mgf=max(max_mgf,err)
        assert_(err<2e-11)
        assert_(formula<=qbound*(1+1e-12))
        mgfs.append({'beta':beta,'cos_internal':c,'formula':formula,'quadrature':numerical,'bound':qbound})
res['CP4_covariance_MGF']={'gram_gauge_cases':gram_cases,'max_gauge_discrepancy':max_gauge,'independent_1D_sphere_integrals':len(mgfs),'max_mgf_quadrature_error':max_mgf,'rows':mgfs}

field_cases=0; min_margin=1e9; radial_cases=0
for beta in [.25,1.,4.,16.,64.,256.]:
    for p in [4,5,6]:
        q=6-p
        for _ in range(120):
            delta=1.; h=beta*((p-delta)+np_rng.random()*delta); n=unit(); V=q*beta*np_rng.random()*unit();H=h*n+V;t=h-q*beta
            a=np.linalg.norm(H);b=np.linalg.norm(H-t*n)
            geom=(h-q*beta)**2/(2*(h+q*beta))
            assert_(a-b>=geom-1e-10)
            min_margin=min(min_margin,a-b-geom)
            logmgf=logF(b)-logF(a)
            price=3*math.log1p(6*beta)-beta*(2*p-6-delta)**2/12
            assert_(logmgf<=price+1e-9)
            field_cases+=1
    for h in np.geomspace(.001,6*beta,30):
        A=a_d(h,2)
        assert_(A>=1-3/(1+h)-2e-12)
        radial_cases+=1
assert_(sum([F(1)]*3+[F(-1)]*3)==0)
res['CP5_interacting_remainder']={'noncollinear_field_cases':field_cases,'radial_ratio_cases':radial_cases,'minimum_geometric_inequality_margin':min_margin,'p3_cancellation_exact':True,'beta_grid':[.25,1.,4.,16.,64.,256.]}
res['assertions']=count;res['runtime_seconds']=time.time()-t0;res['passed']=True
(OUT/'CHECKS.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
