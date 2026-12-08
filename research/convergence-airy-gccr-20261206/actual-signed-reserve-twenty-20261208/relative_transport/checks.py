#!/usr/bin/env python3
"""Deterministic checks for RT1--RT5. No interacting Gibbs samples."""
from fractions import Fraction as F
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ive

rng=np.random.default_rng(270031)
counts={}
def harmonic(p,q): return sum(2*a*b/(a+b) for a,b in zip(p,q))
def tv(p,q): return sum(abs(a-b) for a,b in zip(p,q))/2

# Actual paired finite laws, not sign means chosen independently of weights.
n=0
for _ in range(240):
    k=int(rng.integers(1,10)); raw=[int(x) for x in rng.integers(1,100,size=2*k)]
    p=[F(x,sum(raw)) for x in raw]; q=[p[i^1] for i in range(2*k)]
    b=sum((1 if i%2==0 else -1)*p[i] for i in range(2*k))
    U=harmonic(p,q); O=1-tv(p,q)
    assert b*b<=1-U and U/2<=O<=U
    even=[(p[i]+q[i])/2 for i in range(2*k)]
    local=[(p[i]-q[i])/(p[i]+q[i]) for i in range(2*k)]
    assert U==sum(even[i]*(1-local[i]**2) for i in range(2*k))
    n+=4
counts['RT1_fraction_assertions']=n
print('RT1 harmonic overlap: 240 positive paired laws,',n,'exact assertions PASS')

# Finite conditional transport / true marginal disintegration, with correlated fibers.
max_chain=0.; n=0
for _ in range(120):
    nz,nu=6,7
    raw=rng.integers(1,60,size=(nz,nu)); total=int(raw.sum())
    joint=[[F(int(x),total) for x in row] for row in raw]
    marg=[sum(row) for row in joint]
    cond=[[x/marg[z] for x in joint[z]] for z in range(nz)]
    newm=[marg[z^1] for z in range(nz)]
    rawq=rng.integers(1,60,size=(nz,nu))
    qcond=[[F(int(x),int(row.sum())) for x in row] for row in rawq]
    nujoint=[[newm[z]*qcond[z][u] for u in range(nu)] for z in range(nz)]
    opt=[[newm[z]*cond[z][u] for u in range(nu)] for z in range(nz)]
    flat=lambda x:[a for row in x for a in row]
    assert tv(flat(joint),flat(nujoint))>=tv(marg,newm)
    assert harmonic(flat(joint),flat(nujoint))<=harmonic(marg,newm)
    assert tv(flat(joint),flat(opt))==tv(marg,newm)
    assert harmonic(flat(joint),flat(opt))==harmonic(marg,newm)
    kl=lambda p,q:sum(float(a)*math.log(float(a/b)) for a,b in zip(p,q))
    full=kl(flat(joint),flat(nujoint))
    chain=kl(marg,newm)+sum(float(marg[z])*kl(cond[z],qcond[z]) for z in range(nz))
    max_chain=max(max_chain,abs(full-chain)); assert abs(full-chain)<3e-14
    n+=4
counts['RT4_fraction_assertions']=n
print('RT4 optimal conditional lift: 120 correlated finite fibers,',n,'exact assertions PASS; KL error',max_chain)

def phi(h):
    return 0. if h==0 else h+math.log(2*float(ive(1,h))/h)
def AA(h): return 0. if h==0 else float(ive(2,h)/ive(1,h))
def cdf(h,x):
    if x<=-1:return 0.
    if x>=1:return 1.
    norm=math.exp(phi(h)-h)
    # integrate through angle, avoiding square-root endpoint singularity
    return quad(lambda th:2/math.pi*math.exp(h*(math.cos(th)-1))*math.sin(th)**2/norm,
                math.acos(x),math.pi,epsabs=3e-13,epsrel=3e-12)[0]
def invcdf(h,p):
    return brentq(lambda x:cdf(h,x)-p,-1,1,xtol=2e-14,rtol=1e-14)
def rotation(n,n1):
    c=float(n@n1)
    if c < -1+1e-14:return -np.eye(4)
    K=np.outer(n1,n)-np.outer(n,n1)
    return np.eye(4)+K+K@K/(1+c)
def transport(H,H1,u):
    h=float(np.linalg.norm(H)); h1=float(np.linalg.norm(H1))
    if h==0 and h1==0:return u.copy()
    n=H/h if h else H1/h1
    n1=H1/h1 if h1 else n
    if h==0:n=n1
    R=rotation(n,n1)
    x=float(np.clip(n@u,-1,1)); p=cdf(h,x)
    xp=invcdf(h1,p)
    om=(u-x*n)/math.sqrt(max(1e-30,1-x*x))
    return xp*n1+math.sqrt(max(0.,1-xp*xp))*(R@om)
def unit():
    z=rng.normal(size=4);return z/np.linalg.norm(z)
def so4():
    q,r=np.linalg.qr(rng.normal(size=(4,4)))
    if np.linalg.det(q)<0:q[:,0]*=-1
    return q
max_inverse=max_cov=max_cdf=max_norm=0.
for j in range(72):
    H=unit()*[0.,.3,2.,8.,24.,64.][j%6]
    H1=unit()*[.2,0.,4.,1.,16.,48.][j%6]
    if j%12==11:H1=-H
    h,h1=np.linalg.norm(H),np.linalg.norm(H1)
    if max(h,h1)==0:continue
    # quantile avoids unresolvable tails; angular direction remains continuous.
    n=H/h if h else H1/h1
    om=unit();om-=n*(om@n);om/=np.linalg.norm(om)
    x=invcdf(h,float(rng.uniform(.05,.95)))
    u=x*n+math.sqrt(1-x*x)*om
    up=transport(H,H1,u); back=transport(H1,H,up)
    G=so4(); cov=transport(G@H,G@H1,G@u)
    max_inverse=max(max_inverse,float(np.linalg.norm(back-u)))
    max_cov=max(max_cov,float(np.linalg.norm(cov-G@up)))
    max_norm=max(max_norm,abs(np.linalg.norm(up)-1))
    nn=H1/h1 if h1 else n
    max_cdf=max(max_cdf,abs(cdf(h,x)-cdf(h1,float(nn@up))))
assert max_inverse<3e-9 and max_cov<3e-9 and max_norm<3e-12 and max_cdf<3e-11
print('RT2 continuous S3 conditional map: 72 inverse/covariance/Haar-CDF cases PASS',
      json.dumps(dict(inverse=max_inverse,covariance=max_cov,cdf=max_cdf,norm=max_norm)))
counts['RT2_continuous_map_cases']=72

# Haar Jacobian numerical derivative (independent from log-density formula).
max_jac=0.
for h,h1 in [(0.,.5),(.5,0.),(.5,3.),(3.,.5),(8.,16.),(24.,8.)]:
    for p in [.2,.4,.6,.8]:
        x=invcdf(h,p); xp=invcdf(h1,p); dx=2e-6*min(1-x,1+x)
        xp1=invcdf(h1,cdf(h,x+dx)); xp0=invcdf(h1,cdf(h,x-dx))
        J=math.sqrt((1-xp*xp)/(1-x*x))*(xp1-xp0)/(2*dx)
        expected=math.exp(h*x-h1*xp-phi(h)+phi(h1))
        max_jac=max(max_jac,abs(J/expected-1))
assert max_jac<2e-5
print('RT2 Haar Jacobian: 24 independent radial finite-difference checks PASS; max relative error',max_jac)
counts['RT2_jacobian_cases']=24

# Continuous radial Haar moments in probability coordinates.
max_moment=0.
from numpy.polynomial.legendre import leggauss
nodes,weights=leggauss(128); pp=(nodes+1)/2; weights=weights/2
for h in [0.,.5,2.,8.,24.,64.]:
    xx=np.array([invcdf(h,float(p)) for p in pp])
    err=abs(float(weights@xx)-AA(h));max_moment=max(max_moment,err)
assert max_moment<8e-6
print('RT2 continuous Haar quantile integration: 6 strength values x 128 Gauss nodes PASS; max mean error',max_moment)
counts['RT2_Haar_quadrature_cases']=6

n=0
for _ in range(1800):
    h=math.exp(float(rng.uniform(-5,9))); c=math.exp(float(rng.uniform(-2,2))); hp=c*h
    D=phi(hp)-phi(h)-(hp-h)*AA(h)
    bound=1.5*(c-1) if c>=1 else -1.5*math.log(c)
    assert D>=-3e-10 and D<=bound+3e-10
    assert AA(h)>=1-1.5/h-3e-13
    n+=2
print('RT3 Bessel radial bounds: 1800 continuous parameter pairs PASS')
counts['RT3_radial_inequalities']=n
c=math.sqrt(26)/6
rows=[]
for beta in [1.,4.,16.,64.,256.,1024.]:
    h=6*beta;hp=math.sqrt(26)*beta
    D=phi(hp)-phi(h)-(hp-h)*AA(h)
    scalar=phi(h)-phi(hp)
    rows.append({'beta':beta,'conditional_KL':D,'local_scalar':scalar,'scalar_over_beta':scalar/beta})
print('RT3 toron local integral separation:',json.dumps(rows))
assert abs(rows[-1]['conditional_KL']-1.5*(c-1-math.log(c)))<2e-5

# Exact robust-detector coupling; good original mass, genuinely nonzero bounds.
n=0; nontrivial=0
for _ in range(180):
    ns=8; sign=[1,-1]*4
    detector=[F(1),F(-1),F(1,2),F(-1,2),F(-1),F(1),F(-1,2),F(1,2)]
    raw=[int(x) for x in np.r_[rng.integers(30,100,4),rng.integers(1,4,4)]]; p=[F(x,sum(raw)) for x in raw]
    G=[[F(0) for j in range(ns)] for i in range(ns)]
    for i in range(ns):
        inds=[j for j in range(ns) if sign[j]==-sign[i]]
        rr=[int(x) for x in rng.integers(1,100,len(inds))]
        for j,x in zip(inds,rr):G[i][j]=p[i]*F(x,sum(rr))
    q=[sum(G[i][j] for i in range(ns)) for j in range(ns)]
    c=F(1,2);eps=sum(p[i] for i in range(ns) if sign[i]*detector[i]<c)
    tau=tv(p,q);lb=max(F(0),1-2*eps-tau)
    nontrivial+=int(lb>0)
    jump=sum(G[i][j] for i in range(ns) for j in range(ns) if abs(detector[i]-detector[j])>=2*c)
    cost=sum(G[i][j]*abs(detector[i]-detector[j]) for i in range(ns) for j in range(ns))
    assert jump>=lb and cost>=2*c*lb
    n+=2
assert nontrivial>=170
counts['RT5_fraction_coupling_assertions']=n
counts['RT5_nonzero_displacement_bounds']=nontrivial
print('RT5 robust-detector displacement: 180 parity-changing stochastic transports,',n,'exact assertions PASS;',nontrivial,'nonzero bounds')

def qm(a,b):return np.r_[a[0]*b[0]-a[1:]@b[1:],a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:])]
def qi(a):return a*np.array([1,-1,-1,-1])
def comm(a,b):return qm(qm(qm(a,b),qi(a)),qi(b))
worst=0.
for _ in range(1600):
    a,b,aa,bb,g=[unit() for k in range(5)]
    d=abs(comm(a,b)[0]-comm(aa,bb)[0]);bd=2*(np.linalg.norm(a-aa)+np.linalg.norm(b-bb))
    assert d<=bd+3e-14
    ag=qm(qm(g,a),qi(g));bg=qm(qm(g,b),qi(g))
    worst=max(worst,abs(comm(a,b)[0]-comm(-ag,bg)[0]))
assert worst<4e-14
print('RT5 SU2 holonomy Lipschitz/gauge-center invariance: 1600 continuous cases PASS; max invariance error',worst)
counts['RT5_SU2_continuous_cases']=1600
print('COUNTS',json.dumps(counts,sort_keys=True))
print('ALL CHECKS PASS. Exact finite identities and floating diagnostics only; no Lean, interval enclosure, or interacting Wilson Gibbs sampling.')
