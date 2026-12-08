#!/usr/bin/env python3
"""RT6: original four-dimensional two-link incidence and actual continuous integrals."""
from fractions import Fraction as F
from itertools import product
import math,json
import numpy as np
from scipy.special import ive
from scipy.integrate import quad
from scipy.optimize import brentq
rng=np.random.default_rng(310006)
I=(F(1),F(0),F(0),F(0))
def conj(a):return (a[0],-a[1],-a[2],-a[3])
def mul(a,b):
    t,x,y,z=a;s,u,v,w=b
    return(t*s-x*u-y*v-z*w,t*u+x*s+y*w-z*v,t*v-x*w+y*s+z*u,t*w+x*v-y*u+z*s)
def shift(x,j):
    z=list(x);z[j]=(z[j]+1)%4;return tuple(z)
u_edge=((0,0,0,0),2);v_edge=((0,0,0,1),2)
faces=[]
for x in product(range(4),repeat=4):
    for mu in range(4):
        for nu in range(mu+1,4):
            es=[((x,mu),1),((shift(x,mu),nu),1),((shift(x,nu),mu),-1),((x,nu),-1)]
            hit={e for e,sg in es}&{u_edge,v_edge}
            if hit:faces.append((es,hit))
assert len(faces)==11
assert sum(len(h)==2 for es,h in faces)==1
assert sum(h=={u_edge} for es,h in faces)==5
assert sum(h=={v_edge} for es,h in faces)==5
print('RT6 original 4^4 Wilson incidence: 1536 plaquettes; exactly 1 shared, 5 u-only, 5 v-only affected faces. PASS')
def ratq():
    t=[int(x) for x in rng.integers(-5,6,3)];n=sum(x*x for x in t)
    return (F(1-n,1+n),*(F(2*x,1+n) for x in t))
def faceval(es,U):
    out=I
    for e,sg in es:
        a=U.get(e,I);out=mul(out,a if sg==1 else conj(a))
    return out[0]
checks=0
for _ in range(32):
    u,v=ratq(),ratq();U={u_edge:u,v_edge:v};mU={u_edge:tuple(-x for x in u),v_edge:v}
    a=sum(faceval(es,U) for es,h in faces)
    b=sum((-1 if u_edge in h else 1)*faceval(es,U) for es,h in faces)
    assert a==sum(x*y for x,y in zip(u,v))+5*u[0]+5*v[0]
    assert b==-sum(x*y for x,y in zip(u,v))-5*u[0]+5*v[0]
    assert b==sum(faceval(es,mU) for es,h in faces)
    checks+=3
print('RT6 original action + all-six-face center coboundary: 32 rational quaternion pairs,',checks,'exact full-action assertions PASS')

def phi(h):return 0. if h==0 else h+math.log(2*float(ive(1,h))/h)
def A(h):return 0. if h==0 else float(ive(2,h)/ive(1,h))
def cdf(h,x):
    norm=math.exp(phi(h)-h)
    return quad(lambda t:2/math.pi*math.exp(h*(math.cos(t)-1))*math.sin(t)**2/norm,math.acos(np.clip(x,-1,1)),math.pi,epsabs=3e-13,epsrel=3e-12)[0]
def inv(h,p):return brentq(lambda x:cdf(h,x)-p,-1,1,xtol=2e-14,rtol=1e-14)
def mapstar(H,H1,v):
    h,h1=np.linalg.norm(H),np.linalg.norm(H1);n,n1=H/h,H1/h1;c=float(n@n1)
    K=np.outer(n1,n)-np.outer(n,n1);R=np.eye(4)+K+K@K/(1+c)
    x=float(n@v);xp=inv(h1,cdf(h,x));om=(v-x*n)/math.sqrt(1-x*x)
    vp=xp*n1+math.sqrt(1-xp*xp)*(R@om)
    logj=float(H@v-H1@vp)-phi(h)+phi(h1)
    return vp,logj
maxinv=maxlike=0.
for _ in range(36):
    beta=float(rng.choice([.2,1.,4.,16.]))
    u=rng.normal(size=4);u/=np.linalg.norm(u)
    v=rng.normal(size=4);v/=np.linalg.norm(v)
    H=beta*(5*np.array([1.,0,0,0])+u);Hm=beta*(5*np.array([1.,0,0,0])-u)
    # Avoid invisible tails by choosing radial probability in a resolvable interval.
    n=H/np.linalg.norm(H);om=v-n*(n@v);om/=np.linalg.norm(om)
    x=inv(np.linalg.norm(H),float(rng.uniform(.1,.9)))
    v=x*n+math.sqrt(1-x*x)*om
    vp,lj=mapstar(H,Hm,v);back,ljback=mapstar(Hm,H,vp)
    maxinv=max(maxinv,float(np.linalg.norm(back-v)))
    # log nu/q at output u'=-u from full target action and entire triangular Jacobian.
    S=beta*(u@v)+5*beta*(u[0]+v[0])
    logqout=beta*(u@vp)+5*beta*(u[0]+vp[0])
    direct=S-lj-logqout
    predicted=-2*beta*(u@vp)+phi(np.linalg.norm(H))-phi(np.linalg.norm(Hm))
    maxlike=max(maxlike,abs(direct-predicted))
assert maxinv<1e-9 and maxlike<1e-11
print('RT6 combined-map involution and FULL triangular Jacobian likelihood: 36 continuous cases PASS',dict(inverse=maxinv,likelihood=maxlike))

rows=[]
for beta in [.1,.5,1.,4.,16.,64.,256.,1024.]:
    scale=5*beta+phi(6*beta)
    def data(th):
        x=math.cos(th);rp=math.sqrt(26+10*x);rm=math.sqrt(26-10*x);hp=beta*rp;hm=beta*rm
        w=2/math.pi*math.sin(th)**2*math.exp(-5*beta*x+phi(hm)-scale)
        kl=phi(hm)-phi(hp)+2*beta*A(hp)*(5*x+1)/rp
        vn=A(hp)*(5+x)/rp;vq=A(hm)*(5-x)/rm
        return w,kl,vn,vq
    zz=quad(lambda t:data(t)[0],0,math.pi,epsabs=1e-13,epsrel=1e-11)[0]
    kl=quad(lambda t:data(t)[0]*data(t)[1],0,math.pi,epsabs=1e-13,epsrel=1e-11)[0]/zz
    vn=quad(lambda t:data(t)[0]*data(t)[2],0,math.pi,epsabs=1e-13,epsrel=1e-11)[0]/zz
    vq=quad(lambda t:data(t)[0]*data(t)[3],0,math.pi,epsabs=1e-13,epsrel=1e-11)[0]/zz
    assert kl>0 and abs(vn-vq)>1e-5
    rows.append(dict(beta=beta,KL_image_vs_target=kl,E_image_v0=vn,E_target_v0=vq))
limit=1.5*(.5-math.log(1.5))+15/56
assert abs(rows[-1]['KL_image_vs_target']-limit)<.001
print('RT6 exact-law one-dimensional continuous Haar integrations:',json.dumps(rows))
print('RT6 proved weak-coupling KL limit:',limit,'last diagnostic error',abs(rows[-1]['KL_image_vs_target']-limit))
print('ALL RT6 CHECKS PASS. Positive KL/observable mismatch is a conditional-law gluing counterexample; no full Wilson Gibbs simulation or physical-limit estimate.')
