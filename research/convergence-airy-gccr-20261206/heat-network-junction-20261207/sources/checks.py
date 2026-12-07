#!/usr/bin/env python3
"""HS1–HS3 finite rational controls. No Monte Carlo, continuum or Lean claim."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as F
from itertools import product
from math import factorial
import random, json, pathlib, hashlib

ROOT=pathlib.Path(__file__).resolve().parent
rng=random.Random(202612070531)
checks=0

def check(p, msg):
    global checks
    if not p: raise AssertionError(msg)
    checks+=1

def prod(xs):
    z=F(1)
    for x in xs:z*=x
    return z

def dot(a,b):return (a[0]*b[0]+a[1]*b[1])%2
labels=list(product([0,1],repeat=2))

def circuit(n,theta,tau,S,source):
    out=[]
    for a in labels:
        z=F(0)
        for sigma in product([-1,1],repeat=n):
            x=tuple((-1)**dot(a,tau[i])*sigma[i]*sigma[(i+1)%n] for i in range(n))
            z+=source(a,sigma,x)*prod(1+theta[i]*x[i] for i in range(n))
        out.append(z/F(2**n))
    return out

hs1_cases=0
for n in [4,5,6]:
    for trial in range(16):
        theta=[F(rng.choice([-3,-2,-1,1,2,3]),5) for _ in range(n)]
        tau=[rng.choice(labels) for _ in range(n)]
        v=tuple(sum(t[j] for t in tau)%2 for j in range(2))
        if v==(0,0):tau[-1]=(tau[-1][0]^1,tau[-1][1]);v=(1,0)
        S=sorted(rng.sample(range(n),rng.randint(1,n-1)))
        phi={x:F(rng.randint(1,15),rng.randint(1,6)) for x in product([-1,1],repeat=len(S))}
        z=circuit(n,theta,tau,S,lambda a,s,x:phi[tuple(x[i] for i in S)])
        zr={r:sum(z[k]*(-1)**dot(a,r) for k,a in enumerate(labels))/4 for r in labels}
        den=sum(phi[x]*prod(1+theta[i]*x[j] for j,i in enumerate(S)) for x in phi)
        num=sum(phi[x]*prod(x)*prod(1+theta[i]*x[j] for j,i in enumerate(S)) for x in phi)
        comp=prod(theta[i] for i in range(n) if i not in S)
        check(zr[v]/zr[(0,0)]==comp*num/den,'HS1 positive patch exact scalar')
        check(abs(zr[v]/zr[(0,0)])<=abs(comp),'HS1 complement bound')
        for r in labels:
            if r not in [(0,0),v]:check(zr[r]==0,'HS1 extra label retained, zero character')
        # Check the new source support condition without invoking current theorem.
        allowed=set()
        for sel in product([0,1],repeat=len(S)):
            A=0;rt=[0,0]
            for j,e in enumerate(S):
                if sel[j]:
                    A^=1<<e;A^=1<<((e+1)%n)
                    rt[0]^=tau[e][0];rt[1]^=tau[e][1]
            allowed.add((A,tuple(rt)))
        for A in range(2**n):
            for r in labels:
                coeff=F(0)
                for a in labels:
                    for sigma in product([-1,1],repeat=n):
                        x=tuple((-1)**dot(a,tau[i])*sigma[i]*sigma[(i+1)%n] for i in range(n))
                        coeff+=phi[tuple(x[i] for i in S)]*(-1)**dot(a,r)*prod(sigma[i] for i in range(n) if A>>i&1)
                if coeff:check((A,r) in allowed,'HS1 covariant support')
        hs1_cases+=1

theta=[F(1,4)]*4;tau=[(0,0)]*3+[(0,1)]
zraw=circuit(4,theta,tau,[3],lambda a,s,x:1+F(1,2)*s[0]*s[3])
zcov=circuit(4,theta,tau,[3],lambda a,s,x:1+F(1,2)*x[3])
braw=(zraw[0]-zraw[1])/(zraw[0]+zraw[1]);bcov=(zcov[0]-zcov[1])/(zcov[0]+zcov[1])
check(braw==F(11,86),'inherited raw guard retained')
check(bcov==F(1,96),'HS1 corrected source')

# General positive integral kernels on a four-state involution space.
# This certifies finite algebra, NOT a finite quadrature substitute for SU2.
ant=[2,3,0,1]
def matrix():
    E=[[F(rng.randint(1,11),rng.randint(1,4)) for _ in range(2)] for _ in range(2)]
    R=[[F(rng.randint(-7,7),8) for _ in range(2)] for _ in range(2)]
    K=[[E[i%2][j%2]*(1+(1 if (i<2)==(j<2) else -1)*R[i%2][j%2]) for j in range(4)] for i in range(4)]
    q=max(abs(x) for row in R for x in row)
    return K,q

def mm(A,B):return [[sum(A[i][j]*B[j][k] for j in range(4)) for k in range(4)] for i in range(4)]
def append(K,V,L):return mm([[K[i][j]*V[j]/4 for j in range(4)] for i in range(4)],L)
def parity(K):
    E=[[(K[i][j]+K[i][ant[j]])/2 for j in range(4)] for i in range(4)]
    O=[[(K[i][j]-K[i][ant[j]])/2 for j in range(4)] for i in range(4)]
    return E,O

def defect(f):return max(abs(f[i]-f[ant[i]])/(f[i]+f[ant[i]]) for i in range(4))
def action(K,f):return [sum(K[i][j]*f[j] for j in range(4))/4 for i in range(4)]

hs2_cases=0
for trial in range(48):
    ks=[];qs=[]
    for i in range(4):
        K,q=matrix();ks.append(K);qs.append(q)
    vs=[]
    for i in range(3):
        a=F(rng.randint(1,10000),rng.randint(1,13));b=F(rng.randint(1,10000),rng.randint(1,13))
        vs.append([a,b,a,b])
    buf=ks[0];Ebuf,Obuf=parity(buf)
    for i in range(1,4):
        Ei,Oi=parity(ks[i]);buf=append(buf,vs[i-1],ks[i]);Ebuf=append(Ebuf,vs[i-1],Ei);Obuf=append(Obuf,vs[i-1],Oi)
    Ed,Od=parity(buf);Q=prod(qs)
    check(Ed==Ebuf and Od==Obuf,'HS2 exact even/odd composition')
    for i in range(4):
        for j in range(4):check(abs(Od[i][j])<=Q*Ed[i][j],'HS2 cone bound')
    B=[[F(rng.randint(1,19),rng.randint(1,7)) for j in range(4)] for i in range(4)]
    z0=sum(B[i][j]*buf[i][j] for i in range(4) for j in range(4))
    z1=sum(B[i][j]*buf[i][ant[j]] for i in range(4) for j in range(4))
    check(abs(z0-z1)<=Q*(z0+z1),'HS2 arbitrary positive source patch mass')
    hs2_cases+=1

hs3_cases=0
for trial in range(128):
    f=[F(rng.randint(1,30),rng.randint(1,6)) for _ in range(4)]
    V=[F(rng.randint(1,30),rng.randint(1,6)) for _ in range(4)]
    p=defect(f);eta=defect(V);fv=[a*b for a,b in zip(f,V)]
    envelope=(p+eta)/(1+p*eta)
    check(defect(fv)<=envelope,'HS3 exact odds injection')
    K,q=matrix();out=action(K,fv)
    check(defect(out)<=q*envelope,'HS3 contraction after injection')
    hs3_cases+=1
# Exact saturation with aligned two-point log-odds, embedded into four states.
for p in [F(0),F(1,5),F(4,5)]:
    for eta in [F(0),F(1,3),F(7,8)]:
        f=[1+p,1+p,1-p,1-p];V=[1+eta,1+eta,1-eta,1-eta]
        check(defect([a*b for a,b in zip(f,V)])==(p+eta)/(1+p*eta),'HS3 Möbius sharpness')

# Full SU2 all-representation interval. I_d(1) positive rational series.
def bessel1(d,M=30):
    t=F(1,2**d*factorial(d));s=t
    for k in range(M):
        t/=4*(k+1)*(k+d+1);s+=t
    first=t/F(4*(M+1)*(M+d+1));ratio=F(1,4*(M+2)*(M+d+2))
    return s,s+first/(1-ratio)

def c_bound(d):
    if d==1:return F(1),F(1)
    lo,hi=bessel1(d);ilo,ihi=bessel1(1)
    return lo/ihi,hi/ilo
D=20;n=32
C=[None]+[c_bound(d) for d in range(1,D+1)]
for d in range(2,D+1):check(0<C[d][0]<=C[d][1]<1,'Bessel positive interval')
Nlo=sum(d*d*C[d][0]**3 for d in range(2,D+1,2));Nhi=sum(d*d*C[d][1]**3 for d in range(2,D+1,2))
Dlo=sum(d*d*C[d][0]**3 for d in range(1,D+1,2));Dhi=sum(d*d*C[d][1]**3 for d in range(1,D+1,2))
def coeff_upper(d):return F(8,3*2**d*factorial(d))
d=D+1
b_tail=d*d*coeff_upper(d)**3/(1-F(1,8*d*d*(d+1)))
blo=Nlo/(Dhi+b_tail);bhi=(Nhi+b_tail)/Dlo
linear_tail=d*d*coeff_upper(d)/(1-F(d+1,2*d*d))
delta=sum(j*j*C[j][1]**n for j in range(2,D+1))+linear_tail
finite_lo=(blo-delta)/(1-blo*delta);finite_hi=(bhi+delta)/(1+bhi*delta)
check(blo>F(277,5000),'HS3 full-spin asymptotic bias > .0554')
check(delta<F(1,10**18),'HS3 finite buffer full tail < 1e-18')
check(finite_lo>F(277,5000),'HS3 finite n32 bias > .0554')
check(finite_hi<F(555,10000),'HS3 finite upper calibration < .0555')

def outward(x,digits,up=False):
    scale=10**digits
    n=x.numerator*scale//x.denominator
    if up and F(n,scale)<x:n+=1
    return str(F(n,scale))

out={'base_commit':'7de8affd7c2d737a21c5365babd26f9e0e21b5d0','seed':202612070531,'arithmetic':'fractions.Fraction throughout; reported decimal approximations are display only','assertions_passed':checks,'HS1':{'rational_ring_cases':hs1_cases,'labels_retained':2,'raw_counter':str(braw),'corrected_source':str(bcov)},'HS2':{'rational_involution_kernel_cases':hs2_cases,'states':4,'chain_bonds':4,'source_patch':'arbitrary positive exact rational','scope':'finite algebra check, not SU2 quadrature or physical law'},'HS3':{'odds_kernel_cases':hs3_cases,'all_representation_SU2':{'r':1,'h':1,'complement_bonds':n,'retained_dimension_terms':D,'all_higher_dimensions':'rigorously bounded','bias_infinity_interval':[outward(blo,20),outward(bhi,20,True)],'bias_n32_interval':[outward(finite_lo,20),outward(finite_hi,20,True)],'delta_n_upper':outward(delta,24,True),'bias_n32_decimal':float((finite_lo+finite_hi)/2),'finite_gate':'b_n32 > 0.0554'}},'evidence':'EXACT-FINITE-CERTIFICATE for displayed finite rational controls and all-mode micromodel interval; manuscript general arguments PROVED-DRAFT; no physical mass gap','external_independent_reviews':0,'internal_reviews_count_as_ETD':0}
(ROOT/'CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
