#!/usr/bin/env python3
"""RN full-Haar rational certificates, exact frame identities, diagnostic asymptotics."""
from fractions import Fraction as F
from math import factorial, comb
from pathlib import Path
import json
import mpmath as mp
mp.mp.dps=60

def out(iv,digits=12):
    q=10**digits
    a=(iv[0]*q).__floor__()
    b=-((-iv[1]*q).__floor__())
    return [str(F(a,q)),str(F(b,q))]

def conv(a,b,N):
    return [sum((a[j]*b[k-j] for j in range(k+1) if j<len(a) and k-j<len(b)),F(0)) for k in range(min(N+1,len(a)+len(b)-1))]

def comm_series(d,k,beta,N):
    # EGF for signed sums of independent Uniform[0,1] variables.
    eg=[F(1)]
    for i in range(d):
        sg=-1 if i<k else 1
        eg=conv(eg,[F(sg**j,factorial(j+1)) for j in range(N+1)],N)
    vs=[eg[j]*factorial(j) for j in range(N+1)]
    sm=[F(1)]
    for j in range(N): sm.append(sm[-1]*F(2*j+3,2*j+4))
    acc=F(0)
    for n in range(N+1):
        moment=sum((F(comb(n,r))*(d-k)**(n-r)*(-1)**r*sm[r]*vs[r] for r in range(n+1)),F(0))
        assert 0<=moment<=d**n
        acc+=(2*beta)**n*moment/factorial(n)
    B=2*d*beta
    assert N+2>B
    tail= B**(N+1)/factorial(N+1)/(1-B/F(N+2))
    return acc,acc+tail

def div(a,b):
    assert b[0]>0
    return a[0]/b[1],a[1]/b[0]

def mul(a,b): return a[0]*b[0],a[1]*b[1]

def qmul(a,b):
    w,x,y,z=a;W,X,Y,Z=b
    return (w*W-x*X-y*Y-z*Z,w*X+x*W+y*Z-z*Y,w*Y-x*Z+y*W+z*X,w*Z+x*Y-y*X+z*W)

def conj(a):return (a[0],-a[1],-a[2],-a[3])

def mat(a,b):
    cols=[qmul(qmul(a,tuple(F(int(i==j)) for i in range(4))),b) for j in range(4)]
    return tuple(tuple(cols[j][i] for j in range(4)) for i in range(4))

def tr(A):return tuple(zip(*A))
def mm(A,B):return tuple(tuple(sum(A[i][r]*B[r][j] for r in range(4)) for j in range(4)) for i in range(4))
def mv(A,x):return tuple(sum(A[i][j]*x[j] for j in range(4)) for i in range(4))
def dot(x,y):return sum(a*b for a,b in zip(x,y))

I=(F(1),F(0),F(0),F(0)); qi=(F(0),F(1),F(0),F(0)); qj=(F(0),F(0),F(1),F(0)); qk=(F(0),F(0),F(0),F(1)); h=(F(1,2),)*4
Id=mat(I,I)
rots=[mat(a,b) for a in [I,qi,qj,h] for b in [I,qk,h]]
frame_n=0
for index in range(48):
    R=[rots[index%12],rots[(index*5+2)%12],rots[(index*7+3)%12]]
    Q=[Id,tr(R[0]),None];Q[2]=mm(tr(R[1]),Q[1])
    H=[mm(mm(tr(Q[x]),rr),Q[y]) for (x,y),rr in zip([(0,1),(1,2),(2,0)],R)]
    assert H[0]==Id and H[1]==Id
    v=[I,h,[qi,qj,qk][index%3]];u=[mv(Q[i],v[i]) for i in range(3)]
    a=sum(F(i+1)*dot(u[x],mv(R[i],u[y])) for i,(x,y) in enumerate([(0,1),(1,2),(2,0)]))
    b=sum(F(i+1)*dot(v[x],mv(H[i],v[y])) for i,(x,y) in enumerate([(0,1),(1,2),(2,0)]))
    assert a==b
    frame_n+=1
# Actual source transforms; naive W(x^-1 y') changes its value.
x=y=I;B=qk;yp=qmul(B,y)
W_original=2+qmul(conj(x),y)[0]
W_transformed=2+qmul(qmul(conj(x),conj(B)),yp)[0]
W_naive=2+qmul(conj(x),yp)[0]
assert W_original==W_transformed==3 and W_naive==2

# RN1 exact sphere moments recover the Bessel coefficients.
s=F(1)
for n in range(80):
    assert s/F(factorial(2*n+1))==F(1,4**n*factorial(n)*factorial(n+1))
    s*=F(2*n+3,2*n+4)
beta=F(8);terms=[(beta**2/F(4))**n/F(factorial(n)*factorial(n+1)) for n in range(81)]
lo=sum(terms,F(0));nextterm=terms[-1]*(beta**2/F(4))/F(81*82)
ratio=(beta**2/F(4))/F(82*83)
hi=lo+nextterm/(1-ratio)
assert lo-1>98
res={'status':'PASS','scope':'finite exact conditional and anisotropic shared-commutator star; physical mass gap OPEN','RN1':{'moment_identities':80,'q_ref_beta8':out((lo-1,hi-1))},'RN2':{'exact_tree_frame_identities':frame_n,'source_counterexample':[str(W_original),str(W_transformed),str(W_naive)]},'RN3':{'rational_full_integral':[],'asymptotic_diagnostic':[]}}
for d in [2,3]:
    beta=F(4);N=120
    zz=[comm_series(d,k,beta,N) for k in [0,1,2]]
    r1=div(zz[1],zz[0]);r2=div(zz[2],zz[0]);enh=div(mul(zz[2],zz[0]),mul(zz[1],zz[1]))
    assert r1[1]<1 and enh[0]>1
    res['RN3']['rational_full_integral'].append({'d':d,'beta':4,'degree':N,'r1':out(r1),'r2':out(r2),'mixed_enhancement':out(enh)})
# This quadrature corroborates, but is not the proof/certification of, the asymptotic.
for d in [2,3]:
    Idx=2*mp.sqrt(mp.pi)*(2-mp.sqrt(2)) if d==2 else 4*mp.sqrt(mp.pi)/3*(-3+6*mp.sqrt(2)-3*mp.sqrt(3))
    cd=mp.sqrt(mp.pi)*mp.power(2,1-d)/Idx
    for beta0 in [64,1024,16384]:
        b=mp.mpf(beta0)
        def ff(s):return -mp.expm1(-2*b*s)/(2*b*s) if s else mp.mpf(1)
        # x=cos(theta) removes the Haar endpoint square root.
        def integrand(theta,k):
            sn=mp.sin(theta);xx=mp.cos(theta)
            return 4/mp.pi*sn**2*ff(sn**2)**d*mp.exp(-2*b*k*xx**2)
        grid=[0,1/mp.sqrt(b),mp.mpf('.15'),mp.mpf('.6'),mp.pi/2-1/mp.sqrt(b),mp.pi/2]
        grid=sorted(set(grid))
        D=mp.quad(lambda t:integrand(t,0),grid)
        ratios=[mp.quad(lambda t:integrand(t,k),grid)/D for k in [1,2]]
        normalized=ratios[0]*b**(d-1)/cd
        res['RN3']['asymptotic_diagnostic'].append({'d':d,'beta':beta0,'r1':mp.nstr(ratios[0],18),'r1_over_leading':mp.nstr(normalized,18),'mixed_enhancement':mp.nstr(ratios[1]/ratios[0]**2,18)})
print(json.dumps(res,indent=2,sort_keys=True))
