#!/usr/bin/env python3
"""RC1--3 exact controls plus explicitly separated high-precision diagnostics.

No Wilson Monte Carlo, no truncated-spin physical assertion, no external
review or Lean replay. All mathematical bounds in the notes have analytic
proofs; these checks target constants, normalizations and algebra.
"""
from fractions import Fraction as F
from itertools import product
import json
import math
import random
import mpmath as mp

assertions = 0

def ck(test):
    global assertions
    assert test
    assertions += 1

def exp_interval(x, N=60):
    x=F(x)
    total=F(1); term=F(1)
    for n in range(1,N+1):
        term *= x/n
        total += term
    nxt=term*x/(N+1)
    ratio=x/(N+2)
    ck(0 <= ratio < 1)
    return total, total+nxt/(1-ratio)

# RC1: a rigorous rational interval contained in t <= log(15)/4.
elo,ehi=exp_interval(F(8,3))
ck(ehi < 15)
ck(F(36,1)/15/(1+F(9,15)) == F(3,2))

# RC2: exact finite SU(2) character multiplication by dimension labels.
def chmul(a,b):
    out={}
    for d,c in a.items():
        for e,k in b.items():
            for q in range(abs(d-e)+1,d+e,2):
                out[q]=out.get(q,F(0))+c*k
    return {d:c for d,c in out.items() if c}

ck(chmul({2:F(1)},{3:F(1)}) == {2:F(1),4:F(1)})
ck(chmul({3:F(1)},{3:F(1)}) == {1:F(1),3:F(1),5:F(1)})
c=F(1,2)
f={1:F(1),3:c}
cf=chmul({2:F(1)},f)
c2f=chmul(chmul({2:F(1)},{2:F(1)}),f)
ck(cf == {2:1+c,4:c})
ck(c2f == {1:1+c,3:1+2*c,5:c})

# s=2 log 2 makes exp(-lambda_d s)=2^{-(d^2-1)} rational.
heat=lambda d:F(1,2**(d*d-1))
num=sum((v*v*heat(d) for d,v in cf.items()),F(0))
den=sum((v*f.get(d,F(0))*heat(d) for d,v in c2f.items()),F(0))
corr=num/den
ck(corr == F(36865,197120))
ck(corr > F(1,8))
ck(min(1-c,1+3*c)>0)
for k in range(1,41):
    ck(corr**k > F(1,8)**k)

# Gaussian covariance algebra: inverse precision, correlation squared.
gaussian_cases=[]
for a,b,s in [(F(1),F(1),F(1)),(F(1,3),F(5,2),F(7,4)),
              (F(2),F(3),F(1,10))]:
    A=1/a+1/s; B=1/b+1/s; C=-1/s
    det=A*B-C*C
    varx=B/det; vary=A/det; cov=-C/det
    r2=cov*cov/(varx*vary)
    ck(r2==a*b/((a+s)*(b+s)))
    gaussian_cases.append(str(r2))

# RC3 orbit disintegration on finite deck bundles. This checks the exact
# algebra with arbitrary correlated quotient endpoint weights, not SU(2)
# quadrature or a fitted Wilson law.
rng=random.Random(20261207)
orbit_cases=[]
for K in range(1,6):
    quotient=range(3)
    labels=list(product([0,1],repeat=K))
    chars={s:(-1)**sum(s) for s in labels}
    f=[F(rng.randrange(1,8),3) for _ in quotient]
    g=[F(rng.randrange(1,8),5) for _ in quotient]
    a=[F(rng.randrange(-4,5),4) for _ in quotient]
    b=[F(rng.randrange(-4,5),4) for _ in quotient]
    E={}; r={}
    for i in quotient:
        for j in quotient:
            for k in range(K):
                E[i,j,k]=F(rng.randrange(1,9),5)
                r[i,j,k]=F(rng.randrange(-4,5),5)
    Dfull=F(0);Nfull=F(0)
    for i in quotient:
        for j in quotient:
            for sx in labels:
                for sy in labels:
                    h=F(1)
                    for k in range(K):
                        h *= E[i,j,k]*(1+((-1)**(sx[k]+sy[k]))*r[i,j,k])
                    mass=f[i]*g[j]*h
                    Dfull+=mass
                    Nfull+=mass*a[i]*b[j]*chars[sx]*chars[sy]
    Dfull/=len(labels)**2;Nfull/=len(labels)**2
    Dquot=F(0);Nquot=F(0);Abound=F(0)
    quotient_records=[]
    for i in quotient:
        for j in quotient:
            e=math.prod(E[i,j,k] for k in range(K))
            rr=math.prod(r[i,j,k] for k in range(K))
            mass=f[i]*g[j]*e
            Dquot+=mass;Nquot+=mass*a[i]*b[j]*rr
            Abound+=mass*abs(rr)
            quotient_records.append((mass,[abs(r[i,j,k]) for k in range(K)]))
    ck(Dfull==Dquot)
    ck(Nfull==Nquot)
    ck(abs(Nquot)<=Abound<=Dquot)
    Zprev=F(1);prod_loss=F(1);alphas=[]
    for n in range(1,K+1):
        Znow=sum(mass*math.prod(ws[:n]) for mass,ws in quotient_records)/Dquot
        if Zprev:
            alpha=sum(mass*math.prod(ws[:n-1])*(1-ws[n-1])
                      for mass,ws in quotient_records)/(Dquot*Zprev)
            ck(Znow/Zprev==1-alpha)
            ck(0<=alpha<=1)
            prod_loss*=1-alpha
            alphas.append(str(alpha))
        else:
            ck(Znow==0)
        Zprev=Znow
    ck(Zprev==Abound/Dquot)
    ck(prod_loss==Zprev)
    orbit_cases.append({'K':K,'bias':str(Nquot/Dquot),
                        'absolute_survival':str(Zprev),'alphas':alphas})

# RC3 correlated good-event regression and source-tilted occupation.
p=q=F(1,2)
latent=[]
for K in [1,2,4,8,16,38]:
    true=(1-p)+p*q**K
    false_product=(1-p*(1-q))**K
    ck(true>=false_product)
    if K>1:ck(true>false_product)
    telescoped=F(1)
    for j in range(1,K+1):
        psurv=p*q**(j-1)/((1-p)+p*q**(j-1))
        telescoped *= 1-psurv*(1-q)
    ck(telescoped==true)
    latent.append({'K':K,'actual':str(true),'false_marginal_product':str(false_product)})

slack=F(1,200000)
survival=F(3,4)**38
ck(survival+slack < F(1,40000))
ck(F(3,4)**37 < F(1,40000))

# High precision diagnostics. Deliberately not called interval certificates.
mp.mp.dps=80
def he(t):
    return mp.fsum(mp.mpf(d*d)*mp.exp(-mp.mpf(d*d-1)*t/2)
                   for d in range(1,401,2))
def specmean(t):
    return mp.fsum(mp.mpf(d*d)*mp.mpf(d*d-1)/2*
                   mp.exp(-mp.mpf(d*d-1)*t/2)
                   for d in range(1,401,2))/he(t)
tc=mp.findroot(lambda t:specmean(t)-mp.mpf(3)/2,(mp.mpf('.67'),mp.mpf('.71')))
opt=[]
for t in map(mp.mpf,['0.01','0.1','0.5','0.6666666666666667','1','2']):
    s=max(mp.mpf(0),t-tc)
    val=mp.exp(-mp.mpf(3)*s/2)*he(t-s)/he(t)
    opt.append({'t':str(t),'s_opt':mp.nstr(s,35),'one_coordinate_bound':mp.nstr(val,35)})

out={'base':'46e71df7fa4911b84a6ff346eccd738662285e98',
     'exact_assertions':assertions,
     'RC1':{'exp_8_over_3_upper':str(ehi),'rational_cutoff':'2/3'},
     'RC2':{'SU2_odd_test_correlation':str(corr),'haar_rate':'1/8',
            'gaussian_correlation_squared_cases':gaussian_cases},
     'RC3':{'orbit_cases':orbit_cases,'common_latent_control':latent,
            '38_stack_survival':str(survival),'prefix_slack':str(slack),
            'total_budget':str(survival+slack),'target':'1/40000'},
     'NUMERICAL_DIAGNOSTIC':{'tc':mp.nstr(tc,65),'optimized_splits':opt,
                            'series_dimensions':'odd d<=399; diagnostic only'},
     'scope':'Exact rational/algebraic controls; no actual Wilson bridge occupation, production MC, Lean or external review.'}
print(json.dumps(out,indent=2,sort_keys=True))
