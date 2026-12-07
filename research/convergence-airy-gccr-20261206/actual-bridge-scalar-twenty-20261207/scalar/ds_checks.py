#!/usr/bin/env python3
"""Exact rational verification of DS1--DS5. No floating-point assertion gates."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json, hashlib

ROOT=Path(__file__).resolve().parent
COUNT=0
def check(q):
    global COUNT
    assert q
    COUNT+=1
def add(a,b):
    c=[F(0)]*max(len(a),len(b))
    for i,v in enumerate(a): c[i]+=v
    for i,v in enumerate(b): c[i]+=v
    return c
def scale(a,s): return [s*v for v in a]
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def deriv(a): return [i*a[i] for i in range(1,len(a))] or [F(0)]
def gen(a,h):
    d=deriv(a)
    return add(mul([1,0,-1],deriv(d)),mul([h,-3,-h],d))
def haar(n): return F(comb(n,n//2),4**(n//2)*(n//2+1)) if n%2==0 else F(0)
def integral(p): return sum((x*haar(i) for i,x in enumerate(p)),F(0))
def psd_cholesky(a):
    a=[r[:] for r in a]
    for i in range(len(a)):
        check(a[i][i]>0)
        for j in range(i+1,len(a)):
            for k in range(j,len(a)):
                a[k][j]-=a[k][i]*a[j][i]/a[i][i]
                a[j][k]=a[k][j]

# DS1: polynomial score equations and all finite Gram tests retain arbitrary class priors.
for theta in [F(1,7),F(1,2),F(6,7)]:
    for s,prior in [(1,theta),(-1,1-theta)]:
        c=F(2,3)
        for n in range(1,13):
            f=[F(0)]*n+[F(1)]
            base=gen(f,0)
            identity=add(mul([1,s*c],base),scale(mul([1,0,-1],deriv(f)),s*c))
            check(prior*integral(identity)==0)
        gram=[[prior*(haar(i+j)+s*c*haar(i+j+1)) for j in range(6)] for i in range(6)]
        psd_cholesky(gram)
    check(2*theta-1 in [F(-5,7),F(0),F(5,7)])

# DS2: original positive table and source rescaling; bounded anchors recover exact masses.
w0=[F(1),F(7),F(2),F(3)]
w1=[F(4),F(1),F(5),F(2)]
def anchors(v0,v1):
    z0,z1=sum(v0),sum(v1)
    hh=sum(x*y/(x+y) for x,y in zip(v0,v1))
    a0,a1=hh/z0,hh/z1
    check(a0/a1==z1/z0)
    check((a1-a0)/(a1+a0)==(z0-z1)/(z0+z1))
    check(z0/(z0+z1)*a0-z1/(z0+z1)*a1==0)
    return hh,a0,a1
H,a0,a1=anchors(w0,w1)
for lam in [F(1,100),F(3),F(100)]: anchors(w0,[lam*x for x in w1])

# DS3: exact conditional variance remainder and prior non-erasure.
k0=[w0[0]+w0[1],w0[2]+w0[3]]
k1=[w1[0]+w1[1],w1[2]+w1[3]]
HR,b0,b1=anchors(k0,k1)
rem=F(0)
for i in range(2):
    K=k0[i]+k1[i]; pbar=k1[i]/K
    rem+=sum((w0[j]+w1[j])*(w1[j]/(w0[j]+w1[j])-pbar)**2 for j in [2*i,2*i+1])
check(HR-H==rem);check(rem>0);check(b0/a0==b1/a1==HR/H)
Z=sum(w0)+sum(w1)
check(HR/Z<=sum(w0)*sum(w1)/Z**2)
for lam in [F(1,100),F(3),F(100)]:
    hh,c0,c1=anchors(w0,[lam*x for x in w0])
    check((c1-c0)/(c1+c0)==(1-lam)/(1+lam))

# DS4: exact interval propagation.
def bias_interval(a,b):
    l0,u0=a;l1,u1=b
    check(0<l0<=u0);check(0<l1<=u1)
    return (l1-u0)/(l1+u0),(u1-l0)/(u1+l0)
def rel_interval(c,d):
    check(c>0 and 0<=d<1)
    return c/(1+d),c/(1-d)
for scale0 in [F(1),F(1,10**30)]:
    c0,c1=scale0*F(2,7),scale0*F(3,7)
    lo,hi=bias_interval(rel_interval(c0,F(1,1000)),rel_interval(c1,F(1,1000)))
    check(lo<=F(1,5)<=hi)
    check(hi-lo<F(1,500))

# DS5: convert an arbitrary rational candidate into a pointwise relative certificate.
def power_to_bernstein_on_minus_one_one(p):
    n=len(p)-1
    # x=2t-1, with exact power coefficients in t.
    q=[sum((p[k]*comb(k,i)*2**i*(-1)**(k-i) for k in range(i,n+1)),F(0)) for i in range(n+1)]
    return [sum((q[i]*F(comb(j,i),comb(n,i)) for i in range(j+1)),F(0)) for j in range(n+1)]
def bisect(b):
    row=b[:];left=[row[0]];right=[row[-1]]
    while len(row)>1:
        row=[(row[i]+row[i+1])/2 for i in range(len(row)-1)]
        left.append(row[0]);right.append(row[-1])
    return left,list(reversed(right))
def enclosure(p,levels=4):
    cells=[power_to_bernstein_on_minus_one_one(p)]
    for _ in range(levels): cells=[u for b in cells for u in bisect(b)]
    return min(min(x) for x in cells),max(max(x) for x in cells)
def exp_tail(n,r=F(2)):
    check(r<F(n+2))
    return r**(n+1)/factorial(n+1)/(1-r/F(n+2))
candidate=json.loads((ROOT/'poisson_candidate.json').read_text())
cert=[]
for item in candidate['sectors']:
    h,sign=item['h'],item['sign']
    f=[F(x) for x in item['f_power']];c=F(item['c'])
    check(h in [4,6] and (h,sign) in [(6,1),(4,-1)])
    g=add([c],gen(f,h))
    n=32
    e=[F((2*sign)**k,factorial(k)) for k in range(n+1)]
    residual=add([1],scale(mul(add([1],e),g),-1))
    lo,hi=enclosure(residual)
    glo,ghi=enclosure(g)
    err=exp_tail(n)*max(abs(glo),abs(ghi))
    delta=max(abs(lo),abs(hi))+err
    check(delta<F(1,10**8))
    interval=rel_interval(c,delta)
    cert.append({'h':h,'c':str(c),'delta':str(delta),'delta_decimal':format(float(delta),'.12g'),'expectation_interval':[str(v) for v in interval],'expectation_decimal':[format(float(v),'.15g') for v in interval]})
I0=tuple(F(v) for v in cert[0]['expectation_interval'])
I1=tuple(F(v) for v in cert[1]['expectation_interval'])
B=bias_interval(I0,I1)
check(B[0]>F(3,5));check(B[1]-B[0]<F(1,10**8))
check(F('0.61466230202218')<B[0])
check(B[1]<F('0.61466230202266'))

# Independent rational positive-series enclosure of actual SU(2) one-link partition functions.
def z4_bound(h,n=48):
    terms=[F(h*h,4)**k/(factorial(k)*factorial(k+1)) for k in range(n+1)]
    total=sum(terms)
    q=F(h*h,4*(n+2)*(n+3))
    next_term=terms[-1]*F(h*h,4*(n+1)*(n+2))
    check(0<=q<1)
    return total,total+next_term/(1-q)
Z6,Z4=z4_bound(6),z4_bound(4)
direct=((Z6[0]-Z4[1])/(Z6[0]+Z4[1]),(Z6[1]-Z4[0])/(Z6[1]+Z4[0]))
check(B[0]<=direct[0]<=direct[1]<=B[1])
out={'status':'PASS','exact_rational_assertions':COUNT,'cycles':['DS1','DS2','DS3','DS4','DS5'],'actual_private_faces':6,'beta':1,'source':'exp(5x)','certificate':cert,'conditional_bias_interval':[str(v) for v in B],'conditional_bias_decimal':[format(float(v),'.15g') for v in B],'independent_partition_bias_decimal':[format(float(v),'.15g') for v in direct],'DS3_overlap_gain':str(HR/H),'candidate_sha256':hashlib.sha256((ROOT/'poisson_candidate.json').read_bytes()).hexdigest(),'scope':'actual fixed-exterior six-staple conditional law; no global twist or physical-gap claim'}
(ROOT/'DS-CHECKS.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({k:v for k,v in out.items() if k not in ['certificate','conditional_bias_interval']},indent=2))
