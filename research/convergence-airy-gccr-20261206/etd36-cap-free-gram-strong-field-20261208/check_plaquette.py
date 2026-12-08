"""Exact rational positive polynomial transfer on an open spatial square (2+1D SU2).
Full gauge-invariant Hilbert space is the class functions of one holonomy.
No claim about a 4D periodic lattice or its continuum limit.
"""
from fractions import Fraction as F
from math import factorial
import json

def coeff(beta,J):
    # coefficients of characters chi_(n+1) in sum_k beta^k(1+t)^k/k!, t=chi_2/2
    c=[F(0)]*(J+1); a=[F(1)]+[F(0)]*J
    for k in range(J+1):
        w=beta**k/factorial(k)
        c=[x+w*y for x,y in zip(c,a)]
        if k<J:
            a=[a[n]+(a[n-1] if n else 0)/2+(a[n+1] if n<J else 0)/2 for n in range(J+1)]
    return c

def tail(beta,J):
    mu=2*beta
    assert mu<J+2
    return mu**(J+1)/factorial(J+1)/(1-mu/(J+2))

def gram(beta,J,L):
    c=coeff(beta,J); b=[x/(i+1) for i,x in enumerate(c)]
    # magnetic polynomial only; sqrt multiplication kept as a feature, so Gram is rational
    a=coeff(beta,L)+[F(0)]*max(0,2*J-L)
    G=[[sum(a[k] for k in range(abs(i-j),i+j+1,2)) for j in range(J+1)] for i in range(J+1)]
    return [[b[i]**2*G[i][j]*b[j]**2 for j in range(J+1)] for i in range(J+1)]

def inertia_above(A,x):
    # Exact no-pivot symmetric LDL. At a zero pivot the caller retries.
    B=[row.copy() for row in A]; n=len(B);pos=0
    for i in range(n):
        d=B[i][i]-x
        if not d:raise ZeroDivisionError('zero pivot')
        pos+=d>0
        for j in range(i+1,n):
            v=B[j][i]/d
            for k in range(j,n):
                B[k][j]-=v*B[k][i]
    return pos

def bisect(A,j,steps=25):
    lo=F(0);hi=max(sum(abs(z) for z in row) for row in A)
    for _ in range(steps):
        mid=(lo+hi)/2
        try:count=inertia_above(A,mid)
        except ZeroDivisionError:
            mid=(2*lo+hi)/3;count=inertia_above(A,mid)
        if count>=j:lo=mid
        else:hi=mid
    return lo,hi

# General positive kernel relative approximation => normalized ratios at one step within delta
# if eigenvalue monotonicity holds. With magnetic multiplication, use only norm perturbation;
# upper q <= q_poly + delta; lower q >= kappa*q_poly-delta (conservative).
rows=[]
for beta,J in [(F(1,2),10),(F(1),13),(F(2),19)]:
    A=gram(beta,J,J);r=tail(beta,J);kappa=(1-r)**5;delta=1-kappa
    l0,u0=bisect(A,1);l1,u1=bisect(A,2)
    assert l0>0
    qlo=max(F(0),kappa*l1/u0-delta);qhi=min(F(1),u1/l0+delta)
    assert qhi<1
    # exact rational bounds; write decimal conservative enclosure (outward rounding)
    n=10**8
    low=(qlo*n).__floor__();high=(qhi*n).__ceil__()
    rows.append(dict(beta=float(beta),degree=J,rank=J+1,relative_error_bound=float(delta),q_lower=low/n,q_upper=high/n,
                     exact_enclosure_scaled=[low,high],scale=n))
print(json.dumps({'status':'PASS','rows':rows},indent=2))
