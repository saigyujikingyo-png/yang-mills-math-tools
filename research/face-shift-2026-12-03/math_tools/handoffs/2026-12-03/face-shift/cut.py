"""Exact one-sided validation after a floating search. The output eta still multiplies B."""
from fractions import Fraction as F
from math import ceil,log,exp
from functools import lru_cache
import json
import argparse
import importlib.util
from pathlib import Path

here=Path(__file__).resolve().parent
def upstream(M,beta,eps):
    spec=importlib.util.spec_from_file_location('published',here.parent/'face-polynomial'/'control.py')
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.cutoff(M,beta,eps)

def up(x,scale):
    return F(-(-(x.numerator*scale)//x.denominator),scale)

def exp_up(x,scale):
    assert x>=0
    n=0
    while x>1:
        x/=2;n+=1
    v=F(1);term=F(1)
    for k in range(1,27):
        term*=x/k;v+=term
    v=up(v+term*x/27/(1-x/28),scale)
    for _ in range(n):v=up(v*v,scale)
    return v

def cost(r,m):
    f=lambda k:(r**k+r**(-k))/2-1
    if m==1:return 3*f(1)
    if m<4:return 3*f(1)+(f(m)-m*f(1))/(2*m)
    return 3*f(1)+(f(4)-4*f(1))*min(m-1,12)/24

def tail(r,K):
    return r**(-K-1)*(K+2+(K+3)/r+2/(r*(r-1)))

@lru_cache(None)
def grid(m):
    return tuple((j/20,log(j/20),cost(j/20,m)) for j in range(21,801))

def radii(K,beta):
    out=[]
    for m in range(1,14):
        r,_,_=min(grid(m),key=lambda p:2*beta*p[2]-(K+1)*p[1]+log(K+2+(K+3)/p[0]+2/(p[0]*(p[0]-1))))
        out.append(F(round(20*r),20))
    return out

def quick(K,M,beta,eps,flat):
    rs=radii(K,beta)
    if flat:rs=[rs[-1]]*13
    total=0.
    for m,r in enumerate(rs,1):
        r=float(r)
        l=2*beta*cost(r,13 if flat else m)-(K+1)*log(r)+log(K+2+(K+3)/r+2/(r*(r-1)))
        if l>=0:return False
        u=exp(l)
        if m==13 and 48*u>=1:return False
        total+=M*(48**(m-1))*u**m/(1-48*u if m==13 else 1.)
        if total>eps:return False
    return total<=eps/(1+eps)

def validate(K,M,beta,eps,rs,flat=False):
    assert isinstance(K,int) and K>=0 and isinstance(M,int) and M>=1
    assert beta>=0 and 0<eps<1 and len(rs)==13 and min(rs)>1
    scale=10**(50+len(str(M))+len(str(eps.denominator)))
    total=F(0)
    costs=[]
    for m,r in enumerate(rs,1):
        a=2*beta*cost(r,13 if flat else m)
        u=up(tail(r,K)*exp_up(a,scale),scale)
        if m==13 and 48*u>=1:return None
        z=M*48**(m-1)*u**m/(1-48*u if m==13 else 1)
        total+=z
        costs.append(ceil(10**12*z/eps))
        if total>=1:return None
    error=total/(1-total)
    if error>eps:return None
    return dict(degree=K,radii=list(map(str,rs)),parts_ceil_1e12=costs,ratio_ceil_1e12=ceil(error/eps*10**12))

def choose(M,beta,eps,flat=False):
    assert M>=1 and beta>=0 and 0<eps<1
    if not 1e-90<float(eps)<1 or float(beta)>1000 or M>10**60:raise ValueError('search range')
    lo,hi=-1,1
    while not quick(hi,M,float(beta),float(eps),flat):lo,hi=hi,2*hi
    while hi-lo>1:
        mid=(lo+hi)//2
        if quick(mid,M,float(beta),float(eps),flat):hi=mid
        else:lo=mid
    for K in range(hi,hi+6):
        rs=radii(K,float(beta))
        result=validate(K,M,beta,eps,[rs[-1]]*13 if flat else rs,flat)
        if result:return result
    raise ArithmeticError('no certified degree near the float suggestion')

def report(M,beta,eps):
    a=upstream(M,beta,eps)
    return dict(M=M,beta=str(beta),eps=str(eps),published_J=a[3],published_degree=2*a[3],
                uniform=choose(M,beta,eps,True),clusters=choose(M,beta,eps))

def table():
    return [report(6*n**3,F(beta),F(1,10**6)) for n in (4,6,12,64,1024) for beta in ('2.299188','2.510363')]

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bound',nargs=3,metavar=('M','BETA','EPS'))
    a=p.parse_args()
    if a.bound:
        M,b,e=a.bound;out=report(int(M),F(b),F(e))
    else:
        out=table()
    print(json.dumps(out,indent=2,sort_keys=True))
