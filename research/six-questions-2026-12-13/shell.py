"""Same-source spin two window. Rational polynomial and matrix comparisons."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import argparse
import json
from functools import lru_cache
from spectrum import require,rat,outward
from muntz import inv,exact_inverse,ep,scale

class Poly(tuple):
    def __new__(cls,p=0):
        if isinstance(p,(int,F)): p=[p]
        return tuple.__new__(cls,map(F,p))
    def __add__(self,other):
        y=Poly(other)
        a=[F(0)]*max(len(self),len(y))
        for v in (self,y):
            for i,t in enumerate(v):a[i]+=t
        return Poly(a)
    __radd__=__add__
    def __neg__(self):return Poly(-t for t in self)
    def __sub__(self,o):return self+(-Poly(o))
    def __rsub__(self,o):return Poly(o)+(-self)
    def __mul__(self,o):
        y=Poly(o)
        a=[F(0)]*(len(self)+len(y)-1)
        for i,x in enumerate(self):
            if x:
                for j,t in enumerate(y):a[i+j]+=x*t
        return Poly(a)
    __rmul__=__mul__
    def __truediv__(self,k):return self*F(1,k)
    def __pow__(self,k):
        require(isinstance(k,int) and k>=0,"power")
        z=Poly(1)
        for _ in range(k):z=z*self
        return z
    def at(self,t):
        x=F(0)
        for a in reversed(self):x=x*t+a
        return x

def positive(p):
    d=len(p)-1
    # Power to Bernstein, followed by exact de Casteljau subdivision.
    v=[sum(p[i]*F(comb(k,i),comb(d,i)) for i in range(k+1)) for k in range(d+1)]
    def test(v,n):
        if min(v)>0:return 1
        require(n>0,"Bernstein failure")
        l,r=[v[0]],[v[-1]]
        while len(v)>1:
            v=[(x+y)/2 for x,y in zip(v,v[1:])]
            l.append(v[0])
            r.append(v[-1])
        return test(l,n-1)+test(list(reversed(r)),n-1)
    return test(v,15)

def I(z,k,K=16,lower=False):
    y=1-z*z
    if k==0:
        # I0=(z-y atanh(z))/2 and y=1-z^2. The omitted y-weighted tail
        # of atanh is at most z^(2K+3)/(2K+3).
        v=sum(z**(2*j+1)/(2*j+1) for j in range(K+1))
        return (z-y*v-(z**(2*K+3)/(2*K+3) if lower else 0))/2
    if k==1:return z**3/3
    return (z**3+(k-1)*y*I(z,k-2,K,lower))/(k+2)

def moments(z,k,lower=False):
    y=1-z*z
    return 6*(I(z,4+k,lower=lower)+11*y*I(z,2+k,lower=lower)/2+
              19*y*y*I(z,k,lower=lower)/4)

@lru_cache(maxsize=1)
def bernstein():
    z=Poly([0,1])
    M=moments(z,0)
    M2=M-moments(z,1)/6+moments(z,2)/72
    z0=F(187,250)
    m0=moments(z0,0,True)
    require(m0>F(3247,1000),"lower")
    certify1=positive(F(4059,1250)-M)
    certify2=positive(F(281,100)-M2)
    r=F(200,201)**2
    V=(1-r)*(1+11*r/2+19*r*r/4)**2
    require(V>1 and F(201,200)**6<F(1031,1000),"support")
    return dict(upper=F(4059,1250),lower=m0,cut=F(201,200),V=V,
                upper_one_sixth=F(281,100),leaves=[certify1,certify2])

def sheet(times,b,l=None,bits=400,direction_upper=None,**kw):
    require(not set(kw)-{'steps','power'},"unknown keys")
    t=list(map(rat,times))
    require(1<=len(t)<=20 and len(set(t))==len(t) and 0<min(t)<=max(t)<=100,"nodes")
    l=min(t) if l is None else rat(l)
    b=rat(b)
    require(0<l<=min(t) and 0<b<=100 and type(bits)==int and 120<=bits<=3000,"input")
    const=bernstein()
    d=const['cut']
    H=exact_inverse(t,d*b,5)
    w={}
    for i,x in enumerate(t):
        for j,y in enumerate(t):
            w[x+y]=w.get(x+y,F(0))+H[i][j]
    E=[scale(ep(d*b*y,bits),q) for y,q in w.items()]
    lo,hi=[sum(v[i] for v in E)*120 for i in (0,1)]
    H0=inv([[1/(x+y)**6 for y in t] for x in t])
    k=sum(map(sum,H0))
    sigma=k*b**6/720
    require(0<k<=hi and lo>0,"not enough bits")
    N=const['upper'] if 2*l*b<F(1,6) else const['upper_one_sixth']
    chop=N*b**6*hi/720
    fast=None if d**6*sigma>=1 else N*sigma/(1-d**6*sigma)
    res=dict(t=t,b=b,l=l,A=2*sum(t),k=k,sigma=sigma,
             shell_upper=N,bound_tail=chop,bound_simple=fast)
    res['coefficient']=min(chop,fast) if fast is not None else chop
    if direction_upper is not None:
        q=rat(direction_upper)
        require(q>=0,"negative bound")
        res['weight_upper']=min(1,res['coefficient']*q)
    return res

def audit():
    ref=sheet([1,F(3,2),2],F(1,12),direction_upper="1/200")
    require(ref['weight_upper']<F(154,10**9),"example")
    A=[]
    for b in (F(1,15),F(1,8),F(1,4),F(2,3)):
        for n in (1,2,3,6,8,12):
            t=[1+F(k,n) for k in range(1,n+1)]
            res=sheet(t,b,l=1)
            require(res['k']<=res['A']**6,"tensor")
            if res['sigma']<F(1,2):
                require(res['bound_tail']<=res['bound_simple']+F(1,10**20),"tail")
            A.append({k:v for k,v in res.items() if k in
                      ['A','b','coefficient','sigma','bound_simple','bound_tail']})
    return dict(poly=bernstein(),tables=A,example=ref,
        note="Shear shell upper multiplier only. 1/200 is an assumption for illustration.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layer",type=Path,help="same input as layer-example.json, full spin two and scalar cone")
    opts=p.parse_args()
    z=sheet(**json.loads(opts.layer.read_text())) if opts.layer else audit()
    print(json.dumps(outward(z),indent=2,sort_keys=True))
