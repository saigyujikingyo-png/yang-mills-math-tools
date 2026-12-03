"""Rational, outward interval bounds for the two fixed radial trials. No chain data."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import json

ONE=F(1)
EP=10**24
BETA=(F(2),F('2.299188'),F('2.510363'))

def root(x):
    assert x>=0
    n=isqrt(x.numerator*EP**2//x.denominator)
    assert F(n,EP)**2<=x<F(n+1,EP)**2
    return F(n+1,EP)

def upper(x,k=10):
    t=10**k
    a=-(-x*t//1)
    return str(a//t)+'.'+str(a%t).zfill(k)

def lower(x,k=10):
    t=10**k
    a=x*t//1
    return str(a//t)+'.'+str(a%t).zfill(k)

@lru_cache(None)
def ratio(x,n=1):
    """Enclose I_(n+1)(x)/I_n(x) by interval continued fraction."""
    assert 0<x<=72 and 1<=n<=36
    lo,hi=0,EP
    a,b=x.numerator,x.denominator
    for j in range(160,n-1,-1):
        d=2*(j+1)*b*EP
        lo,hi=a*EP*EP//(d+a*hi),1+a*EP*EP//(d+a*lo)
    assert 0<lo<=hi<EP and hi-lo<2048
    return F(lo,EP),F(hi,EP)

def lam(x,mode):
    mu=1-3/(2*x)
    v=mu if not mode else max(mu,F(68,157))
    return v*x/(x+2)

def rect(l,b,new):
    """Upper endpoints q, mixed root, bent and opposite, lower endpoint D."""
    assert 2<=l<=b<=12
    h=1/(root(144*b*b+25)-2) if new else F(0)
    c=3*(1+h)
    z=2*c/(9*b)
    q=root(1+z*z)-z
    assert F(2,3)<q<1
    if new:
        v=ratio(l)[0]
        ru=ratio(6*b)[1]
        s=1-2*ratio(6*b)[0]/(3*b)
        w=7*b*q/(2*c+7*b*q)
        mix=root(w*(1+2*s**3)/3)
        inv=1/(10*q+2*mix)+1/(12*q)+1/(10*q)
        I=b*(q/2+1/(4*inv))
        opp=min(ru*ru,q*root((1+3*s)/4))
    else:
        # Replay the published choice of four equal spatial weights.
        v=max(1-3/(2*l),F(68,157))
        ru=1-1/(4*b)+1/(32*b*b)
        mix=ONE
        I=b*(3*q-100*q*q/(60*q+4))
        opp=ru*ru
    bent=min(root(I/(c+I)),ru*ru)
    dp=c/(c+4*b*(v+q)/3)
    assert v+q>1 and dp>0
    cols=[]
    for mode in [0,1]:
        lm,lp=lam(l,mode),lam(b,mode)
        assert F(1,8)<=lm<=lp<1
        G=8*b*(2-dp-2*lm*v+lp*lp-(v*v if new else 0))
        if not new:
            G=min(G,b*(8*(1-2*lm*v+lp*lp)+16*(1-v*v)-12*c/(c+8*b*q/3)))
        assert G>0
        diag=G+16*lp*lp+48+128/l+128/l**2
        cross=ru*G+16*lp*lp+32*bent+16*opp+128*q/l+128/l**2
        cols.extend((diag,cross,diag+cross,2*cross))
    return cols,(q,mix,bent,opp,v,v*v,dp)

def six(beta,B,L):
    J=B/beta**2
    lo,hi=0,10**18
    while hi-lo>1:
        j=(lo+hi)//2
        y=F(j,10**18)
        if y*(J+y)<=L**2:lo=j
        else:hi=j
    y=F(lo,10**18)
    t=F(hi,10**18)
    assert y*(J+y)<=L**2<t*(J+t)
    return lower(y,18)

def intervals():
    # Closed contiguous partition, with extra resolution near the endpoint 2.
    last=F(2)
    for p,e,d in [(2,3,2000),(3,5,200),(5,12,80)]:
        for a in range(d*p,d*e):
            l,b=F(a,d),F(a+1,d)
            assert last==l
            last=b
            yield l,b
    assert last==12

def calc():
    out={}
    for new,key in [(False,'upstream'),(True,'strengthened')]:
        mx=[(F(0),F(0))]*8
        count=0
        for l,b in intervals():
            vals,_=rect(l,b,new)
            mx=[max(u,(v,l)) for u,v in zip(mx,vals)]
            count+=1
        tail=112+F(128,12)+F(128,144)
        # For the old tail combine -98/(b+2)+92/b <= 184/(12*14)
        # and use b>=12. No monotonicity of their difference is needed.
        if not new:
            tail=136+F(184,12*14)+F(128,144)-F(108*12,9+8*12)
        targets=([164,125,289,250]*2 if new else
                 [167,F(263,2),299,263,167,F(263,2),298,263])
        assert all(max(a,tail*(1 if i%4<2 else 2))<targets[i] for i,(a,_) in enumerate(mx)),mx
        out[key]=dict(intervals=count,tail=str(tail),maxima=[upper(t[0]) for t in mx],
                      left=[str(t[1]) for t in mx],points=[])
        for b in BETA:
            z,t=rect(b,b,new)
            p=dict(beta=str(b),upper=[upper(i) for i in z],geometry_upper=[upper(i) for i in t[:4]],
                   lower=[lower(i) for i in t[4:]])
            if b!=2:
                R=6*b
                h=1/(root(4*R*R+25)-2)
                s=(1-3/(2*R))/R
                L=F(lower(2*h*(2*s+3*h*s),12))
                p.update(L=str(L),heat=six(b,F(upper(z[5])),L))
            out[key]['points'].append(p)
    return out

if __name__=='__main__':
    print(json.dumps(calc(),indent=2))
