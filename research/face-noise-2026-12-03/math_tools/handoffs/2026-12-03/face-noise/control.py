"""Finite exact checks and a separate floating quadrature for radial observations."""
from fractions import Fraction as Q
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path
import json
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def mul(a,b):
    v=(1 if a*b>0 else -1)
    a,b=abs(a)-1,abs(b)-1
    if not a or not b:return v*(a+b+1)
    if a==b:return -v
    return v*(7-a-b)*(1 if (b-a)%3==1 else -1)


def tensor():
    t = {}
    for a,b,c,d in product(range(1,5),repeat=4):
        h=mul(mul(a,b),mul(c,d))
        t[a,b,c,d]=h if abs(h)==1 else 0
    assert sum(x*x for x in t.values())==64
    # The uniform quaternion basis matches the Haar second moments used here.
    for a,b,c,d in t:
        v=mul(mul(a,b),c)
        inv=v if abs(v)==1 else -v
        assert t[a,b,c,d]==(inv//d if abs(inv)==d else 0)
    coeff=Q(sum(x*x for x in t.values()),8*64**2*4**4)
    assert coeff==Q(1,131072)
    return str(coeff)


def cycles(n):
    steps=tuple(product(range(3),(-1,1)))
    count=winding=0
    for path in product(steps,repeat=4):
        p=[0]*3
        seen=set()
        for i,sign in path:
            u=tuple(x%n for x in p)
            if u in seen:break
            seen.add(u)
            p[i]+=sign
        else:
            if all(x%n==0 for x in p):
                count+=1
                winding+=int(any(p))
    assert count-winding==24 and winding==(6 if n==4 else 0)
    return [n,2*count*n**3//8,2*winding*n**3//8]


def cut(n,beta):
    M=6*n**3
    # exp(t) <= 1/(1-t), 0<=t<1. Weak end theta <= 1/64.
    j=1
    while True:
        l=Q(1,2**j)
        t=l*l/2
        D=t/(1-t)
        if 40*D<1:
            V=M*40**3*D**4/(1-40*D)
            if V<1 and V/(1-V)<=Q(1,64**2):break
        j+=1
    k=0
    while 2**k<=6*beta or 18*M*beta**2/(2**k-6*beta)>Q(1,10**6):
        k+=1
    B=18*M*beta**2/(2**k-6*beta)
    assert 0<=B<=Q(1,10**6)
    return [n,str(beta),j,k,str(V/(1-V)),str(B)]


def zfun(t):
    a=b=c=0.
    term=1.
    for i in range(64):
        a+=term
        b+=term/(2*i+4)
        c+=term/(2*i+4)/(2*i+6)
        term*=t*t/(4*(i+1)*(i+2))
    v=t*b/a
    return a,v,b/a+t*t*c/a-v*v


def radial(r,tau):
    # For p,q=1±tau P, first angular integral uses the exact S^3 marginal.
    K=40
    mu=[(cos(pi*j/(K+1))**2,2*sin(pi*j/(K+1))**2/(K+1)) for j in range(1,K+1)]
    zr,ar,dar=zfun(r)
    b=tau*ar**3
    def read(s):
        zs,az,daz=zfun(s)
        h,k=0.,0.
        for u,w in mu:
            v=sqrt(1-(b*az)**2*u)
            h+=v*w
            k+=4*b*b*(daz**2*u+(az/s if s else .25)**2*(1-u))*w/v**3
        return h,k,zs
    a=read(r)[0]
    # Derivative of all four radii simultaneously.
    direct=sum(4*tau*tau*ar**7*dar*u*w/sqrt(1-(tau*ar**4)**2*u) for u,w in mu)/a
    N=768
    low=high=exact=0.
    for j in range(N+1):
        s=r*j/N
        h,k,zs=read(s)
        w=(1 if j==0 or j==N else (2 if j%2==0 else 4))*r/(3*N)
        low+=w*(s/r)**3*(zs/zr)**2*k/h
        high+=w*(s/r)**3*(zs/zr)*k/h
        exact+=w*(s/r)**3*(zs/zr)**2*k/a
    assert 0<low<direct<high and abs(exact/direct-1)<1.e-8
    return [r,tau,*[float('%.10g'%x) for x in (low,direct,exact,high)]]


def swap():
    from math import isqrt
    p=[Q(j*j,91) for j in range(1,7)]
    q=p[::-1]
    def rt(t):
        x=Q(isqrt(t.numerator),isqrt(t.denominator))
        assert x*x==t
        return x
    def f(i,j):return (i-j)**2+1
    a=sum(rt(x*y) for x,y in zip(p,q))
    obs=sum(p[i]*q[j]*2*f(i,j)/(1+rt(p[i]*q[j]/(q[i]*p[j]))) for i,j in product(range(6),repeat=2))
    targ=sum(rt(p[i]*q[i]*p[j]*q[j])*f(i,j) for i,j in product(range(6),repeat=2))
    assert obs==targ and a<1
    return [str(a),str(obs)]


def heat_test():
    # Unfixed axes on two unconditioned spatial slices. T = log(1e9 M b)/24.
    assert 750**4 < 384*10**9
    assert Q(40**3*5**4,10**9)/(1-Q(4,15))==Q(3,55)
    assert Q(3,52)<Q(1,16)
    out=[]
    # K=2^(6j), tau=1/2, attenuation 2^(-2j); Chebyshev sign error.
    for j in (4,8,12,16,20):
        K=2**(6*j)
        amp=Q(1,2**(2*j+1))
        err=16/(K*amp**2)
        assert err==Q(64,4**j)
        out.append([j,str(err)])
    return out


def data():
    import kl_check
    return dict(heat=heat_test(),middle=kl_check.check(zfun),four_cycle=tensor(),linked_cycles=[cycles(i) for i in (4,5,6,12)],
                cutoff=[cut(n,Q(b)) for n in (4,6,12,128) for b in ('2.299188','2.510363')],
                symmetric_swap=swap(),radial=[radial(r,t) for t in (.25,.875) for r in (.5,1,2,4,8)])


if __name__=='__main__':
    print(json.dumps(data(),indent=2))

