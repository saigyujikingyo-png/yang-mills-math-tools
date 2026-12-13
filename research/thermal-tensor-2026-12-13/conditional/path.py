"""Rational, path-by-path tests for the thermal path on a finite state space."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from proof import vec, add, sub, mul, dot, sq, proj, comp, step
import json

BIT=(0,1)
G=10**9


def root(r):
    a,b=isqrt(r.numerator),isqrt(r.denominator)
    assert F(a*a,b*b)==r
    return F(a,b)


def unit(x):
    return ((1-x*x)/(1+x*x),2*x/(1+x*x))


def fixed(t):
    return unit(F(1,5)+t*F(2,5))


def rows(n,laws,lambdas):
    # Each K is a mixture of the identity and a conditional redraw at this index.
    out=[]
    for y in product(BIT,repeat=n):
        p,q=laws[0][y[0]],laws[n][y[-1]]
        ratio=p/q
        for i in range(1,n):
            u,v=y[i-1],y[i]
            k=lambdas[i]
            p*=k*int(u==v)+(1-k)*laws[i][v]
            q*=k*int(u==v)+(1-k)*laws[i][u]
            ratio*=laws[i][v]/laws[i][u]
        assert p>0 and q>0 and p/q==ratio
        out.append((p,q,y))
    assert sum(t[0] for t in out)==sum(t[1] for t in out)==1
    return out


def exact(n,k,enumerate_all=True):
    vs=[fixed(F(i,n)) for i in range(n+1)]
    assert all(sq(v)==1 and min(v)>0 for v in vs)
    ls=[F(0)]+[k]*(n-1)+[F(0)]
    f=[vs[0]]
    for v,l in zip(vs,ls):
        f.append(step(v,l,f[-1]))
    h=dot(vs[-1],f[-1])
    assert 0<h<=1
    if not enumerate_all:
        return h
    back=[vs[-1]]
    for v,l in reversed(list(zip(vs,ls))):
        back.insert(0,step(v,l,back[0]))
    assert f[-1]==mul(h,vs[-1]) and back[0]==mul(h,vs[0])
    law=[tuple(a*a for a in v) for v in vs]
    visited=rows(n,law,ls)
    H=L=F(0)
    for p,q,_ in visited:
        H+=root(p*q)
        L+=p/(1+root(p/q))+q/(1+root(q/p))
    assert L==H==h
    best=[mul(1/(1+h),add(i,j)) for i,j in zip(f,back)]
    test=[vs[0]]+[mul(1/(1+dot(a,b)),add(a,b)) for a,b in zip(vs,vs[1:])]+[vs[-1]]
    fee=(1-h)/(1+h)
    cap=F(0)
    for z in (best,test):
        assert z[0]==vs[0] and z[-1]==vs[-1]
        val=F(0)
        for i,(v,l) in enumerate(zip(vs,ls)):
            r=sub(z[i],step(v,l,z[i+1]))
            assert not dot(v,r)
            val+=sq(r)/(1-l*l)
            if z is test:
                x,y=sub(z[i],v),sub(z[i+1],v)
                assert not dot(v,x) and not dot(v,y)
                cap+=(sq(x)+sq(y))/(1-l)
        if z is best:
            assert fee==val
        else:
            assert fee<=val<=cap
    r,t=F(3,5),F(4,5)
    combined=h*(2*r*t)
    assert sum(root(p0*p1*p*q) for p0,p1 in ((r*r,t*t),(t*t,r*r))
               for p,q,_ in visited)==combined
    return [n,str(k),int(h*G),int(fee*G),int(cap*G),len(visited)]


def exp_path():
    seen=0
    for n in range(1,9):
        laws=[(F(4**(n-i),4**i+4**(n-i)),F(4**i,4**i+4**(n-i))) for i in range(n+1)]
        ls=[F(0)]+[F(i+1,n+2) for i in range(1,n)]+[F(0)]
        for p,q,y in rows(n,laws,ls):
            assert (p/q)**n==F(4)**(n*(n-2*sum(y)))
            seen+=1
    return seen


def directional():
    # Three nonorthogonal directions, singular global update and an idle bit.
    # Orthogonal complement of the constant vector is spanned by u and v.
    u,v=vec(1,-1,0),vec(0,1,-1)
    w=add(u,v)
    basis=[u,v,w]
    alpha=vec(F(1,4),F(1,4),F(1,2))
    tested=0
    for s,t in product(range(-3,4),repeat=2):
        x=add(mul(s,u),mul(t,v))
        parts=[mul(a,proj(b,x)) for a,b in zip(alpha,basis)]
        z=add(add(parts[0],parts[1]),parts[2])
        def cost(seq):
            return sum(sq(a)/q for a,q in zip(seq,alpha))
        j=cost(parts)
        assert j==dot(x,z)
        # Kernel of the assembly map is exactly one-dimensional.
        for y in (-2,-1,0,1,2):
            alternative=[add(a,mul(y*d,b)) for a,b,d in zip(parts,basis,(1,1,-1))]
            assert add(add(*alternative[:2]),alternative[2])==z
            assert cost(alternative)-j==y*y*sum(sq(b)/q for b,q in zip(basis,alpha))
            tested+=1
    return tested


def atan(x,n=40):
    assert n%2==0 and 0<x<1
    s=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))
    return s,s+x**(2*n+1)/(2*n+1)


def limiting():
    lo,hi=F(1,5),F(3,5)
    # ||v'||^2 is 4*(hi-lo)^2/(1+x^2)^2 on this path.
    def primitive(x):
        return [(x/(1+x*x)+a)/2 for a in atan(x)]
    a,b=primitive(lo),primitive(hi)
    r=[]
    for k in (F(0),F(1,3),F(3,4)):
        factor=2*(hi-lo)*(1+k)/(1-k)
        L,U=factor*(b[0]-a[1]),factor*(b[1]-a[0])
        assert 0<U-L<F(1,10**13)
        vals=[]
        for n in (16,32,64,128,256):
            h=exact(n,k,False)
            # Slow or exactly frozen independent spectators have no effect.
            for q in (F(0),F(999,1000),F(1)):
                idle=step(vec(3,4),q,vec(3,4))
                assert dot(idle,vec(3,4))*h/25==h
            value=n*(1-h)
            vals.append(int(value*G))
        assert all(x<y for x,y in zip(vals,vals[1:]))
        assert L*G>vals[-1]>L*G*F(95,100)
        r.append(dict(k=str(k),scaled_loss=vals,limit=[int(L*G),int(U*G)+1]))
    return r


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    tests=[exact(n,k) for n in range(1,9) for k in (F(0),F(1,3),F(3,4))]
    print(json.dumps(dict(scale=G,products=tests,forward_reverse_paths=sum(v[-1] for v in tests),
                          exp_paths=exp_path(),local_decompositions=directional(),
                          steps=[16,32,64,128,256],finite_size_checks=limiting()),indent=2))
