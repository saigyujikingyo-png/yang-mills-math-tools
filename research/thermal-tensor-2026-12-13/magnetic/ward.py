"""Exact second-variation checks and inverse biharmonic prices.

The Wilson test uses a magnetic loop at fixed ends, with arbitrary
noncommuting link frames. The identity is independent of the radial
weight. The group-integrated comparison is given in FLAT.md.
"""
import json
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
from math import prod

def mul(p,q):
    w,x,y,z=p
    a,b,c,d=q
    return (w*a-x*b-y*c-z*d,w*b+x*a+y*d-z*c,w*c-x*d+y*a+z*b,w*d+x*c-y*b+z*a)

def inv(p):
    return (p[0],-p[1],-p[2],-p[3])

def add(u,v):
    return tuple(a+b for a,b in zip(u,v))

def neg(u):
    return tuple(-a for a in u)

def half(u):
    return tuple(F(a,2) for a in u)

def sub(u,v):
    return add(u,neg(v))

def bracket(x,y):
    return sub(mul(x,y),mul(y,x))

def ad(u,v):
    return mul(mul(u,v),inv(u))

Z=(0,)*4
I=(1,0,0,0)

def seed(k,base):
    return (0,)+tuple((k**3+j*k+base*j*j)%7-3 for j in range(1,4))

def unit(k):
    # A rational, noncommuting unit quaternion by Cayley.
    x=seed(k,k+1)
    w=sum(i*i for i in x[1:])
    return (F(1-w,1+w),)+tuple(F(2*i,1+w) for i in x[1:])

def word(seed0,n):
    U=[unit(seed0+j+2) for j in range(n)]
    F0=[Z]+[seed(seed0+2*j,5) for j in range(1,n)]
    G=[Z]+[seed(seed0+3*j,3) for j in range(1,n)]
    value=I
    l=r=m=comm=wrong=Z
    for j,u in enumerate(U):
        i=(j+1)%n
        assert mul(u,inv(u))==I
        f,g=F0[j],G[j]
        h,t=ad(u,F0[i]),ad(u,G[i])
        p,q=sub(h,f),sub(t,g)
        a=half(add(bracket(f,t),bracket(g,h)))
        wa=half(add(bracket(f,G[i]),bracket(g,F0[i])))
        b=half(add(mul(p,q),mul(q,p)))
        # Derivatives of exp(s p+t q) U at s=t=0.
        m=mul(add(add(m,mul(value,b)),add(mul(l,q),mul(r,p))),u)
        comm=mul(add(comm,mul(value,a)),u)
        wrong=mul(add(wrong,mul(value,wa)),u)
        l=mul(add(l,mul(value,p)),u)
        r=mul(add(r,mul(value,q)),u)
        value=mul(value,u)
    assert l==r==Z and m==comm
    return int(m!=wrong),int(m!=Z)

def solve(A):
    n=len(A)
    A=[list(map(F,v)) for v in A]
    for j in range(n):
        k=next(k for k in range(j,n) if A[k][j])
        A[j],A[k]=A[k],A[j]
        s=A[j][j]
        A[j]=[x/s for x in A[j]]
        for k in range(n):
            if k==j or not A[k][j]:
                continue
            y=A[k][j]
            A[k]=[x-y*z for x,z in zip(A[k],A[j])]
    return [v[-1] for v in A]

def green(d,L):
    sites=list(product(range(L),repeat=d))
    @lru_cache(None)
    def rep(x):
        m=x[0]
        if m==0 or 2*m==L:
            return None,0
        s=1 if m*2<L else -1
        return (min(m,L-m),)+tuple(sorted(min(i,L-i) for i in x[1:])),s
    @lru_cache(None)
    def neigh(x):
        return tuple(tuple((v+(a if i==j else 0))%L for j,v in enumerate(x))
                     for i in range(d) for a in (-1,1))
    e=(1,)+(0,)*(d-1)
    a,b=e,(L-1,)+(0,)*(d-1)
    keys=sorted({rep(x)[0] for x in sites if rep(x)[1]})
    idx={x:i for i,x in enumerate(keys)}
    A=[]
    for x in keys:
        row=[0]*(len(keys)+1)
        def acc(y,t):
            k,s=rep(y)
            if s:
                row[idx[k]]+=t*s
        acc(x,4*d*d)
        for y in neigh(x):
            acc(y,-4*d)
            for z in neigh(y):
                acc(z,1)
        if x==e:
            row[-1]=F(1,2)
        A.append(row)
    sol=solve(A)
    u={x:(s*sol[idx[k]] if s else F(0))
       for x in sites for k,s in [rep(x)]}
    def lap(v,x):
        return 2*d*v[x]-sum(v[y] for y in neigh(x))
    v={x:lap(u,x) for x in sites}
    assert all(lap(v,x)==F(int(x==a)-int(x==b),2) for x in sites)
    J=u[a]
    assert J>0 and sum(c*c for c in v.values())==J and u[b]==-J
    return dict(D=d,L=L,num=len(keys),J=str(J),exact_SU2_cost_per_site=str(1/(8*J)))

def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    rows=[word(i,n) for n in range(3,13) for i in range(14)]
    assert sum(z[0] for z in rows)>=70
    e=[(0,)+tuple(int(i==j) for i in range(3)) for j in range(3)]
    t=[bracket(a,b) for a,b in product(e,repeat=2)]
    assert all(sum(c[i]*c[j] for c in t)==8*int(i==j) for i,j in product(range(1,4),repeat=2))
    g=[green(d,L) for d in (2,3) for L in range(4,9)]
    print(json.dumps(dict(loop_rows=len(rows),wrong_transport_failures=sum(z[0] for z in rows),
                          nonzero_second=sum(z[1] for z in rows),price=g),indent=2))

if __name__=="__main__":
    main()
