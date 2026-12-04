#!/usr/bin/env python3
"""Exact two-prime Jacobian determinants at a rational SU(2) field."""
import json
from functools import lru_cache
L=8
CASES=[
 (2,3,[(-2,0)],(598181,611314)),
 (3,3,[(-2,0),(-2,1),(-1,0)],(4511,502538)),
 (3,4,[(-2,0),(-2,1),(-2,2),(-1,0),(-1,1)],(727271,107418)),
 (4,4,[(-2,0),(-2,1),(-2,2),(-1,0),(-1,1),(-1,2),(0,0),(0,1)],(212257,952637)),
]
PRIMES=(1000003,1000033)

def calc(p,m,n,rects):
    def pt(x): return tuple(t%L for t in x)
    def step(x,i,s): return pt(t+(s if j==i else 0) for j,t in enumerate(x))
    def conj(a): return (a[0],*(-v%p for v in a[1:]))
    def mul(a,b):
        a0,a1,a2,a3=a; b0,b1,b2,b3=b
        return tuple(v%p for v in (a0*b0-a1*b1-a2*b2-a3*b3,
            a0*b1+a1*b0+a2*b3-a3*b2, a0*b2-a1*b3+a2*b0+a3*b1,
            a0*b3+a1*b2-a2*b1+a3*b0))
    @lru_cache(None)
    def q(x,i):
        x0,y,z=x
        s=1+x0+L*y+L*L*z+L**3*i
        r=[]
        for _ in range(3):
            s=(1664525*s+1013904223)&0xffffffff
            r.append(s%41-20)
        rr=sum(v*v for v in r)
        d=pow(1+rr,-1,p)
        a=tuple(v*d%p for v in [1-rr,*[2*v for v in r]])
        assert sum(v*v for v in a)%p==1
        return a
    active=[((x,y,0),2) for x in range(m) for y in range(n)]
    aset=set(active)
    def row(start,dirs):
        x=pt(start); factors=[]
        for d in dirs:
            i=abs(d)-1; sign=1 if d>0 else -1
            pos=x if sign>0 else step(x,i,-1)
            u=q(pos,i)
            factors.append(((pos,i),u,sign,u if sign>0 else conj(u)))
            x=step(x,i,sign)
        assert x==pt(start)
        out=[]
        for a in active:
            for j in range(1,4):
                e=tuple(1 if k==j else 0 for k in range(4)); total=0
                for l,(k,u,sign,_) in enumerate(factors):
                    if k!=a: continue
                    deriv=mul(u,e) if sign>0 else tuple(-v%p for v in mul(e,conj(u)))
                    v=(1,0,0,0)
                    for t,(_,_,_,w) in enumerate(factors):
                        v=mul(v,deriv if t==l else w)
                    total=(total+v[0])%p
                out.append(total)
        return out
    rows=[]
    for i in range(2):
        for x in range(-1,m):
            for y in range(-1,n):
                a=pt((x,y,0))
                if (a,2) in aset or (step(a,i,1),2) in aset:
                    rows.append(row(a,[i+1,3,-i-1,-3]))
    assert len(rows)==2*m*n+m+n
    rows += [row((x,y,0),[1,1,3,-1,-1,-3]) for x,y in rects]
    assert len(rows)==3*m*n and all(len(r)==len(rows) for r in rows)
    det=1
    for k in range(len(rows)):
        h=next((i for i in range(k,len(rows)) if rows[i][k]),None)
        if h is None: return 0
        if h!=k:
            rows[h],rows[k]=rows[k],rows[h]; det=-det
        pivot=rows[k][k]; det=det*pivot%p; iv=pow(pivot,-1,p)
        for i in range(k+1,len(rows)):
            c=rows[i][k]*iv%p
            for j in range(k,len(rows)):
                rows[i][j]=(rows[i][j]-c*rows[k][j])%p
    return det%p

if __name__=="__main__":
    out=[]
    for m,n,rects,expected in CASES:
        ds=tuple(calc(p,m,n,rects) for p in PRIMES)
        assert ds==expected and all(ds), (m,n,ds)
        out.append(dict(patch=[m,n],old_constraints=2*m*n+m+n,
                        dimension=3*m*n,tangent_dim=m*n-m-n,
                        starts=rects,primes=PRIMES,det_residues=ds))
    print(json.dumps(out,indent=2))
