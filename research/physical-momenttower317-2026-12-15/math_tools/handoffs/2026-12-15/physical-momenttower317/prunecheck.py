"""Exact identities P4--P7 on finite complex spectra, no spectral oracle."""
from fractions import Fraction as Q
from math import comb, factorial
from random import Random
from collections import Counter

ZERO, ONE = (Q(0), Q(0)), (Q(1), Q(0))
def add(z,t):
    return (z[0]+t[0], z[1]+t[1])
def mul(z,t):
    return (z[0]*t[0]-z[1]*t[1], z[0]*t[1]+z[1]*t[0])
def smul(c,z):
    return (c*z[0],c*z[1])
def neg(z):
    return (-z[0],-z[1])
def conj(z):
    return (z[0],-z[1])
def sq(z):
    return z[0]**2+z[1]**2
def total(v):
    z=ZERO
    for u in v:
        z=add(z,u)
    return z
def powers(z,N):
    v=[ONE]
    for _ in range(N):
        v.append(mul(v[-1],z))
    return v
def product(factors):
    p=[ONE]
    for t in factors:
        p=[add(a,mul(neg(t),b)) for a,b in zip([ZERO]+p,p+[ZERO])]
    return p
def shift(p,v):
    return [total(mul(u,v[k+j]) for j,u in enumerate(p))
            for k in range(len(v)-len(p)+1)]
def filt(r):
    return mul(mul(r,r),add(ONE,neg(r)))
def evaluate(p,r):
    y=ZERO
    for z in reversed(p):
        y=add(z,mul(r,y))
    return y
def rule(l,m,i):
    # [z^i] c_l z^(3m)/(z-1)^m
    k=i-3*m-l
    j=m+int(l==2)
    if k<0:
        return 0
    if j==0:
        return int(k==0)
    return (-1)**m*comb(k+j-1,k)
def test():
    rng=Random(3174587)
    counts=Counter()
    def rational():
        return Q(rng.randint(-5,5),rng.randint(1,9))
    N=26
    for r in range(56):
        a=(Q(3,5),Q(2+r%4,7))
        roots=[ONE, ONE, a, conj(a), a, a, (Q(2,3),Q(0)),
               (Q(3,5)+Q(1,10**8),a[1]), (Q(1,40),Q(2,35))]
        w=[(rational(),rational()) for _ in roots]
        h=10**(31+r)
        w[0]=add(w[0],smul(h,ONE))
        w[2]=add(w[2],smul(h,a))
        ps=[powers(z,N+16) for z in roots]
        seq=[add(total(mul(w[j],p[i]) for j,p in enumerate(ps)),(-h,Q(0)))
             for i in range(N+17)]
        select=[a,conj(a),ONE,roots[6],a,roots[8]][:r%7]
        poly=product(select)
        d=len(select)
        assert len(poly)==d+1 and poly[d]==ONE
        assert all(evaluate(poly,z)==ZERO for z in select)
        out=shift(poly,seq)
        for i in range(5,N+6):
            x=total(mul(poly[d-j],seq[i-j]) for j in range(min(d,i-5)+1))
            if i>=5+d:
                assert x==out[i-d]
            else:
                assert x==total(mul(poly[d-j],seq[i-j]) for j in range(i-4))
            counts["P7"]+=1
        seq5=seq[5:]
        pref=[total(mul(poly[d-j],seq5[i-j]) for j in range(i+1))
              for i in range(d)]
        recover=[]
        for i,v in enumerate(pref+out[5:]):
            recover.append(add(v,neg(total(mul(poly[d-j],recover[i-j])
                                        for j in range(1,min(i,d)+1)))))
        assert recover==seq5
        counts["recovery"]+=len(recover)
        # P5 checked once by shift iteration, once by binomial, once by roots.
        t=[]
        z=out
        for m in range(N//3+1):
            c=z[5:8]
            assert len(c)==3
            for l,u in enumerate(c):
                assert u==total(smul((-1)**v*comb(m,v),out[5+l+2*m+v])
                                for v in range(m+1))
                q=total(mul(mul(w[j],ps[j][5+l]),mul(evaluate(poly,x),
                       powers(filt(x),m)[m])) for j,x in enumerate(roots))
                if m==0:
                    q=add(q,smul(-h,evaluate(poly,ONE)))
                assert u==q
                counts["P5"]+=1
            t.append(c)
            z=[add(left,neg(right)) for left,right in zip(z[2:],z[3:])]
        for i in range(N+1):
            assert total(smul(rule(l,m,i),u) for m,c in enumerate(t)
                         for l,u in enumerate(c))==out[5+i]
            counts["P6"]+=1
        near=roots[7]
        if d:
            assert sq(evaluate(poly,near))<=Q(1,10**16)*4**(d-1)
            counts["near"]+=1
    for n in range(2,16):
        nodes=[Q(1)+Q(3*j+(j%2),3*n) for j in range(n)]
        for i in range(n):
            den=Q(1)
            p=[Q(1)]
            for j,k in enumerate(nodes):
                if i==j:
                    continue
                den*=nodes[i]-k
                p=[x-k*y for x,y in zip([Q(0)]+p,p+[Q(0)])]
            assert abs(den)>=Q(factorial(i)*factorial(n-1-i),(2*n)**(n-1))
            for j,x in enumerate(nodes):
                assert sum(c*x**k for k,c in enumerate(p))==den*int(i==j)
                counts["nodes"]+=1
    print("prunecheck",dict(counts),"total",sum(counts.values()))
if __name__=='__main__':
    test()
