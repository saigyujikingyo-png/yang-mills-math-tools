"""Exact SU(2) diagnostic. Two plaquettes sharing one edge, seven electric links.
No import from the proof or the primary program. All nonzero coefficients are rational."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,factorial
from itertools import product
import json

N=15
one=(0,0,0)
def plus(*ps):
    r={}
    for p in ps:
        for k,v in p.items(): r[k]=r.get(k,0)+v
    return {k:v for k,v in r.items() if v}
def sc(p,a):return {k:a*v for k,v in p.items() if v*a}
def mul(p,q):
    r={}
    for (i,j,k),a in p.items():
        for (l,m,n),b in q.items():
            key=i+l,j+m,k+n
            r[key]=r.get(key,0)+a*b
    return {k:v for k,v in r.items() if v}
I={one:F(1)}
X={(1,0,0):F(1)}
Y={(0,1,0):F(1)}
R={(0,0,1):F(1)}
U=plus(mul(X,Y),sc(R,F(-1,2)))

@lru_cache(None)
def core(a,h):
    if a%2:return F(0)
    return sum((-1)**j*comb(h,j)*4**(h-j)*F(comb(a+2*j,a//2+j),a//2+j+1) for j in range(h+1))
@lru_cache(None)
def haar(a,b,c):
    return sum(F(comb(c,2*l),(2*l+1)*2**c)*core(a+c-2*l,l)*core(b+c-2*l,l) for l in range(c//2+1))
def dot(p,q):
    return sum((a*b*haar(i+l,j+m,k+n) for (i,j,k),a in p.items()
                           for (l,m,n),b in q.items()),F(0))

def conv(p,q):
    return [sum((p[i]*q[k-i] for i in range(k+1)),F(0)) for k in range(N+1)]
@lru_cache(None)
def ke(l):
    # I_(l+1)(4x) / I_1(4x)
    a=[F(0)]*(N+1)
    for m in range(l,N+1,2):
        r=(m-l)//2
        a[m]=F(2**m,factorial(r)*factorial(r+l+1))
        a[m]-=sum(F(4**j,factorial(j)*factorial(j+1))*a[m-2*j] for j in range(1,r+1))
    return a
def kvector(i,j,k):
    v=ke(k)
    for _ in range(3):v=conv(v,conv(ke(i),ke(j)))
    return v
def networks():
    rows=[]
    for d in range(N+1):
        for a,b,c in product(range(1+d//4),repeat=3):
            if 4*(a+b)+6*c!=d: continue
            f={(a,b,c):F(1)}
            for _,_,g,n in rows:f=plus(f,sc(g,-dot(f,g)/n))
            assert dot(f,f)>0 and all(dot(f,g)==0 for _,_,g,n in rows)
            rows.append((d,kvector(a+c,b+c,a+b),f,dot(f,f)))
    return rows
nets=networks()

def electric(d,p):
    return plus(*(sc(v,k[d]*dot(v,p)/norm) for l,k,v,norm in nets if l<=d and k[d]))
def prod(a,b,m=N):
    return [plus(*(mul(a[j],b[i-j]) for j in range(i+1))) for i in range(m+1)]
def apply(a):
    da=prod(D,a)
    return [plus(*(electric(j,da[i-j]) for j in range(i+1))) for i in range(N+1)]
def div(a,b):
    r=[]
    for i,p in enumerate(a):
        r.append(plus(p,*(sc(r[i-j],-b[j]) for j in range(1,i+1))))
    return r
D=[I]
for i in range(1,N+1):D.append(sc(mul(D[-1],plus(X,Y)),F(2,i)))

def ground():
    # Haar-mean normalized ground state for K D.
    ps=[I];ds=[I];la=[F(1)]
    for i in range(1,N+1):
        h=plus(*(mul(D[j],ps[i-j]) for j in range(1,i+1)))
        la.append(dot(h,I))
        ps.append(plus(*(electric(j,ds[i-j]) for j in range(1,i+1)),
                       *(sc(ps[i-j],-la[j]) for j in range(1,i))))
        assert dot(ps[i],I)==0
        ds.append(plus(h,ps[i]))
    assert div(apply(ps),la)==ps
    return ps,ds,la
psi,ds,la=ground()
mass=prod(psi,ds)
v1=div(apply([sc(mul(X,g),F(1,2)) for g in psi]),la)
v2=div(apply(v1),la)
V=[prod(ds,v1),prod(ds,v2)]
norms=[dot(p,I) for p in mass]

def centered(raw):
    c=[]
    for k in range(N+1):
        c.append(dot(raw[k],I)-sum(norms[j]*c[k-j] for j in range(1,k+1)))
    z=[plus(raw[k],*(sc(mass[k-j],-c[j]) for j in range(k+1))) for k in range(N+1)]
    assert not any(z[:4])
    return z
V=list(map(centered,V))

old=[I]
for g in (X,Y):
    b,c=I,g
    for j in range(N+2):
        old.append(c)
        b,c=c,plus(mul(g,c),sc(b,-1))
def residual(g):
    # All Haar-old degrees, no finite cutoff below the total degree.
    out=[g]
    for i in range(1,N-3):
        y=plus(*(mul(mass[j],out[i-j]) for j in range(1,i+1)))
        assert max((a+b+c for a,b,c in y),default=0)<=i+2
        out.append(plus(*(sc(f,-dot(f,y)) for f in old[:1]+[f for f in old[1:] if max(sum(k) for k in f)<=i+2])))
    return out
def mixed(g):
    q=residual(g)
    return [[sum((dot(q[j],v[i-j]) for j in range(min(len(q),i+1))),F(0)) for i in range(N+1)] for v in V]

if __name__=='__main__':
    assert __debug__ and dot(R,U)==0 and dot(U,U)==F(3,4)
    a,b=mixed(R)
    c,d=mixed(U)
    assert not any(a[:7]+b[:11]+c[:9]+d[:13])
    def coefficient(k):
        return sum((a[j]*d[k-j]-b[j]*c[k-j] for j in range(N+1) if 0<=k-j<=N),F(0))
    assert all(coefficient(k)==0 for k in range(22))
    assert coefficient(22)==F(1,8),coefficient(22)
    def fmt(x):return {str(i):str(t) for i,t in enumerate(x) if t}
    print(json.dumps(dict(electric_networks=len(nets),through=N,quadratic_edge=str(ke(2)[2]),
        R_P=fmt(a),R_PP=fmt(b),U_P=fmt(c),U_PP=fmt(d),checked_zero_orders=22,order22=str(coefficient(22))),
        indent=2))
