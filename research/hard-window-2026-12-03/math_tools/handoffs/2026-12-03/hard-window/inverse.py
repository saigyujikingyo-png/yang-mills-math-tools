"""Exact shared-noise Wick identities, continuant slopes and a signed matrix obstruction."""
from fractions import Fraction as Q
from itertools import product
from math import factorial as fac,comb
from functools import lru_cache
import json

def gauss(m):
    return Q(0) if m%2 else Q(fac(m),fac(m//2)*2**(m//2))
def dec(x,n):return fac(x)//fac(x-n) if 0<=n<=x else 0
def wick():
    # F on two coordinates with a same-edge quadratic correction and repeated coordinates.
    F={(4,2):Q(1,3),(2,4):Q(-1,2),(1,1):Q(1),(2,0):Q(5,7),(0,0):Q(-2,5)}
    pts=[(Q(1),Q(0)),(Q(3,5),Q(4,5)),(Q(-5,13),Q(12,13)),(Q(-3,5),Q(-4,5))]
    def grad(x,i,j):
        return sum(c*dec(p,i)*dec(q,j)*x[0]**(p-i)*x[1]**(q-j)
                   for (p,q),c in F.items() if p>=i and q>=j)
    count=0;neg=0
    for b in map(Q,[2,3,5,7]):
        t=1/b
        def unit(n,u):
            # Apply exp(-t*Delta/2) first, then translate by u.
            out=[Q(0)]*(n+1)
            for j in range(n//2+1):
                m=n-2*j
                v=(-t/2)**j*dec(n,2*j)/fac(j)
                for k in range(m+1):out[k]+=v*comb(m,k)*u**(m-k)
            return out
        def coeff(x):
            z={}
            for (p,q),c in F.items():
                for i,a in enumerate(unit(p,x[0])):
                    for j,d in enumerate(unit(q,x[1])):
                        z[i,j]=z.get((i,j),Q(0))+a*d*c
            return z
        def mean(u,v):
            return sum(c*d*gauss(i+k)*gauss(j+l)*t**((i+j+k+l)//2)
                       for (i,j),c in u.items() for (k,l),d in v.items())
        for x,y in product(pts,repeat=2):
            u,v=coeff(x),coeff(y)
            dx=grad(x,0,0);dy=grad(y,0,0)
            assert mean(u,{(0,0):1})==dx
            val=sum(t**(i+j)*grad(x,i,j)*grad(y,i,j)/(fac(i)*fac(j))
                    for i,j in product(range(5),repeat=2) if i+j)
            assert mean(u,v)-dx*dy==val
            neg+=int(val<0);count+=1
    assert neg>0
    return dict(points=count,negative_cross=neg)

@lru_cache(None)
def H(b,n):
    # h_k and its first two derivatives as polynomials, with H0=0,H1=1.
    z=[(Q(0),)*3,(Q(1),Q(0),Q(0))]
    for _ in range(2,n+1):
        m,u,v=z[-1];q,r,s=z[-2]
        z.append((b*m-q,m+b*u-r,2*u+b*v-s))
    return z
def ratio(A,B):
    a,p,q=A;b,r,s=B
    f=a/b;g=(p-f*r)/b
    return f,g,(q-f*s-2*g*r)/b
def line(b,n,j):
    h=H(b,n)
    z,u,v=ratio(h[n],h[n-1])
    y,q,t=ratio(h[n-1-j],h[n-1])
    assert u>0 and q<0 and t*u-q*v>0
    return z,y,q/u
def path():
    checked=slopes=0
    pts=[Q(2),Q(2001,1000),Q(9,4),Q(5,2),Q(13,4),Q(9),Q(1800)]
    for n in range(3,25):
        for j in range(1,n-1):
            rows=[line(b,n,j) for b in pts]
            for z,y,t in rows:
                slopes+=1
                for x,w,s in rows:
                    assert w>=y+t*(x-z) and ((z==x)==(w==y+t*(x-z)))
                    checked+=1
    return dict(slope_points=slopes,supports=checked)

def matrix():
    tests=0
    for n in range(3,18):
        rows=[(Q(1,2),(1,2)),(Q(1,3),(2,-1)),(Q(2,5),(1,-3))]
        for i,j in product(range(2),repeat=2):
            d={t:sum(v[i]*v[j]*(1-x*x)*(x**t-x**(2*n-2-t)) for x,v in rows) for t in range(-1,n-1)}
            for k in range(n):
                m=sum((comb(k,h)-(comb(k,h-1) if h else 0))*d[n-2-k+2*h] for h in range(k//2+1))
                assert m==sum(v[i]*v[j]*(1-x*x)**2*x**(n-2)*(x+1/x)**k for x,v in rows)
                tests+=1
    # D_1=I. D_0=diag(5/2,7/2), M_2=J+I=D_0^2+E.
    # Every common real direction passes the scalar curve. The block matrix fails.
    def residual(x,y):
        a=x*x+y*y;b=Q(5,2)*x*x+Q(7,2)*y*y
        h=Q(25,4)*x*x+Q(49,4)*y*y+a/16+x*y/2
        return h*a-b*b
    for x,y in product(range(-10,11),repeat=2):
        assert residual(x,y)==(x*y+Q(x*x+y*y,4))**2
    # Take block test (-D0*w,w) with w=(1,-1).
    z=2*Q(1,16)-Q(1,2)
    assert z==Q(-3,8)
    return dict(converted=tests,directions=441,block_negative=str(z))
if __name__=='__main__':print(json.dumps(dict(wick=wick(),tangent=path(),block=matrix()),indent=2))
