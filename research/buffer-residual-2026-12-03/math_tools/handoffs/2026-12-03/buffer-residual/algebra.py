"""Independent polynomial and heat checks, using exact rational arithmetic only."""
from math import factorial,comb,prod
from fractions import Fraction as Q
from functools import lru_cache
import json
def lap(f):
    y=[Q(0)]*len(f)
    for k,a in enumerate(f):
        y[k]-=k*(k+2)*a
        if k>=2:y[k-2]+=k*(k-1)*a
    return y
def edge(j,r):
    f=[Q(comb(r,i)*(-1)**i) for i in range(r+1)]
    for h in range(j):
        f=[a+h*(h+2)*b for a,b in zip(lap(f),f)]
    if j>r:assert not any(f)
    if j==r:
        assert sum(f)==Q(factorial(2*j+1),2**j)
        for i,b in enumerate(f):
            h=(j-i)//2
            a=(-1)**h*comb(j-h,h)*2**i if (j-i)%2==0 else 0
            assert b==a*sum(f)/(j+1)

def haarpoly():
    # S^3 character integration, explicit one-coordinate Haar moments
    def haar(k):return Q(comb(k,k//2),4**(k//2)*(k//2+1)) if not k%2 else Q(0)
    def chi(f,l):
        return sum((-1)**i*comb(l-i,i)*2**(l-2*i)*a*haar(k+l-2*i)
                   for i in range(l//2+1) for k,a in enumerate(f))
    n=0
    for b in (Q(2),Q('2.299188'),Q(13,2)):
        G=[Q(1)]
        for j in range(1,11):
            # e^(-bp) Δ (G e^(bp))/b
            out=[Q(0)]*(len(G)+2)
            for k,v in enumerate(G):
                out[k]+=v*(b-k*(k+2)/b)
                out[k+1]-=v*(2*k+3)
                out[k+2]-=v*b
                if k:out[k-1]+=v*2*k
                if k>1:out[k-2]+=v*k*(k-1)/b
            G=out
            Y=[b**j*(-1)**i*comb(j,i) for i in range(j+1)]
            for i in range(j,12):
                assert chi(G,2*i)==((-b/4)**j if i==j else 0)
                assert chi(Y,i)==((-b/2)**j if i==j else 0)
                n+=2
    return n

def interp():
    c=0
    for N in range(0,27):
        n=N+1
        X=lambda j:j*(j+2)
        B=[prod(X(k)-X(i) for i in range(n) if i!=k) for k in range(n)]
        assert all(abs(d)==factorial(n-k-1)*factorial(n+k+1)//(2*(k+1)**2) for k,d in enumerate(B))
        assert sum(Q(1,abs(d)) for d in B)==Q(n*2**(2*n-1),factorial(2*n))<=Q(1,factorial(N)**2)
        for j in range(n,n+8):
            Z=prod(X(j)-X(i) for i in range(n))
            L=[Q(Z,(X(j)-X(i))*d) for i,d in enumerate(B)]
            assert sum(map(abs,L))<=Q((j+1)**(2*N),factorial(N)**2)
            for k in range(n):
                assert sum(d*X(i)**k for i,d in enumerate(L))==X(j)**k
                c+=1
    eup=sum(Q(1,factorial(k)) for k in range(12))+Q(1,factorial(12))*Q(13,12)
    assert 5*eup**3/256<Q(2,5) and eup<Q(25,9)
    return c
@lru_cache(None)
def mono(n,x,t):
    return sum(Q(factorial(n),factorial(n-2*k)*2**k*factorial(k))*t**k*x**(n-2*k)
               for k in range(1+n//2))
def heat():
    def prodW(i,j,x,y,t):
        return sum(comb(i,k)*comb(j,k)*factorial(k)*t**k*x**(i-k)*y**(j-k)
                  for k in range(min(i,j)+1))
    @lru_cache(None)
    def brute(i,j,x,y,t):
        # Two deconvolutions in a single independent Gaussian coordinate.
        return sum(comb(i,r)*comb(j,s)*mono(i-r,x,-t)*mono(j-s,y,-t)*mono(r+s,Q(),t)
               for r in range(i+1) for s in range(j+1))
    n=0;miss=0
    for b in (Q(2),Q(27,10),Q(12)):
        for i in range(10):
            for j in range(10):
                x,y=Q(-3,5),Q(4,7)
                t=1/b
                value=brute(i,j,x,y,t)
                assert value==prodW(i,j,x,y,t)
                # Subtracting the opposite endpoint instead leaves doubled offsets.
                if i and j and prodW(i,j,y,y,t)!=value:miss+=1
                n+=1
    # Actual both-end polynomials with unfrozen second argument.
    wrong=0
    for b in (Q(2),Q(7,3)):
        f=[(1,3,1),(0,2,-b),(4,1,Q(1,5)),(2,0,3)]
        for x in (Q(-1),Q(2,3),Q(0)):
            y=Q(3,4)
            def pair(fn):
                return sum(v*u*x**k*y**l*fn(i,j,y,x,1/b)
                      for i,k,v in f for j,l,u in f)
            assert pair(brute)==pair(prodW)
            bad=sum(v*u*x**k*y**j*prodW(i,l,y,y,1/b)
                      for i,k,v in f for j,l,u in f)
            wrong+=int(pair(brute)!=bad)
            n+=1
    assert wrong==6
    return n,miss,wrong
def ratios():
    n=0
    for k in range(1,31):
        x=Q(k,31)
        for L in (4,6,12,24):
            s=x+1/x-2
            c=lambda j:x**(j-1)+x**(L-j-1)
            assert c(-2)-c(2)==(2+s)*(c(-1)-c(1))
            assert c(-1)-c(1)>=0
            n+=1
    return n
if __name__=='__main__':
    n=0
    for j in range(1,17):
        for r in range(j+1):
            edge(j,r)
            n+=1
    h,m,c=heat()
    print(json.dumps(dict(edge=n,haar=haarpoly(),casimir_interpolation=interp(),heat=h,
                          incorrect_endpoint=m,wrong_derivative_coordinate=c,thermal=ratios()),indent=2))
