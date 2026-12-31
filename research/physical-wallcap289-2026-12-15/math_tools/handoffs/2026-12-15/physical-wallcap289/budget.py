"""WC1--11 scalar and deterministic aggregation tests, no asymptotic inference."""
from fractions import Fraction as F
from math import log,exp
from random import Random
from itertools import product

rng=Random(289119)

def scales():
    count=deep=shallow=0
    for beta,ex,h in product((8,128,2**18,2**50,2**98),(0,1,3,9),(1,2,5,256)):
        L=beta**(ex+1)
        rho=F(beta,L)
        ell=beta.bit_length()
        R=1
        while 4*R*R*ell<=beta:R*=2
        for power in range(300):
            n=2**power
            if n**4*rho>h*L*ell:break
            D=F(1,2**20)
            while 2*D<=R and n**2*(2*D)**2<=L and 16*h*(2*D)**2<=n**2:D*=2
            assert n**2*D**2<=min(R*R*n*n,L,F(n**4,h))
            assert rho*n*n/D**2<=64*h*ell
            assert rho*n*n<=h*beta*ell
            if D<2**16:shallow+=1
            else:deep+=1
            count+=1
    assert min(shallow,deep)>150
    return count,deep,shallow

def sums():
    count=0
    for scale in (1,4,16,64):
        for _ in range(512):
            M=rng.randint(1,80)
            sigma=[F(rng.randint(0,120),120) for _ in range(M)]
            g=[F(rng.randint(0,20),23*scale) for _ in range(M)]
            W=[F(rng.randint(0,50),40) for _ in range(M)]
            v=[F(rng.randint(0,100),101) for _ in range(M)]
            sqsum=sum(a*b*c for a,b,c in zip(sigma,g,W))
            cost=sum((a*b)**2 for a,b in zip(sigma,g))
            assert sqsum**2<=cost*sum(t**2 for t in W)
            assert cost<=max(sigma)**2*sum(t**2 for t in g)
            assert sum(a*b for a,b in zip(v,g))<=max(g)*sum(v)
            assert sum(a*b for a,b in zip(v,g))**2<=sum(t*t for t in v)*sum(t*t for t in g)
            count+=1
    return count

def tail():
    count=0
    for j in range(1,39):
        k=2**j
        for x in range(201):
            p=x/200;q=1/k
            h=(p*log(p/q) if p else 0)+((1-p)*log((1-p)/(1-q)) if p<1 else 0)
            assert p*log(k)<=h+log(2)+5e-14
            count+=1
    # Postselection can concentrate on the diagonal even though each
    # individual preset event has probability exp(-L).
    for n in [8,16,32,64]:
        assert abs(log(n)-log(n*n/n))<1e-12
        assert sum(1/(n*n) for i in range(n))==1/n
    return count

def frontier():
    out=[]
    for z in range(1,9):
        # Let L=N^8, n=N, M=N^4, H=1.
        N=1<<z
        L=N**8
        M=N**4
        assert M*N**4==L
        assert M**2>2**z
        out.append((N,M))
    return out[-1]

if __name__=="__main__":
    print("WC scales",scales())
    print("WC Cauchy",sums())
    print("WC selection",tail())
    print("WC cases",frontier())
