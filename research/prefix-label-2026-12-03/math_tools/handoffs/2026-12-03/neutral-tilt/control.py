"""Exact finite controls for the neutral comparison and shorter-circle tests."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product,combinations
from math import exp,log,log1p,comb,factorial
from random import Random
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def seams():
    # A t-link on the far spatial boundary changes in one half.
    n=4
    def step(x,j):
        return tuple((a+(i==j))%n for i,a in enumerate(x))
    cases=flipped=0
    for axis in (1,2,3):
        def flip(x,j):
            return -1 if x[axis]==n//2 and j==0 and x[0]==n-1 else 1
        for x in product(range(n),repeat=4):
            for i,j in combinations(range(4),2):
                if x[axis]>=n//2+int(axis not in (i,j)):continue
                sign=flip(x,i)*flip(step(x,i),j)*flip(step(x,j),i)*flip(x,j)
                hit=(i==0 and j==axis and x[0]==n-1 and x[axis]==n//2-1)
                assert sign==(-1 if hit else 1)
                cases+=1
                flipped+=hit
    assert flipped==3*n*n
    return cases,flipped

def flux():
    chi=[[(-1)**((w&b).bit_count()) for w in range(8)] for b in range(8)]
    valid=negative=0
    for v in product(range(4),repeat=6):
        h=[3,*v]
        if any(h[i]>h[i^j] for i in range(1,7) for j in (1,2,4) if i&j):continue
        for last in range(-min(h[3],h[5],h[6]),min(h[3],h[5],h[6])+1):
            x=h+[last]
            nu=[sum(a*b for a,b in zip(row,x)) for row in chi]
            if min(nu)<0:continue
            assert max(nu)==nu[0] and 8*nu[0]>=sum(nu)
            assert 3*last>=-h[0]
            valid+=1
            negative+=int(last<0)
    return valid,negative

def trial():
    rng=Random(743)
    cases=0
    for n in range(2,11):
        for _ in range(8):
            xs=sorted([Q(rng.randrange(1,18),18) for i in range(n)],reverse=True)
            # P=24, t=8, q=4 and D=4. All roots disappear after raising to q.
            def Z(m):return sum(x**m for x in xs)
            p=[x**24/Z(24) for x in xs]
            w=[x**8/Z(8) for x in xs]
            u=[x**16/Z(16) for x in xs]
            h0=Z(16)**2/(Z(24)*Z(8))
            h1=Z(20)**2/(Z(24)*Z(16))
            assert h0*h1**2==Z(20)**4/(Z(24)**3*Z(8))
            assert (sum(abs(a-b) for a,b in zip(p,u))/2)**2<=1-h1
            assert all(y*y*h0==a*b for a,b,y in zip(p,w,u))
            assert sum(a*(1-Z(16)*x**(-8)/Z(8))**2 for a,x in zip(p,xs))==1-h0
            for m,e in product((2,3,4),(Q(5,4),Q(7,4),Q(5,2))):
                I=[i for i in range(n//m) if p[i]<=e**24*p[m*(i+1)-1]]
                a,b,z=(sum(v[i] for i in I) for v in (p,w,u))
                assert b*m<=e**8 and h0*z*z<=a*b and (a-z)**2<=1-h1
                # Band identity for each ordered energy pair.
                for x in xs:
                    for y in xs:
                        ratio=(y/x)**8
                        assert (1-Z(16)*x**(-8)/Z(8))-ratio*(1-Z(16)*y**(-8)/Z(8))==1-ratio
                cases+=1
    return cases

def exact_bound(beta,N,k):
    if not (0<9*beta<1 and N>=4 and k>=2):raise ValueError('outside the first-hit comparison')
    a=beta/2
    v=12*a*a/(1-6*a)
    x=(1-12*a-2*v)/(2*(a+v))
    T=[Q(1),x]
    for i in range(2,k+1):T.append(2*x*T[-1]-T[-2])
    y=[T[abs(i-k)]/T[k] for i in range(2*k+1)]
    z=[6*a*(y[i]+y[i+1])/(1-6*a) for i in range(2*k)]
    assert y[0]==y[-1]==1
    for i in range(1,2*k):
        assert y[i]==a*(12*y[i]+y[i-1]+y[i+1]+2*z[i-1]+2*z[i])
    h=6*beta
    # Positive Taylor lower bound for z and a geometric remainder for exp.
    hi=sum(h**i/factorial(i) for i in range(31))+h**31/factorial(31)/(1-h/32)
    lo=sum((h/2)**(2*i)/(factorial(i)*factorial(i+1)) for i in range(16))
    return Q(4,3)*hi/lo*(2*N**3+1)/T[k]**2

def coarse():
    rows=[]
    for N,k in [(4,4),(8,4),(12,6),(16,8),(32,8),(64,10)]:
        b=exact_bound(Q(31,400),N,k)
        rows.append([N,2*k,((10**15*b.numerator+b.denominator-1)//b.denominator)])
    return rows

def lse(a,b):
    return max(a,b)+log1p(exp(-abs(a-b)))

def contrast(n,mode):
    # Aggregate exactly equal low-weight eigenvalues before taking logs.
    ln=log(2)
    ld=(2*n if mode==2 else n**3)*ln
    theta=1/n if mode==0 else 0.25
    a,b=log(theta),log1p(-theta)
    alpha=n/(2**n)
    x,y=alpha*a,ld+alpha*(b-ld)
    z=lse(x,y)
    x-=z
    y-=z
    def H(j):
        t=j/n
        return exp(lse(a+t*(x-a),b+t*(y-b)))
    B=-log(H(1))
    V=H(2)/H(1)**2-1
    KL=theta*(a-x)+(1-theta)*(b-y)
    logX=lse(2*a-x,2*b-y)
    return [n,mode,B,V,KL/(n*ln),logX/(n*ln)]

def data():
    out=[contrast(n,m) for n in (16,64,256) for m in range(3)]
    assert out[-3][2]<.004 and out[-3][3]<.004 and out[-3][4]>250
    assert out[-2][3]>.33 and out[-1][3]>.1
    return dict(seams=list(seams()),flux=list(flux()),tests=trial(),
                bounds_times_1e15=coarse(),contrast=out)
if __name__=='__main__':
    import json
    print(json.dumps(data(),indent=2))
