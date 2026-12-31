"""Dyadic counting and conditioning checks for I1-I5.  No lattice input."""
from collections import Counter
from math import log, exp, sqrt, floor
from fractions import Fraction as F
import random

def run():
    cases = Counter()
    rng = random.Random(301076)
    for t in range(2,45):
        for j in range(25):
            base=(2*(1<<(j+1))*t*t+1)*(2*int(sqrt((1<<(j+1))*t))+1)**2
            assert base<=80*4**j*t**3
            cases["volume"]+=1
        for d in range(1,12):
            for m in range(3,21):
                a=F(2*m+1,3*m)
                assert a>F(2,3) and 2*(1-a)-a==F(-1,m)
                assert (2*d+2-2)>=2*d
                cases["tailpowers"]+=1
        for b in (1,2,9,25,47):
            roots=[]
            for n in range(80):
                # autocorrelation of an integer counting measure has
                # nonnegative Fourier transform and maximal zero coefficient
                v=(rng.randrange(t*t),rng.randrange(1+int(sqrt(t))),rng.randrange(3))
                roots.append(v)
            law=Counter(tuple(a-b for a,b in zip(z,y)) for z in roots for y in roots)
            n=sum(law.values())
            h=log(n)-sum(v*log(v) for v in law.values())/n
            assert sum(v*v for v in law.values())<=law[(0,0,0)]*n
            assert exp(-h)-1e-13<=sum(v*v for v in law.values())/(n*n)
            cases["collision"]+=2
            split={}
            for key,v in law.items():
                boxes=Counter(rng.randrange(b) for _ in range(v))
                for u,freq in boxes.items():
                    split[(key,u)]=freq
            for a in (.67,.75,.8125,.95):
                val=sum((v/n)**a for v in law.values())
                cut=sum((v/n)**a for v in split.values())
                assert log(val)>=(1-a)*h-1e-11
                assert val-1e-10<=cut<=val*b**(1-a)+1e-10
                cases["disintegration"]+=2
                for u in (-3,0,.25,2,3.9):
                    threshold=(t**3)*b*exp(u)
                    tail=sum(v for v in split.values() if v*threshold<n)
                    assert tail/n<=cut*threshold**(a-1)+1e-11
                    cases["information"]+=1
    # the endpoint alpha=2/3 cannot be included by the two tails alone
    for j in range(1,60):
        terms=4**j
        w=F(1,8**j)
        assert terms*w==F(1,2**j) and terms**3*w**2==1
        cases["critical"]+=1
    print("Bridge",dict(sorted(cases.items())),sum(cases.values()))

if __name__=="__main__":
    run()

def interp():
    # exact Taylor weights for the reconstruction used in I6
    num=0
    for n in range(4, 25, 2):
        def basis(j):
            p=[F(1)]
            for u in range(n):
                if u==j:
                    continue
                q=[F(0)]*(len(p)+1)
                for idx,a in enumerate(p):
                    q[idx]-=u*a/(j-u)
                    q[idx+1]+=a/(j-u)
                p=q
            return p
        coeff=[basis(j) for j in range(n)]
        for r in range(1,n//2):
            for k in range(n):
                assert sum(coeff[j][2*r]*j**k for j in range(n))==int(2*r==k)
                num+=1
            for v in range(1,37):
                alpha=F(v+1,2*v+1)
                b=v+1
                assert (1+F(1,b))*(1-alpha)<alpha
                kappa=F(1,v)
                h=kappa/(4*r)
                q=2*r+2
                power=2*r+4*r*v*(b+2)
                assert h*(power-2*r)>b+1 and h*(q-2*r)>0 and 2*r*h<kappa
                num+=1
    print("I6 interpolation and exponents", num)

if __name__=="__main__":
    interp()
