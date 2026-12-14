"""Finite identities in CUBE, RATIO and ACTION. No field sampling, no network."""
from fractions import Fraction as F
from itertools import product
from math import comb, isfinite, log, exp
from pathlib import Path
from decimal import Decimal, localcontext
from random import Random
import re

def fractions():
    # Exact checks before taking fractional powers or logs.
    a,b=F(83,75),F(57,25)
    assert a**3<F(3,2) and b*a**2<3
    checks=0
    for m in range(2,82):
        t=1-F(1,m)
        # r=1+(1-t)/10 and rho=1+(1-t)^2/10 suffice.
        rho=1+(1-t)**2/10
        r=(rho-t)/(1-t)
        assert rho<F(11,10) and t*r**3<1 and t*(r**6-1)<=1
        d=rho-1/rho
        q=[(rho-t*r**i)/(1-t*r**i) for i in range(3)]
        assert 0<d<1<min(q)
        th=(F(1,3)-F(1,4))/(t-F(1,4))
        assert F(1,9)<th<=F(1,3) and th*t+(1-th)/4==F(1,3)
        for j in range(4):
            assert t*(r**(2*j)-1)<=1
            if j:
                assert (r**(j-1)-1/r**(j-1))/r+(r-1/r)*r**(j-1)==r**j-1/r**j
            checks+=1
    return checks

def spectra():
    # Integer spacing in units of log 2 / 12. Vacuum degeneracies and short tails.
    count=fail_no_old=0
    for n,m,i,j in product([1,7,129],[0,1,50,129],[1,2,9,21],[2,5,10,31]):
        ps=[F(1),F(1,2**i),F(1,2**j)]
        ms=[n,m,3]
        z=lambda k:sum(g*p**k for g,p in zip(ms,ps))
        for t in [6,7,9,10,11,12]:
            a,b,c=(z(v*t) for v in [1,2,3])
            x=a*a/b
            r,s=b/a**2,c/a**3
            q=(s-r**2)/r**3
            assert q==x*(a*c/b**2-1)
            ys=[a*p**t/b for p in ps]
            for h in [1,2]:
                assert sum(g*y**h for g,y in zip(ms,ys))==x
            assert q==sum(g*y*(1-y)**2 for g,y in zip(ms,ys))
            k=ys[0]
            assert k*(k-1)**2<=q<=x*(k-1) and k*k<=x
            assert sum(g for g,y in zip(ms,ys) if 2*y>1)<=x+2*q
            assert sum(g*y for g,y in zip(ms,ys) if 2*y<=1)<=4*q
            for tw in [F(1,2),F(1),F(3,2)]:
                pold=[p**3*tw for p in ps]
                delta=sum(g*p*(1-p)**2 for g,p in zip(ms,pold))
                assert delta==tw*z(3)-2*tw**2*z(6)+tw**3*z(9)
                tail=[i for i in range(len(ms)) if 2*pold[i]<1 and 2*ys[i]<1]
                assert sum(ms[i]*pold[i] for i in tail)<=4*delta
                # Hölder from old time 1/4 to current time t/12, tested at 1/3.
                if tail:
                    def sub(k):
                        return sum(ms[i]*ps[i]**k for i in tail)
                    assert sub(4)**(t-3)<=sub(3)**(t-4)*sub(t)
                    fail_no_old+=sub(4)>100*sub(t)
                count+=1
    assert fail_no_old
    return count, fail_no_old

def interpolation():
    # Costs including large spikes. Verify the nonadditive recursion exactly.
    count=0
    for u,v,d,w in product([F(0),F(1,2**20),F(2),F(10**6)],repeat=4):
        for k in [3,5,9]:
            c=F(3)
            left=1+c*u**k+c*u*v**(k-1)
            cost=(1+c*u**k)**k*(1+c**k*u**k)*(1+v**k)**(k-1)
            assert left**k<=cost
            y=(1+d)*(1+w)
            assert (1+y*(left-1))**k<=y**k*cost
            count+=1
    return count

def signed():
    # Rational positive spectra before physical limits, no inference from statistics.
    count=wrong=0
    rng=Random(108)
    for _ in range(360):
        weights=[F(rng.randrange(1,9),9) for _ in range(5)]
        slopes=[rng.randrange(-15,16) for _ in weights]
        l=[a*a for a in weights]
        for t in [3,4,8]:
            def eq(k):
                return sum(x**k*m for x,m in zip(weights,slopes))/sum(x**k for x in weights)
            # One unit in the exponent is a short circle. log Z_t' = t E_t L.
            c=eq(t)-eq(2)
            hdot=F(t,t-2)*(eq(2)-eq(t))
            assert hdot==-F(t,t-2)*c
            wrong+=hdot!=F(t,t-2)*c
            count+=1
        assert 4*(eq(4)-eq(8))==4*((eq(4)-eq(2))-(eq(8)-eq(2)))
        # The affine term of the short law cancels from all moments.
        a,b,c=(sum(x**k for x in l) for k in [1,2,3])
        assert a*c>=b*b
        for k in [F(1,4),F(1301,2)]:
            assert (k*a)**2/(k*k*b)==a*a/b
            assert (k*a)*(k**3*c)/(k*k*b)**2==a*c/b**2
    assert wrong>1000
    return count,wrong

def exact_integral():
    # Integral over bins with constant A' and log X, including sharp upward jumps.
    rng=Random(10801)
    count=0
    with localcontext() as ctx:
        ctx.prec=60
        D=Decimal
        for _ in range(100):
            hs=[D(rng.randrange(31))/5 for j in range(50)]
            w=D(1)
            acc=peak=weighted=D(0)
            for h in hs:
                w*=D(99)/100
                V=D(rng.randrange(101))/30
                X=h.exp()
                a=w*V
                # For this bin, B is max(peak, h-h_0+acc+a*fraction).
                start=h-hs[0]+acc
                if a:
                    u=min(D(1),max(D(0),(peak-start)/a))
                    integ=u*(-peak).exp()+((-(start+u*a)).exp()-(-(start+a)).exp())/a
                    gain=w*(1+X*V).ln()*integ
                    assert 0<=gain<=hs[0].exp()*((-acc).exp()-(-(acc+a)).exp())+D("1e-50")
                    weighted+=gain
                acc+=a
                peak=max(peak,start+a)
                count+=1
            assert weighted<=hs[0].exp()+D("1e-48")
    return count

def links():
    base=Path(__file__).resolve().parent
    n=0
    for name in sorted(base.glob('*.md')):
        for rel in re.findall(r"\]\(([\w./-]+\.md)(?:#[^)]+)?\)",name.read_text()):
            assert (base/rel).is_file(),(name,rel)
            n+=1
    return n

if __name__=="__main__":
    print("ratio and interpolation parameters",fractions())
    print("spectra and failures without older tail",*spectra())
    print("logarithmic contractions",interpolation())
    print("slope signs and reversed failures",*signed())
    print("integral bins",exact_integral())
    print("local paper links",links())
