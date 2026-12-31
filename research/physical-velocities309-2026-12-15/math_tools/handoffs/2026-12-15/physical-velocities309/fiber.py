"""Grid checks for F3, F4, F6a, F11 and F14. No field simulation."""
from fractions import Fraction as F
from math import sin, cos, pi, sqrt, log, exp, gcd, isclose
from cmath import exp as cexp

def f(t):
    t=abs(t)
    return (1-t)*cos(pi*t)+sin(pi*t)/pi if t<1 else 0.

def g(t):
    if abs(t)==pi or abs(abs(t)-pi)<1e-11: return 1/(4*pi)
    return 4*pi*cos(t/2)**2/(pi**2-t**2)**2

def grid():
    count=0
    for order in range(2,86):
        nodes=sorted(F(i,n) for n in range(1,order+1) for i in range(n+1) if gcd(i,n)==1)
        for a,b in zip(nodes,nodes[1:]):
            p,q=a.denominator,b.denominator
            assert b-a==F(1,p*q) and p+q>order
            assert order*(b-a)<=F(2,min(p,q))
            count+=1
        for m in (2,4,8,16,32):
            if 2*m>order:continue
            width=F(1,13)
            for i in range(13):
                u=i*width
                both=[(a,b) for a,b in zip(nodes,nodes[1:]) if a<u+width and b>u and
                      m<=min(a.denominator,b.denominator)<2*m]
                ends=set(a if a.denominator<=b.denominator else b for a,b in both)
                assert len(both)<=2*len(ends)
                assert len(ends)<=1+4*m*m*(width+F(4,m*order))
                count+=1
    return count

def rayleigh():
    count=0
    for n in range(2,122):
        c=[sqrt(2/(n+1))*sin(pi*j/(n+1)) for j in range(1,n+1)]
        for r in range(n+1):
            corr=sum(a*b for a,b in zip(c,c[r:]))
            # exact trig sum, also valid r=n
            z=pi/(n+1)
            exact=((n-r)*cos(r*z)+sin((r+1)*z)/sin(z))/(n+1)
            assert abs(corr-exact)<3e-14
            assert abs(corr-f(r/(n+1)))<=4/(n+1)**2
            count+=1
        e=[0]+c+[0]
        assert abs(sum((x-y)**2 for x,y in zip(e,e[1:]))-2*(1-cos(pi/(n+1))))<1e-13
    return count

def poisson():
    count=0
    for step in (6,9,12,13,19,23,32,41,53):
        h=2*pi/step
        # g(y) <= 16 pi / |y|^4 at |y| >= 2 pi
        cut=256*step
        tail=32*pi/(3*(cut*h)**3)
        a=[h*g(h*j) for j in range(cut+1)]
        total=a[0]+2*sum(a[1:])
        assert abs(total-1)<=tail+5e-14
        assert abs(max(a)/h-4/pi**3)<1e-14
        for q in range(1,2*step+1):
            r=[0.]*q
            r[0]=a[0]
            for j,x in enumerate(a[1:],1):
                r[j%q]+=x
                r[-j%q]+=x
            first=sum(x*cexp(2j*pi*j/q) for j,x in enumerate(r))
            if q==1:assert abs(first-1)<tail+5e-14
            else:assert abs(first-f(step/q))<tail+2e-13
            # at q > step at most two aliasing modes
            for j,x in enumerate(r):
                target=(1+2*f(step/q)*cos(2*pi*j/q))/q
                assert abs(target-x)<tail+5e-14
                count+=1
            if q>step:assert sum(abs(x-1/q) for x in r)+tail+1e-13>=f(step/q)
    return count

def entropy_bound():
    count=0
    for m in range(1,30):
        for n in range(1,17):
            for r in (1,3,9,16):
                p=[(i+1)**r for i in range(n)]
                p=[x/sum(p) for x in p]
                h=1/m
                positive=sum(max(0.,-x*log(x/h)) for x in p)
                assert positive<=log(1+n*h)+1e-13
                count+=1
    return count

if __name__=="__main__":
    counts=[fn() for fn in [grid,rayleigh,poisson,entropy_bound]]
    print("F grid / sine / Poisson / entropy",*counts,"total",sum(counts))
