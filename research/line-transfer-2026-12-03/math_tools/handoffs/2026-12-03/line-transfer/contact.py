"""Freeze a signed contact trial and test the rational filter over positive resolvents."""
from fractions import Fraction as Q
from math import factorial,prod,isqrt,comb
from pathlib import Path
import json

def upperexp(x):
    # x>0, omitted positive terms have successive ratio at most x/81.
    return sum(x**j/factorial(j) for j in range(80))+x**80/factorial(80)/(1-x/81)
def bess(x,n):
    a=(x/2)**n/factorial(n)
    s=a
    for k in range(1,41):
        a*=x*x/(4*k*(k+n))
        s+=a
    z=x*x/(4*41*(41+n))
    return s,s+a*z/(1-z)
def ratios(x,d):
    l,r=bess(x,1)
    return [(a/r,b/l) for a,b in (bess(x,j+1) for j in range(d+1))]
def ceil(q):return -((-q.numerator)//q.denominator)
def test(beta,d):
    h=[((j+1)*a,(j+1)*b) for j,(a,b) in enumerate(ratios(beta,d))]
    f=ratios(5*beta,d)[d][1]
    rho=(d+1)*f**4/h[d][0]
    assert rho<1
    raw=[(2*a*sum(1/(h[k][1]*h[k+1][1]) for k in range(j,d)),
          2*b*sum(1/(h[k][0]*h[k+1][0]) for k in range(j,d))) for j,(a,b) in enumerate(h[:-1])]
    scale=10**13
    normlo=sum(a for a,b in raw);normhi=sum(b for a,b in raw)
    nums=[int(scale*a/normhi) for a,b in raw]
    err=sum((b/normlo-Q(n,scale))*(j+1)*(2+j/beta) for j,((a,b),n) in enumerate(zip(raw,nums)))
    assert sum(nums)<=scale
    bound=((1-rho)/normhi-err)/upperexp(beta)
    floor=Q(int(bound*10**12),10**12)
    assert 0<floor<=bound
    bp=2*bess(beta,1)[0]/beta
    # The trial's central multiplier is diagonal in the representation index.
    A=max(Q(n,scale)/(a*bp) for n,(a,b) in zip(nums,h))
    e4=upperexp(4*beta)
    J1=ceil(20*(6*e4)*(A*e4)/floor)
    J=isqrt(J1-1)+1
    return dict(beta=str(beta),order=d,numerators=nums,denominator=scale,contact_lower=str(floor),
                rho_upper=str(Q(ceil(rho*1000000),1000000)),J_old=J1,J=J,width=24*J)
def filt():
    n=0
    for k in range(1,18):
        a=[1+Q(i,3*k) for i in range(k)]
        w=[a[i]**2*prod((a[i]+r)**2 for j,r in enumerate(a) if j!=i)/
           (sum(a)**2*prod(a[j]**2-a[i]**2 for j in range(k) if j!=i)) for i in range(k)]
        # Residue includes (-1)^(k-1).
        w=[(-1)**(k-1)*x for x in w]
        assert sum(w)==1
        assert sum(map(abs,w))<=Q(3*(8*3*k)**(k-1),k*k*factorial(k-1))
        for s in map(Q,[0,Q(1,40),Q(1,3),1,3,15,80,10**6]):
            got=sum(c/(s+r*r) for c,r in zip(w,a))
            # product over (sqrt(s)+i*a); track its imaginary part by parity
            re,im=Q(1),Q(0)
            for i,v in enumerate(a):
                re,im=(re-v*im,im*s+v*re) if i%2==0 else (s*re-v*im,im+v*re)
            assert got==im**2*(1 if k%2 else s)/(sum(a)**2*prod(s+v*v for v in a))
            assert 0<=got<=1/sum(a)**2<=Q(1,k*k)
            n+=1
    return n
def data():
    return dict(trials=[test(Q('2.299188'),6),test(Q('2.510363'),6)],filters=filt())
if __name__=='__main__':print(json.dumps(data(),indent=2))
