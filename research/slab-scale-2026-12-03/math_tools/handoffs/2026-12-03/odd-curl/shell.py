"""Four-dimensional positive spin-two spectral controls. All decisions use integer or rational arithmetic."""
from fractions import Fraction as Q
from math import isqrt,factorial
from audit import coeff
import json
P=[[1,1]]
for j in range(5):
    r=P[-1]
    P.append([(3+2*j-i)*x+y for i,(x,y) in enumerate(zip(r+[0],[0]+r))])
C=36*P[4][0]
def f(j,r):
    return sum(Q(c,r**(3+2*j-i)) for i,c in enumerate(P[j]))
def h(n):
    return 2*sum(c*f(i+1,n) for i,c in enumerate((1,4,11,18)))/C
def k():
    return sum(c*(4*f(i+2,2)-2*f(i+1,2)) for i,c in enumerate((1,4,11,18)))/C
def massless(n):
    c=coeff(n)
    S=1<<(3*n+128)
    w=sum(c);den=w
    lo=hi=0
    for i,t in enumerate(c):
        x=2*i
        a=n*n+x*x
        r=isqrt(a*S*S)
        num=(1 if i==0 else 2)*(-1)**i*(n*n-10*x*x)
        A=num*S*S
        b=A//(a**6*(r+int(num>=0)))
        d=-((-A)//(a**6*(r+int(num<0))))
        lo+=w*b;hi+=w*d;w-=t
    assert w==0 and lo>0
    return Q(lo,S*den), Q(hi,S*den),Q(20,2**11*den)
def case(n):
    # Spectral coefficient 1/100 for the zero-threshold component. Both use the same normalization.
    a,b,err=massless(n)
    e=Q(1,100)
    hh=h(n)
    c=Q(5,32)**(n-1)*(h(1)+2*k())
    lo=e*a-(1-e)*(Q(3,8)**2*k())*err/Q(10,2**11)
    hi=e*b+(1-e)*(c+(Q(3,8)**2*k())*err/Q(10,2**11))
    assert 0<lo<=hi and k()>0
    Hmin=e*Q(1,n**11)
    Hmax=Hmin+(1-e)*hh*Q(3,8)**n
    H1min=e+(1-e)*h(1)/3
    H1max=e+(1-e)*h(1)*Q(3,8)
    def verdict(A,B):
        if B<1:return 'below'
        if A>1:return 'above'
        return 'unknown'
    def info(A,B):
        return [verdict(A,B),format(float(A),'.6g'),format(float(B),'.6g')]
    return dict(n=n,absolute=info(5**n*lo/H1max,5**n*hi/H1min),ratio=info(4**n*lo/Hmax,4**n*hi/Hmin))
def run():
    assert Q(186,100)**2<1+Q(31415,20000)**2
    assert sum(Q(186,100)**i/factorial(i) for i in range(11))>Q(32,5)
    assert P[4][0]==945 and P[5][0]==11*945
    assert all(5**n*massless(n)[1]<1 and 4**n*n**11*massless(n)[0]>1 for n in range(2,161))
    assert 4**161*161**11*massless(161)[1]<1
    assert 5**1024*massless(1024)[0]>1
    out=[case(n) for n in [*range(136,161),162,256,512,1024]]
    assert all(x['absolute'][0]=='below' and x['ratio'][0]=='above' for x in out[:25])
    assert out[-1]['absolute'][0]=='above' and out[-1]['ratio'][0]=='below'
    return dict(polynomials=P,massless_both_pass=[2,160],massless_ratio_fails=161,massless_absolute_fails=1024,cases=out)
if __name__=='__main__':print(json.dumps(run(),indent=2))
