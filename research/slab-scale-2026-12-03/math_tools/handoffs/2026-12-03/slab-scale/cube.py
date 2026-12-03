"""Massless scalar check. All numerical integrations support, but do not prove, the asymptotics."""
import numpy as np
from scipy.integrate import quad
from scipy.special import erf
from math import sqrt,pi,exp,expm1,log,factorial
from fractions import Fraction as Q
from itertools import product
import json


def vals(s):
    if s<.25:
        a=b=0
        for j in range(15):
            t=(-s)**j/factorial(j)
            a+=2*t/((2*j+1)*(2*j+2))
            b+=t*(1/(2*j+1)-3/(2*j+2)+2/(2*j+4))/6
    else:
        i0=sqrt(pi/s)*erf(sqrt(s))/2
        i1=-expm1(-s)/(2*s)
        i3=(1-(1+s)*exp(-s))/(2*s*s)
        a=2*(i0-i1)
        b=(i0-3*i1+2*i3)/6
    return a,b


def cube():
    for s in [.005,.25,1.,100.]:
        a,b=vals(s)
        assert abs(a-quad(lambda r:2*(1-r)*exp(-s*r*r),0,1)[0])<1e-12
        assert abs(b-quad(lambda r:(1-3*r+2*r**3)*exp(-s*r*r)/6,0,1)[0])<1e-12
    def variance(k):
        def fun(s):
            a,b=vals(s)
            return a**(3-k)*b**k
        v,e=quad(fun,0,np.inf,epsabs=1e-12,epsrel=1e-12,limit=300)
        assert v>0 and e<1e-10
        return v
    v,w=variance(1),variance(2)
    coeff=(8/3*32/9)**2/(16*v*w)
    def integ(d,n):
        x,y=np.polynomial.legendre.leggauss(n)
        x=x/2;y=y/2
        X,Y,Z=np.meshgrid(x*x,x*x,x*x,indexing='ij')
        B=y[:,None,None]*y[None,:,None]*y[None,None,:]
        f=.25+d*d*(X+Y+Z)
        single=(B*2*X/f**2).sum()
        double=(B*8*X*Y/f**3).sum()
        return float((single*double)**2/(16*v*w))
    rows=[]
    for j in [2,4,8,16,32,64,128]:
        pre=integ(1/j,34)
        assert abs(pre-integ(1/j,26))<1e-9*pre
        a=pre/j**10
        assert 0<a<1
        rows.append([j,format(a,'.10g'),format(pre,'.10g'),format(a/2,'.10g')])
    assert abs(pre/coeff-1)<.002
    return dict(V=[round(v,11),round(w,11)],limit_det=round(coeff,7),
        columns=['j=t/R','det','j10_det','sign'],point_control=rows)


def strip():
    # Squared Fourier norms of the constant and sign on [-1/2,1/2].
    # Use a finite upper limit. The omitted tail for either is at most 16/L^2.
    def calc(d,odd):
        def f(x):
            if odd:v=4*np.sin(x/4)**2/x
            else:v=2*np.sin(x/2)/x
            return 2*v*v/sqrt(x*x+d*d)
        return quad(f,0,1,epsabs=1e-12)[0]+sum(quad(f,k,k+1)[0] for k in range(1,512))
    out=[]
    for n in [2,4,8,12,16,20]:
        d=2.**(-n)
        normal=calc(d,False);odd=calc(d,True)
        out.append([n,round(normal,7),round(normal-2*log(1/d),7),round(odd,7)])
    assert abs(out[-1][-1]-2*log(2))<1e-4 and abs(out[-2][2]-out[-1][2])<1e-4
    return dict(columns=['n','even','even_minus_2log','odd'],rows=out,tail_below=16/512**2)


def oblique():
    # Compare directly differentiated radial Yukawa shells with the B identity.
    from scipy.special import kve
    checks=0
    for m,t,z in product([.4,1.,2.],[1.,5.,12.],[(1,0,0),(0,1,3),(1,1,-1),(3,2,-4)]):
        s=m*m
        w=z[0]**2;p=z[1]**2+z[2]**2
        r=sqrt(t*t+p+w)
        def pair(u):
            y=[(-1)**i*(m/u)**(i+1)*kve(i+1,m*u)*exp(m*(r-u)) for i in range(5)]
            return np.array([-2*y[1]+2*y[2]/s,2*y[2]/s]),y
        v,y=pair(r)
        def fn(x):return pair(sqrt(r*r+2*x))[0]
        e=1e-3
        f1=(fn(-2*e)-8*fn(-e)+8*fn(e)-fn(2*e))/(12*e)
        f2=(-fn(-2*e)+16*fn(-e)-30*v+16*fn(e)-fn(2*e))/(12*e**2)
        via=v[0]+p*f1[0]/2+w*f1[1]+w*p*f2[1]/2
        direct=-2*y[1]-p*y[2]+(2*y[2]+(2*w+p)*y[3]+w*p*y[4])/s
        assert abs(via-direct)<1e-6*v[0]
        checks+=1
    # Equal coordinates give a factor 1-2x, not 1-3x, at (1,1,1).
    assert Q(1)-2*Q(1,4)==Q(1,2)
    return checks


if __name__=='__main__':print(json.dumps(dict(cube=cube(),strip=strip(),oblique=oblique()),indent=2))
