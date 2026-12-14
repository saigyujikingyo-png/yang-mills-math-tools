"""Numerical cross-checks for (29), (30) and (38). No production inputs."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import i0e, k1, roots_legendre

def green():
    a=quad(lambda t: i0e(2*t)**4,0,np.inf,epsabs=2.e-14,epsrel=2.e-13)[0]
    assert .154933389<a<.154933392
    return float(a)


def nodes(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2


def polarization(q,n):
    # Evaluate (J(0)-J(q))/q^2 by doing the first momentum integral exactly.
    # Parametrize the remaining positive octant by its largest coordinate.
    z,v=nodes(n)
    y=z[None,:,None]
    w=z[None,None,:]
    a=2*math.sin(q/2)
    total=0.
    for r in range(0, int(-math.log2(q))+29, 1):
        x=(math.pi*2**(-r-1))*(1.+z[:,None,None])
        f=4*(np.sin(x/2)**2+np.sin(x*y/2)**2+np.sin(x*w/2)**2)
        sh_sq=f*(4+f)
        numerator=(np.sin(x)**2+np.sin(x*y)**2+np.sin(x*w)**2)*(2+f)*(a/q)**2
        h=x**2*numerator/(sh_sq**1.5*(sh_sq+a*a))
        total+=np.einsum("ijk,i,j,k",h,v,v,v)*(math.pi*2**(-r-1))/math.pi**3
    return float(total)


def run():
    g=green()
    m=math.sqrt(24*g)
    def loss(x):
        return 1-(x*k1(x))**2
    I=quad(lambda x:loss(x)/x,0,1,epsabs=1.e-13)[0]
    II=quad(lambda x:x*k1(x)**2,1,np.inf,epsabs=1.e-13)[0]
    c=np.euler_gamma+.5-math.log(2)
    assert abs(I-II-c)<1.e-10
    coefficient=1/(96*math.pi**2)
    data=[]
    for j in (1,3,6,10,14,18):
        q=2.**-j
        val=polarization(q,16)
        assert abs(val-polarization(q,22))<1.e-11
        derivative=(polarization(q/2,16)-val)/math.log(2)
        data.append([j,round(val,11),round(derivative/coefficient,9)])
    assert abs(data[-1][-1]-1.)<1.e-7
    window=[]
    for j in (-5,-3,-1,0,2,4):
        r=2.**j
        v=quad(lambda x:loss(m*x)/x,r,2*r,epsabs=1.e-13)[0]
        window.append([j,round(v/math.log(2),10)])
    assert all(0<=x[1]<=1. for x in window)
    assert all(x[1]<=y[1] for x,y in zip(window,window[1:]))
    return dict(g4=round(g,12),m2=round(24*g,11),mass=round(m,11),
                bessel_constant=round(c,12),su2_finite_part=round(3*(math.log(m)+c)/(8*math.pi**2),12),
                windows=window,coefficient=round(coefficient,12),subtracted=data)

if __name__=="__main__":
    print(run())
