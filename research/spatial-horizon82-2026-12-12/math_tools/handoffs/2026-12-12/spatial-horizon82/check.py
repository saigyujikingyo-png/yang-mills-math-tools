#!/usr/bin/env python3
"""Independent checks of the shell argument and a lattice dispersion computation."""
from fractions import Fraction
from math import asinh, cos, exp, log, pi, sin, sqrt, sinh, ceil
import json
import numpy as np

def determinants():
    """Integral recursion, two solutions of the scalar Riccati equation."""
    F=Fraction
    count=0
    for q in range(2, 13):
        for p in range(1, q):
            x = F(p,q)
            a,b = F(0),F(1)
            for k in range(1,41):
                assert (x**(-k)-x**k)/(1/x-x) == b
                assert b == sum((x**(2*j+1-k) for j in range(k)), F(0))
                if k>=2:
                    assert 0 < a/b <= 1
                a,b=b,(x+1/x)*b-a
                count+=1
    return count

def powers():
    F=Fraction
    shell=F(11,20)
    radius=F(7,10)
    local_loss=min(2-2*radius,4*radius-2,radius,F(2,3))
    assert local_loss-shell == F(1,20)
    assert 2-2*shell >= shell and 1-shell/2 >= shell
    assert 1-3*shell/2==F(7,40)
    assert F(1,3)-F(1,40)> 1-radius > 1-3*shell/2
    assert 1-radius+shell==F(17,20)
    assert F(17,20)<1-F(1,10)
    assert F(1,8)>F(1,10)>F(1,40)>F(1,50)
    assert F(1,16)>F(1,50)
    return str(local_loss)

def leg(lo, hi, n):
    s,w=np.polynomial.legendre.leggauss(n)
    return lo+(hi-lo)*(.5+s*.5), w*(hi-lo)*.5

def shifts(theta,perp):
    """Stable exact four-term dispersion difference for a length-four axis."""
    t = theta/4
    z = 2*sin(t)
    y = 4*sin(t/2)**2
    def d(a,b):
        return np.sqrt(a+b)*np.sqrt(4+a)+np.sqrt(a)*np.sqrt(4+a+b)
    def diff(a,b):
        return 2*np.arcsinh(b/d(a,b))
    a=perp+2
    plus,minus=d(a,z),d(a,-z)
    # delta = plus - minus.
    delta=2*z*(np.sqrt(4+a)/(np.sqrt(a+z)+np.sqrt(a-z))+
               np.sqrt(a)/(np.sqrt(4+a+z)+np.sqrt(4+a-z)))
    p,q=z/plus,z/minus
    p2_q2=-z*z*delta*(plus+minus)/(plus*minus)**2
    sym=2*np.arcsinh(p2_q2/(p*np.sqrt(1+q*q)+q*np.sqrt(1+p*p)))
    return diff(perp,y)+sym+diff(perp+4,-y)

def kernel(L):
    # M=l=4, use the real weights for transverse (p,-p) pairs.
    v=4*np.sin(np.arange(L//2+1)*pi/L)**2
    A=(v[:,None]+np.array([0.,2.,4.])).reshape(-1)
    w=np.full((len(v),1),2.0)
    w[0]=1.0
    if not L%2:
        w[-1]=1.0
    W=(w*np.array([1.,2.,1.])).reshape(-1)*(16/L)
    def F(theta):
        return float(W@shifts(theta,A))
    return F

def infinite(theta,order):
    # Long-frequency integral with a logarithmic change above theta/4.
    u,w=leg(0,1,order)
    b=theta/4
    s=log(pi/b)
    frames=max(1,ceil(s/1.4))
    ell=s/frames
    v=ell*(np.arange(frames)[:,None]+u)
    z=b*np.exp(v)
    p=np.concatenate((b*u,z.ravel()))
    m=np.concatenate((b*w,(z*ell*w).ravel()))
    A=4*np.sin(p[:,None]/2)**2+np.array([0.,2.,4.])
    return float(m @ (shifts(theta,A) @ np.array([1.,2.,1.])))*(16/pi)

def residual(order,vmax):
    theta=exp(-vmax)
    c=2*pi*infinite(theta,order)/theta**2 - vmax
    nodes,w=leg(1,pi,order)
    d=sum(b/sqrt(2*infinite(t,order)) for t,b in zip(nodes,w))
    for i in range(4):
        nodes,w=leg(i*sqrt(vmax)/4,(i+1)*sqrt(vmax)/4,order)
        for t,b in zip(nodes,w):
            x=exp(-t*t)
            d+=2*b*(t*x/sqrt(2*infinite(x,order))-sqrt(pi))
    assert vmax+c>0
    d+=2*sqrt(pi)*(sqrt(vmax)-sqrt(vmax+c))
    return c,2*d

def finite(x,F,k):
    # Integrate both sides of theta=1/x; square-root at zero.
    nodes,w=leg(0,1,k)
    s=sum(b*(2*t/x)/sqrt(2*F(t*t/x)) for t,b in zip(nodes,w))
    nodes,w=leg(0,log(pi*x),k)
    return 2*(s+sum(b*exp(t)/(x*sqrt(2*F(exp(t)/x))) for t,b in zip(nodes,w)))

def correction():
    from scipy.integrate import quad
    from scipy.special import binom, zeta, k1
    import mpmath as mp
    low=sum(2*binom(.5,k)*(2*pi)**(2-2*k)*zeta(2*k-1,1)/(2*k-2)
            for k in range(2,17))
    def rem(y):
        return 4*sum(k1(j*y)/j for j in range(1,41))/y**2
    high=pi**2/3-quad(rem,1,44,epsabs=1e-13,epsrel=1e-13)[0]
    with mp.workdps(45):
        z=mp.mpf(10)**(-11)
        f=lambda z: 2**z*mp.gamma(z/2)**2*mp.zeta(z)/(2-z)
        analytic=float(2*mp.pi+(f(z)+f(-z))/2+1/z**2)
    assert abs(analytic-low-high)<3e-13
    return analytic

def check():
    # Independent determinant integral, includes odd long periods.
    from scipy.integrate import quad
    errors = []
    for L in [4,5,9,13,24]:
        for t in [0.021,0.14,0.5,1.5,2.7,pi]:
            def integrand(u):
                s=sin(t/2)**2
                return sum(
                  log(1+s/sinh(4*asinh(sqrt(sin(u/2)**2+sin(pi*i/L)**2+
                                          sin(pi*j/4)**2)))**2)
                  for i in range(L) for j in range(4))
            f=16/(L*pi)*quad(integrand,0,pi,epsabs=2e-10,epsrel=2e-10)[0]
            errors.append(abs(kernel(L)(t)-f))
    assert max(errors)<1.e-8
    c,d=residual(22,17)
    c1,d1=residual(17,13)
    assert max(abs(c-c1),abs(d-d1))<2e-7, (c,c1,d,d1)
    b=c+float(np.euler_gamma)-log(4*pi)-.5
    correction0=correction()
    next_term=sqrt(pi)*(-c*c/2-b*log(2/pi)+2*b+2*pi-correction0)
    data=[]
    for x in [1,4,16,64,256,1024,4096]:
        F=kernel(4*x)
        t0=finite(x,F,40)
        t1=finite(x,F,30)
        assert abs(t0-t1)<1.e-6, [x,t0,t1]
        row={'aspect':x,'integral':round(t0,8)}
        if x>1:
            s=log(x)
            a=4*sqrt(pi*s)
            r=a+d+2*sqrt(pi/s)*(log(s)+log(2/pi)+c-b*log(s)/(2*s))
            row.update({'main':round(a,8),'after_R20':round(t0-r,8),
                        'rescaled':round((t0-r)*s**1.5,8),
                        'after_R24':round(t0-d-4*sqrt(pi*(s+c))-
                            4*sqrt(pi/(s+b))*asinh(sqrt((s+b)/(2*pi)))+
                            sqrt(pi)*correction0/s**1.5,8)})
        data.append(row)
    return {'determinants':determinants(),'local_power':powers(),'dispersion':len(errors),
            'C0':round(correction0,10),'next_term':round(next_term,10),'M=l':4,'c':round(c,9),'D':round(d,9),'b':round(b,9),'samples':data}
if __name__=="__main__":
    print(json.dumps(check(),sort_keys=True,indent=2))
