"""Rational resolvent and linear-term checks. Exact harmonic derivatives."""
from fractions import Fraction as F
import math,json
import mpmath as mp
mp.mp.dps=60
def tail_certificate(t,r1,r2,target):
    # Fourier coefficients of 1 - 2pi w_b. Store one sign of each mode.
    from math import factorial
    for j,r in ((1,r1),(2,r2)):
        x=t*j*j/2
        term=x**41/factorial(41)
        upper=sum(x**k/factorial(k) for k in range(41))+term/(1-x/42)
        assert (2*x-1)>F(r,10**6)*upper
    pot={1:r1,-1:r1,2:r2,-2:r2}
    u={0:1};cost=F(1);coef=F(1,2)
    for n in range(1,33):
        u={k:sum(u.get(k-j,0)*v for j,v in pot.items()) for k in range(-2*n,2*n+1)}
        assert u[0]>=0
        cost-=coef*F(u[0],10**(6*n))
        coef*=F(2*n-1,2*n+2)
    assert cost>0 and 1-cost**2>target
    return dict(b_sq=str(t),modes=[r1,r2],powers=32,
             residual_millionths=int(10**6*(1-cost**2)),greater_than=str(target))
def circle():
    import numpy as np
    from scipy.integrate import quad
    pi=math.pi
    charge=0
    for q in [9,16,31,63,128]:
        theta=2*pi/q
        T=1/math.tan(theta)
        y=np.arange(q)
        phase=np.exp(1j*.17)
        z=np.cos(y*.32)+1j*np.sin(y*.41)
        r=np.fft.fft(z,norm='ortho')
        lam=phase*np.exp(2j*y*theta)
        h=(z-phase*np.roll(z,-2))/math.sqrt(2)
        assert np.max(abs(abs(np.fft.fft(h,norm='ortho'))**2-
                              (1-lam.real)*abs(r)**2))<2e-12
        for j in range(1,(q-1)//4+1):
            alpha=j*theta
            assert abs(np.vdot(z,phase**j*np.roll(z,-2*j))-
                       np.dot(abs(r)**2,lam**j))<1e-10
            for k in [-q,-1,0,2,2*q]:
                x=T*math.tan(alpha)
                assert abs(np.exp(2j*k*alpha-2j*k*math.atan(x/T))-1)<2e-12
                charge+=1
    out=[]
    for b in [.05,.2,.4,.65,1.,math.sqrt(3),2.,3.,4.]:
        def dens(x):
            return sum(u*u*math.exp(-u*u/2) for u in
                        [(x+2*pi*k)/b for k in range(-14,15)])/(b*math.sqrt(2*pi))
        def integral(f):return 2*quad(f,0,pi,epsabs=2e-13,epsrel=2e-13)[0]
        assert abs(integral(dens)-1)<1e-12
        c=(1-b*b)*math.exp(-b*b/2)
        assert abs(integral(lambda x:math.cos(x)*dens(x))-c)<1e-12
        I=integral(lambda x:math.sqrt(dens(x)/(2*pi)))**2
        assert 0<I<=min(16*b/(2*pi)**1.5,1-c*c/4)+1e-11
        out.append([round(b,9),round(I,9)])
    exact=[tail_certificate(F(64,25),433738,55218,F(1,7)),
           tail_certificate(F(3),446260,27266,F(5,36))]
    return dict(charges=charge,b_affinity=out,exact=exact)
def main():
    cases=0
    for i in range(1,21):
        r=F(i,21);c=r/(1-r)**2
        for j in range(-25,26):
            z=F(j,25)
            assert (1-r)**2/(1-2*r*z+r*r)==1/(1+2*c*(1-z))
            for J in [0,1,2,9]:
                assert (1-r)/(1+r)*(1+2*sum(r**k for k in range(1,J+1)))+2*r**(J+1)/(1+r)==1
                cases+=1
    dual=0
    for i in range(1,11):
        m=F(i,10)
        for j in range(-15,16):
            C=F(j,10)
            for l in range(max(0,-j),21):
                E=F(l,10);B=m*(C+E)
                assert max(B-C,0)-max(-C,0)<=m*E
                dual+=1
    count=0
    for T in map(mp.mpf,[10,30,150]):
        for H in (mp.mpf('0.1'),mp.mpf('1.5'),mp.mpf('7')):
            for k in range(-7,8):
                f=lambda x:mp.cos(2*k*mp.atan(x/T))*mp.exp(-H*(mp.sqrt(T*T+x*x)-T))
                p2=H/T+4*k*k/T**2
                p4=3*H**2/T**2+(3+24*k*k)*H/T**3+(16*k**4+32*k*k)/T**4
                assert abs(mp.diff(f,0,2)+p2)<mp.mpf('1e-45')
                assert abs(mp.diff(f,0,4)-p4)<mp.mpf('1e-45')
                R=mp.mpf(3);angle=mp.atan(R/T)
                g=lambda x:mp.exp(-2j*k*mp.atan(x/T)-H*(mp.sqrt(T*T+x*x)-T))
                assert abs(mp.exp(2j*k*angle)*g(R)-mp.exp(-H*(mp.sqrt(T*T+R*R)-T)))<mp.mpf('1e-45')
                count+=1
    print(json.dumps(dict(resolvent=cases,positive_part=dual,rotation=circle(),
        angle_derivatives=count,precision=mp.mp.dps,uniform_physical_input=False),indent=2))
if __name__=='__main__':main()
