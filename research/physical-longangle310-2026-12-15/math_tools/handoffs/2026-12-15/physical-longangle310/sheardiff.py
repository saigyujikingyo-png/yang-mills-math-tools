"""Test the oscillatory geometry and constants in L9–L14. No thermal-root extrapolation."""
from fractions import Fraction as F
import cmath
import math
from itertools import product


def gaussian_check():
    # Simpson on the real axis. Signed e^(-z x) times oscillatory phase.
    n=3072
    h=24/n
    samples=[(j*h-12,(1 if j in (0,n) else 2 if j%2==0 else 4)*
              h/(3*math.sqrt(2*math.pi))) for j in range(n+1)]
    cases=negative=0
    for zi, yi in product(range(-6,7),range(-40,41)):
        z,y=zi/8,yi/5
        value=sum(w*cmath.exp(-.5*x*x-z*x+1j*y*x) for x,w in samples)
        ref=cmath.exp(.5*(z-1j*y)**2)
        assert abs(value-ref)<1e-12
        negative+=ref.real<0
        if abs(z)<1/8 and abs(y)<=math.pi/5:
            assert ref.real>0.5
        cases+=1
    assert negative>0
    return cases, negative


def phase_check():
    tests=0
    for m,i,j,w in product((4,6,10,14,25,31,100),range(-20,21),
                           range(-5,6),(-300,-17,-16,16,17,300)):
        T=F(m)
        eps=F(1,128*m*m)
        x=i*T*eps/20
        y=j*eps/5
        d=(1+x)**2+y**2
        assert abs(2*d-2)<=6*T*eps and d<2
        ratio=2+w*T*eps   # l/k
        signed=(1-ratio/(2*d))*(-1 if w>0 else 1)
        assert signed>=2*T*eps
        if y:
            phase_im=y-ratio*y/(2*d)
            assert (phase_im*(-1 if y*w>0 else 1))>=abs(y)*2*T*eps
        tests+=1
    return tests


def contour_check():
    # Check the exact sign including both vertical sides in L10.
    cases=0
    for k,l,q in product((30,100,200),(-100,-3,0,13,110,470), (15,25,45)):
        if abs(2*k-l)<k/2:
            continue
        s=0.01
        R=4*s
        Y=s if l<2*k else -s
        def f(v):
            return cmath.exp(-v**2/(2*s*s)+2j*math.pi*(k*v+l*(.5/(1+v)-1))/q)/s
        def integrate(a,b):
            n=640
            h=(b-a)/n
            return h*(f(a)+f(b)+sum((2 if j%2==0 else 4)*f(a+j*h)
                                     for j in range(1,n)))/3
        bare=integrate(-R,R)
        shifted=(integrate(-R,-R+1j*Y)+integrate(-R+1j*Y,R+1j*Y)+
                 integrate(R+1j*Y,R))
        assert abs(bare-shifted)<2e-9
        assert abs(shifted-integrate(-R+1j*Y,R+1j*Y))<=2*math.exp(-7.5)
        cases+=1
    return cases


def cost_check():
    checks=0
    for a in range(4,100):
        for i,j in product(range(1,(a+1)//2),repeat=2):
            if i>=j:
                continue
            nu=F(i,a)
            eps=F(j,a)
            z=(eps+nu)/2
            eta=(z-nu)/3
            alpha=F(1,2)-z
            assert 0<alpha<F(1,2) and z-eta==nu+2*eta
            assert 1-alpha==F(1,2)+z<F(1,2)+eps and 1-2*alpha>0
            assert (F(1,2)+z)-alpha==2*z
            checks+=1
    return checks


if __name__=="__main__":
    print("L9 Fourier-Gaussian finite comparisons, negative examples",gaussian_check())
    print("L10 signed phases",phase_check(),"contours",contour_check(),
          "L13–14 exponents",cost_check())
