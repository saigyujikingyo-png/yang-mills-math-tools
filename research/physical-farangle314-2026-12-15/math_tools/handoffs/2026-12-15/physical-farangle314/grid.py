"""Local checks of G4/G6/G8/G10, J1 and the counterexample. No sampling."""
from cmath import exp as phase
from fractions import Fraction as Q
from math import cos, exp, fsum, log, pi, sqrt

def window(b, w):
    return 3*b if w == 0 else (cos(2*pi*b*w)-cos(4*pi*b*w))/(2*b*pi*pi*w*w)

def sample():
    cnt, far, worst = 0, 0, 0.0
    for T in (256, 1024, 4096):
        for a in (0, 1, 3, 5, 7, 8):
            delta = a/8
            j = T - 5
            q = j + delta
            t = T/q
            for sig in (-1., 0., .5):
                mu = T*sig
                for b in (1/64, 1/32, 1/8):
                    for k in (0, round(j*j*b), round(1.5*j*j*b), round(.25*j*j), j*j, 2*j*j):
                        s0, s1 = 0j, 0j
                        for r in range(-(T//4), T//4):
                            w = r+delta
                            v = k/(q*q)
                            L = exp(-5*w*w/T)
                            z = w/(q*q-w*w)
                            s0 += window(b,w)*L*phase(mu*(T*q/(q*q-w*w)-t)+2j*pi*k*z)
                            s1 += window(b,w)*L*phase(mu*t*w*w/(q*q-w*w)+2j*pi*(v*w+v*w**3/(q*q-w*w)))
                        worst = max(worst, abs(s0-s1))
                        assert abs(s0-s1) < 3e-12 and abs(s0) <= 1+2e-12
                        if T==4096 and k==0 and b>=1/8:
                            assert abs(1-s0)<1e-11
                        if T>=1024 and b<=1/32 and k==round(.25*j*j):
                            assert abs(s0)<2e-11
                            far += 1
                        cnt += 1
    return cnt, far, worst

def geometry():
    n=0
    for j in range(6,24):
        for r in range(-j//3,j//3):
            for a in range(7):
                for d in (Q(1,13),Q(2,11)):
                    T=Q(4*j+5,3)
                    w=r+Q(a,7)
                    q=j+Q(a,7)
                    def theta(e):
                        return (w+e)/((q+e)**2-(w+e)**2)
                    def heat(e):
                        return T*(q+e)/((q+e)**2-(w+e)**2)
                    assert theta(d)-theta(0)==d/((q+w)*(q+w+2*d))
                    assert heat(0)-heat(d)==T*(theta(d)-theta(0))
                    assert theta(0)+heat(0)/T==1/(q-w)
                    n+=1
    return n

def saddle():
    n=0
    # Evaluate the two forms of the exponent on the imaginary axis and their signs.
    for T in (128,1024,4096):
        for a in (.9,1.,1.125):
            for d in (-2.,0.,.75):
                for v in (-.25,0.,.25):
                    for f in (-.07,-.03,0.,.03,.07):
                        def dp(y):
                            e=a*a+y*y
                            return 10*y-2*d*y*a*a/e**2+2*pi*v*y*y*(3*a*a+y*y)/e**2+2*pi*f
                        left, right = -.13, .13
                        assert dp(left)<0<dp(right)
                        for _ in range(55):
                            m = (left+right)/2
                            if dp(m)>0: right=m
                            else: left=m
                        assert abs(dp(m))<1e-14
                        g = 5*m*m-d*m*m/(a*a+m*m)+2*pi*v*m**3/(a*a+m*m)+2*pi*f*m
                        def ex(z):
                            return -5*z*z + d*z*z/(a*a-z*z)+2j*pi*v*z**3/(a*a-z*z)-2j*pi*f*z
                        assert abs(g-ex(1j*m))<1e-15 and g<=1e-14
                        total=0j
                        step=.07/sqrt(T)
                        for i in range(-90,91):
                            z=i*step+1j*m
                            if abs(z.real)>.22: continue
                            total+=phase((ex(z)-g)*T)
                        assert abs(total.imag)<2e-12 and total.real>5
                        n+=1
    return n

def fourth():
    n=0
    # Compact scaled points, trapezoid on two sides of Poisson.
    def g(x):
        return fsum(exp(-(j/50)**4)*cos(x*j/50)/50 for j in range(-120,121))
    for T in (6,15,29):
        step=2*pi/T**1.25
        weights=[g(step*k)**2 for k in range(-int(35/step),int(35/step)+1)]
        cnt=len(weights)//2
        total=fsum(weights)
        for h in (-.27,-.05,0.,.23):
            for v in (0.,.091,.37,.4):
                lhs=sum(w*phase(2j*pi*(h+1j*v)*(k-cnt)/T) for k,w in enumerate(weights))/total
                p=(h+1j*v)*T**.25/2
                # Integral of exp(-(u-p)^4-(u+p)^4).
                rhs=sum(phase(-(j/50-p)**4-(j/50+p)**4) for j in range(-120,121))
                rhs/=fsum(exp(-2*(j/50)**4) for j in range(-120,121))
                assert abs(lhs-rhs)<1e-9
                if h==0:
                    y=(v*T**.25)**2/4
                    for j in range(-70,71):
                        z=j/16
                        assert abs(2*((z+1j*sqrt(y))**4).real-
                                   (2*(z*z-3*y)**2-16*y*y))<2e-12
                    assert lhs.real>0
                n+=1
        for q in (1,2,3):
            for r in range(q):
                for y in (-.05,.1):
                    def pressure(t):
                        return log(fsum(w*exp(2*pi*(k-cnt)*t/T)
                                   for k,w in enumerate(weights) if (k-cnt)%q==r))/T
                    assert pressure(y+.04)+pressure(y-.04)>2*pressure(y)
                    n+=1
    return n

if __name__=="__main__":
    print("G2/G10 exact",geometry(),"sample grid, off-band, residual",sample())
    print("G8 finite checks",saddle(),"quartic model checks",fourth())
