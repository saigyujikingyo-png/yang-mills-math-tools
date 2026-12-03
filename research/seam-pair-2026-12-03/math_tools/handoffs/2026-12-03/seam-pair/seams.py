"""Independent trace, signed displacement, DFT and phase checks."""
import numpy as np
import math,json
from fractions import Fraction as F
from itertools import product
def tables():
    rng=np.random.default_rng(3001275)
    checks=wrong=sym=0
    for n in range(4,21):
        U=np.roll(np.eye(n),-1,axis=0)
        S=.6*np.eye(n)+.4*np.ones((n,n))/n
        S4=np.linalg.matrix_power(S,4);S8=S4@S4
        W=np.exp(-2j*np.pi*np.outer(np.arange(n),np.arange(n))/n)/np.sqrt(n)
        for mode in range(6):
            B=rng.integers(-7,8,size=(n,n)).astype(float)
            if mode==0:B=(B+B.T)
            d=np.sum(B*B)
            amp=W@B@W.conj().T
            p=np.abs(amp)**2/d
            for t in range(1,n):
                C=np.linalg.matrix_power(U,t)
                a,b,c=[np.trace(m)/d for m in (B.T@C@B,B.T@B@C,B.T@C@B@C.T)]
                phi=np.arange(n)*2*np.pi*t/n
                E=np.cos(phi)
                one=(p*E[:,None]).sum();two=(p*E[None,:]).sum()
                three=(p*np.cos(phi[:,None]-phi[None,:])).sum()
                assert max(abs(a-one),abs(b-two),abs(c-three))<1e-12
                assert abs(np.sum(B*np.roll(B,(-t,-t),axis=(0,1)))/d-c)<1e-13
                if mode==0:
                    assert abs(a-b)<1e-12;sym+=1
                w=np.trace(B.T@C@B@C)/d
                if abs(w-c)>1e-7:wrong+=1
                bound=(p*2*np.abs(np.sin((phi[:,None]-phi[None,:])/2))).sum()
                assert abs(a-b)<=bound+1e-12 and bound**2<=2*(1-c)+1e-12
                Z=np.trace(S8);R=np.trace(C@S8)
                assert 0<R<Z and abs((a*d/R)*(R/Z)/(d/Z)-a)<1e-12
                assert abs(np.trace(S4@C@S4)/np.sum(S4*S4)-R/Z)<1e-12
                checks+=1
    return dict(trace_rows=checks,wrong_direction_caught=wrong,self_adjoint_rows=sym)
def sharp():
    cnt=0
    for i in range(1001):
        p=math.pi*(i-500)/500
        x=math.copysign(-math.pi/2,-p)+p/2
        y=x-p
        assert abs(math.cos(x)-math.cos(y)-2*abs(math.sin(p/2)))<2e-14
        for j in range(40):
            z=math.pi*j/20
            f=lambda a:math.cos(a)+math.cos(3*a)/18
            assert abs(f(z+p)-f(z))<=math.sqrt(3)/2*abs(p)+1e-14
            cnt+=1
    for i in range(-300,301):
        u=F(i,300)
        assert F(3,4)-(F(3,2)*u-F(2,3)*u**3)**2==(4*u*u-3)**2*(3-u*u)/36
    return dict(sharp_angles=1001,two_seam_tests=cnt,slope_identities=601)
if __name__=='__main__':print(json.dumps(dict(**tables(),**sharp()),sort_keys=True,indent=2))
