"""Two positive mass-shell controls for the separated ratio. No Wilson simulation."""
from fractions import Fraction as Q
import json
from math import pi, log2
import numpy as np
from scipy.special import roots_legendre


def nodes(n,L):
    z,w=roots_legendre(n)
    return (z+1)*L/2,w*L/2


def ratio(n,T,m):
    # Energy shift u=(1+T)(E-m)=z^2, v=|p_y|/|p|. Remove exp[-(1+T)m].
    z,dz=nodes(n,8)
    v,dv=nodes(n,1)
    r=z*np.sqrt((2*m+z*z/(1+T))/(1+T))
    A=2*z*dz*np.exp(-z*z)*r**5/(1+T)
    F=np.sin(np.outer(r,v))**2
    C=A@(F@dv)
    B=A@((F*np.exp(-T/2*np.outer(r**2,1-v**2)))@dv)
    z2=z*np.sqrt((2*m+z*z/(1+2*T))/(1+2*T))
    D=(2*z*dz*np.exp(-z*z)*z2**5/(1+2*T))@(np.sin(np.outer(z2,v))**2@dv)
    # V has no propagation beyond the fixed physical time buffer of one.
    # Polar transverse variable z=sqrt(T)|p_perp|. This computes exp(m)*T V.
    y,dy=nodes(n,64)
    s=y[:,None]**2+z[None,:]**2/T
    E=np.sqrt(m*m+s)
    TV=(dy*np.sin(y)**2)@(s*s/E*np.exp(m-E))@(z*dz*np.exp(-z*z))
    assert 0<B<C and D>0 and TV>0
    return np.array([C*(T**(8 if not m else 4.5)),B/C,TV,T*B*B/(2*D*TV)])


def tests():
    rows=[]
    for m in (0,1):
        prev=None
        for T in (64,256,1024,4096,16384,65536):
            c=ratio(160,T,m)
            C,b,tv,r=ratio(256,T,m)
            assert np.max(abs(c/np.array([C,b,tv,r])-1))<2e-8
            power=7 if not m else 3.5
            exponent=None if prev is None else log2(prev/r)/2
            rows.append(dict(m=m,T=T,C_scaled=round(C,6),B_over_C=round(b,7),
                             TV_scaled=round(tv,7),eta_scaled=round(r*T**power,5),
                             exponent=None if prev is None else round(exponent,6)))
            prev=r
        assert abs(exponent-power)<.002
        assert abs(C/(1680 if m==0 else 35*np.sqrt(pi/2))-1)<.002
        assert abs(b-(1 if m==0 else float(Q(23,70))))<.002
    # Check the dyadic missing-step assertion with exact rationals.
    # X_{j+1}=X_j^2/a_j. Z_j is an upper bound on X_j. If log a has
    # slope >= log(a)-r log 2, the discounted cost is >= log(a/2).
    count=0
    for n in range(1,50):
        v=sum(Q(i,2**(i+1)) for i in range(n))
        assert v==1-Q(n+1,2**n)
        for p in (5,6,7,8,9):
            for i in range(1,20):
                k=Q(i,7)
                x=Q(1,5+i)
                h=Q(7,5)
                s=2**p*k*h**p*x
                assert 2**p*k*(2*h)**p*(k*h**p*x*x)==s*s
                count+=1
    return dict(kind='one-shell quadrature, illustrative only',checks=count,rows=rows)

if __name__=='__main__':print(json.dumps(tests(),indent=2))
