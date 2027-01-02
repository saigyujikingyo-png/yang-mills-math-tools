"""DU spherical integration controls. No production data."""
import numpy as np
from itertools import product
th = np.pi*np.arange(1,41)/41
s = np.cos(th)
W = 2*np.sin(th)**2/41
v,V = np.polynomial.legendre.leggauss(24)
x,y = s[:,None,None],s[None,:,None]
f = x*y+np.sqrt((1-x*x)*(1-y*y))*v
base = W[:,None,None]*W[None,:,None]*V/2
def trial(k,a,b,u):
    # P with separate external fields tests the two Laplacians only.
    p = base*np.exp(k*f+(a+u)*x+(b+u)*y)
    p /= p.sum()
    lhs = (a*a*(1-x*x)-3*a*x+b*b*(1-y*y)-3*b*y)/2
    rhs = (u*u*(1-(x*x+y*y)/2)+k*k*(1-f*f)-3*k*f+
           k*u*(1-f)*(x+y)-1.5*u*(x+y))
    assert abs((p*(lhs-rhs)).sum())<2.e-11
    assert np.max(abs(k*u*((x-f*y)+(y-f*x)-(1-f)*(x+y))))<1.e-12

def geometric():
    rng=np.random.default_rng(62)
    for _ in range(48):
        M=rng.uniform(2,100)
        n=np.array([1.,0.,0.,0.])
        q=n+rng.normal(size=4)/100
        q/=np.linalg.norm(q)
        assert abs(1-n@q-np.dot(q-n,q-n)/2)<1.e-13
        a = rng.normal(size=4)+2*M*n
        perp = np.linalg.norm(a[1:])
        length=np.linalg.norm(a)
        assert length<=2*M+abs(a[0]-2*M)+perp**2/(4*M)+1.e-12
        if a[0]>=M:
            w=W*np.exp(length*(s-1))
            mu=w@s/w.sum()*a[0]/length
            assert 2*(1-mu)<=3/M+perp**2/M**2+1.e-12

if __name__=="__main__":
    for args in product((.1,1.,4.),(.3,-.2),(.6,-1.),(0.,.6,4.)): trial(*args)
    geometric()
    print("DU: 36 paired Laplacians, 48 longitudinal and spherical bounds.")
