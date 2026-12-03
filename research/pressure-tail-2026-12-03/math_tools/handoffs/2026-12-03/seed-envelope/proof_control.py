import numpy as np
from math import exp,sqrt,atan,sin,cos
from itertools import product
# Gap 2, observed limiting exponent 1/2. Keep the insertion fixed on both circles.
for R in (8,16,32,64):
    e=exp(-4*R)
    a=.5*atan(e)
    E0=-(e*e)/(1+sqrt(1+e*e))
    E=(0.,2-2*E0,2.5-E0)
    def gram(P,t):
        Z=sum(exp(-P*x) for x in E)
        Y=0.
        for k,u in enumerate((sin(a),cos(a))):
            Y+=u*u*(exp(2*R-(P-t)*E[k]-t*E[2])+exp(2*R-(P-t)*E[2]-t*E[k]))
        return Z,Y/Z
    z,c=gram(R,1)
    q,d=gram(R+1,1)
    print(R,c,gram(R,2)[1]/c,c-q*d/z)
assert abs(c-exp(-.5))<1e-11
assert abs(c-q*d/z-(1-exp(-2))*exp(-.5))<1e-11
# Finite complex band, arbitrary non-symmetric entries.
r=np.random.default_rng(31)
l=np.array([1.,.82,.57,.29,.15])
B=r.normal(size=(5,5))+1j*r.normal(size=(5,5))
w=2
def terms(L,t):
    Z=(l**L).sum()
    b=(l**(L-w))@B.diagonal()/Z
    Y=B-b*np.diag(l**w)
    a=(l**(L-t-w))[:,None]*(l**(t-w))[None,:]*abs(Y)**2/Z
    return Z,a.sum(),a[1:].sum(),a[0,1:].sum()
for L,h,t in product([18,27,36],[1,3,6],[3,4,5]):
    z,c,r0,v=terms(L,t)
    q,d,_,_=terms(L+h,t)
    assert (1-l[1]**h)*r0-1e-14<=c-q*d/z<=z*r0+1e-14
    _,c1,r1,_=terms(L,t+h)
    assert c1<=l[1]**h*c+z*r1+1e-14
print('centered inequalities passed')
