"""Numerical controls for the integrated finite-sweep upper bound. Coaxial SU(2) pin mixtures."""
from math import pi,ceil,log
import numpy as np
from scipy.special import i1,roots_chebyu
import json
from scan import rule

def fit(m,n,odd=0):
    if not n:return float(m[odd]),[1.]
    i=np.arange(n+1)
    h=m[odd+i[:,None]+i[None,:]]
    b=np.eye(n+1)[:,:n];b[-1,:]=-1
    a=np.zeros(n+1);a[-1]=1
    c=a-b@(np.linalg.pinv(b.T@h@b,rcond=1e-12)@(b.T@h@a))
    assert abs(sum(c)-1)<1e-8
    return float(c@h@c),c.tolist()

def example(h,w,N):
    # Endpoint profiles are k_+, k_- and their reversal on the same hidden coin.
    x,r=roots_chebyu(N);r*=2/pi
    a,b=np.exp(h*x)*h/(2*i1(h)),np.exp(-h*x)*h/(2*i1(h))
    p=w*a+(1-w)*b;q=w*b+(1-w)*a
    kl=float(r@(p*np.log(p/q)))
    assert abs(r@a-1)+abs(r@b-1)<2e-12
    m=np.zeros(10);base=0.
    grid=rule(2**ceil((2*h)/log(2)))
    for s,c in grid.items():
        s,c=float(s),float(c)
        u=s*a+(1-s)*b;v=(1-s)*a+s*b
        z=w*u+(1-w)*v;d=p-q
        mu=d*d/z
        var=w*(1-w)*u*v/z*((a-b)/u-(b-a)/v)**2
        eigen=1-.5*z/np.maximum(u,v)
        assert eigen.min()>.4999999 and eigen.max()<1
        assert np.allclose(mu+var,(a-b)**2*(w/u+(1-w)/v))
        base+=c*(r@mu)
        for j in range(len(m)):m[j]+=c*(r@(mu+var*eigen**j))
    assert kl-5e-12<=base<=1.125*kl+5e-12
    rows=[fit(m,i,j)[0] for i in range(4) for j in (0,1)]
    assert min(rows)>=base-1e-10
    assert all(v<=u+1e-10 for u,v in zip(rows,rows[1:]))
    return np.array([kl,base,*rows]),fit(m,2,1)[1],len(grid)

def main():
    out=[]
    for h,w in [(2,.5),(2,.625),(6,.75),(6*2.299188,.625),(6*2.510363,.625)]:
        y,c,m=example(h,w,256)
        y2,c2,_=example(h,w,384)
        assert np.max(abs(y-y2))<1e-8
        def f(t):return float('%.8g'%t)
        out.append(dict(pin=h,prior=w,nodes=m,kl=f(y[0]),exact_secant=f(y[1]),
                        upper_by_max_lag=[f(a) for a in y[2:]],degree2_odd=[f(a) for a in c]))
    return dict(scope='Numerical two-component single-link controls, fixed coefficient across s and x. No box inference.',cases=out)
if __name__=='__main__':print(json.dumps(main(),indent=2,sort_keys=True))
