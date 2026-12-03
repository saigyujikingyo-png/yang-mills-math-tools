"""Controls for the continuum trace, real-arm Gram and the two-letter reset."""
import json
import numpy as np
from scipy.linalg import eigvalsh,toeplitz

def physical():
    tests=0
    # No zero modes dropped in the cost. Only the energy denominator omits zero.
    for n in (3,5,8,13):
        for endpoint in (0.,.00001,.05):
            E=np.r_[endpoint,np.geomspace(.09,12,n+2)]
            mu=(np.arange(len(E))+1.)**(-1.3)
            mu/=mu.sum()
            for h in (.05,1.,3.):
                for m in (3,9,35):
                    t=np.linspace(0.,2.,m)**1.35
                    L=t.max()
                    a,b=.09,12.
                    lam=(a*b)**.5
                    alpha=(a/b)**.5*mu[(E>=a)&(E<=b)].sum()
                    e=E[E>0]
                    co=(lam-e)
                    J=(co**2*(-np.expm1(-2*e*L))/(2*e)
                         -2*lam*co*(-np.expm1(-e*L))/e+lam**2*L)/(2*lam)
                    cap=mu[E>0]@(J/(-np.expm1(-e*h)))/alpha
                    diff=np.abs(t[:,None]-t)
                    K=mu@np.exp(-diff[...,None]*E).transpose(0,2,1)
                    ref=np.exp(-lam*diff)
                    assert np.linalg.eigvalsh(K-alpha*ref)[0]>-1e-12
                    # Test on orthonormal positive-energy coordinates without whitening a Hankel matrix.
                    Z=(mu[E>0]/(-np.expm1(-e*h)))[:,None]**.5*np.exp(-np.outer(e,t))
                    vals=np.linalg.eigvalsh(Z@np.linalg.solve(K,Z.T))
                    assert vals[:-1].sum()<=cap+1e-9
                    tests+=1
    return tests
def finite():
    count=0
    for b in (.1,.42,.8,.99):
        for n in range(2,15):
            x=np.linspace(.03,b,n)
            mu=(1+np.arange(n))**(-1.5)
            mu/=mu.sum()
            m=mu@(x[:,None]**np.arange(65))
            r=m[1]
            v=m[2]-r*r
            ell=(mu*x)@((x-r)**2)/v
            a=v/(1-r*r)
            u=(r*(1-a)+np.sqrt((r*(1-a))**2+4*a))/2
            stretch=(1+r)**2*(ell+a*r)**2*(1+u*b)/((1-u*u)*(1-u*b)*(1-b*b))
            A=np.array([[1,r],[r,m[2]]])
            K=toeplitz(m[:2])
            for R in (1,3,17,101):
                Kr=A+(K-A)/R
                val=eigvalsh(A@np.linalg.solve(Kr,A),A)
                assert abs(val[0]-R*v/(R*v+1-m[2]))<5e-11 and abs(val[1]-1)<1e-12
            d=m[2:]-r*m[1:-1]-a*(m[:-2]-r*m[1:-1])
            assert abs(d[0])<1e-13 and abs(d[1]-v*(ell+a*r))<1e-13
            assert d.min()>-1e-13
            for j in (2,4,16,64):
                W=toeplitz(m[:j])
                rawn=m[1:j+1]-r*m[:j]
                obs=rawn@np.linalg.solve(W,rawn)/v
                assert a-1e-11<=obs<=a*(1+stretch)+1e-11
                rem=np.r_[0.,d[:j-1]]
                assert abs(obs-a-rem@np.linalg.solve(W,rem)/v)<1e-11
                count+=1
    return count
def path():
    # Nonreversible deterministic cycle, signed averaging.
    for n in range(3,18):
        rng=np.random.default_rng(100+n)
        z=rng.normal(size=(n,4))
        w=np.array([1.25,-.5,.125,.125])
        v=[np.roll(z,j,axis=0) for j in range(len(w))]
        avg=sum(t*y for t,y in zip(w,v))
        K=z.T@z
        for i in range(len(w)):
            for j in range(i):
                d=v[i]-v[j]
                K-=w[i]*w[j]*d.T@d
        assert np.max(abs(avg.T@avg-K))<1e-12
    return n-2
print(json.dumps(dict(continuous_trace_float=physical(),same_past_float=finite(),
                      signed_cycle_float=path()),indent=2))
