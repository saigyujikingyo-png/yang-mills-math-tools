"""Remove the fixed-boundary floor using a single *linear* reflection pair."""
import json
from fractions import Fraction as F
from itertools import product
import numpy as np

def rows(left,right,inside,reflected,theta=1):
    """Real, sample-by-word arrays. Return the full signed sample-by-word-by-word Gram."""
    if not (left.shape==right.shape==inside.shape==reflected.shape and left.ndim==2):
        raise ValueError('expected matching frames by words')
    def sym(x,y):return (x[:,:,None]*y[:,None,:]+y[:,:,None]*x[:,None,:])/2
    return sym(left,right)-theta*(2-theta)*sym(inside,reflected)

def signs():
    cases=0
    for x,k,r in product([F(1,3),F(4,5),F(9,10)],[0,1,2,4,9,20],[1,2,4]):
        n=2*k+1
        p=x**n
        b=x**r
        # Sum signs after pairing both values. Only the square of sqrt(p) is needed.
        # Independent rational derivation by conditional variance and Bayes.
        var=(1-p)*(1-b*b)/(1-p*b*b)
        U=1-var
        loss=U-b*b
        assert U>=b*b and loss==p*(1-b*b)**2/(1-p*b*b)>0
        assert loss>=p*(1-b*b)**2
        for steps in range(6):
            # Finite inverse formula with the exact unspent geometric tail.
            z=b*b
            rem=z**(steps+1)*(steps+2-(steps+1)*z)
            assert (1-z)**2*sum((j+1)*z**j for j in range(steps+1))+rem==1
        cases+=1
    x=F(4,5);n=41;r=1
    true=x**n
    filtered=true*(1-x**(2*r))**2
    left=filtered/(1-x**(n+2*r))
    assert left<F('1.379e-5')
    return dict(models=cases,inverse_terms=6*cases,x=.8,n=n,r=r,Cn=float(true),
          fixed_floor=float(x**(2*r)),upper=float(x**(2*r)+left),
          filtered_true=float(filtered),filtered_upper=float(left),
          filtered_ratio=float(left/filtered))
def matrices():
    cases=0
    for s in [1,2,3]:
        a=np.array([[4+s,1,2],[1,3+s,1],[1,1,4+s],[1,3,2+s]],dtype=object)*F(1)
        v=a/a.sum(1)[:,None]
        w=np.array([F(1,7),F(2,7),F(3,7),F(1,7)],dtype=object)
        pi=w@v
        P=(v.T*w)@v/pi[:,None]
        f=np.array([F(2),F(3),F(-1)],dtype=object)
        f-=pi@f
        def C(n):return pi@(f*(np.linalg.matrix_power(P,n)@f))
        for k,r in product([0,1,4],[1,2,3]):
            n=2*k+1; pr=np.linalg.matrix_power(P,r)
            # Joint mass of G, source, fixed outer slice. Perfect conditional redraw or keep.
            p0=(w[:,None]*(v@np.linalg.matrix_power(P,k)))[:,:,None]*pr[None,:,:]
            conditional=(p0*f[None,:,None]).sum(1)/p0.sum(1)
            b=pr@f
            outer=pr@f
            assert np.sum(p0*f[None,:,None]*outer[None,None,:])==C(2*r)
            for keep,t in product([F(0),F(1,3),F(1)],[F(-1),F(0),F(2,3),F(1)]):
                pred=(1-keep)*conditional[:,None,:]+keep*f[None,:,None]
                u=np.sum(p0*pred**2)
                correct=u-(2*t-t*t)*C(2*r)
                real=np.sum(p0*(pred-t*b[None,None,:])**2)
                signal=C(n)-2*t*C(n+2*r)+t*t*C(n+4*r)
                assert u>=C(2*r) and correct==real>=signal>=0
                # One noisy exterior word used twice leaves a strictly positive square cost.
                wrong=u-2*t*C(2*r)+t*t*C(0)
                assert wrong-correct==t*t*(C(0)-C(2*r))
                # Rebin G and use the noise-averaging operator without releasing the outer slice.
                pk=np.linalg.matrix_power(P,k)
                whole=(w[:,None,None,None,None]*v[:,:,None,None,None]*v[:,None,:,None,None]
                       *pk[None,:,None,:,None]*pr[None,None,None,:,:])
                total=F(0)
                rhs=F(0)
                for z in (slice(0,2),slice(2,4)):
                    m=whole[z]
                    mass=m.sum(0)
                    rb=np.divide((m*pred[z,None,None,:,:]).sum(0),mass,
                          out=np.full(mass.shape,F(0),dtype=object),where=mass!=0)
                    total+=np.sum(mass*rb**2)
                    rhs+=np.sum(m*(f[None,None,None,:,None]-t*b[None,None,None,None,:]))**2/m.sum()
                assert total-(2*t-t*t)*C(2*r)>=rhs>=0
                cases+=1
    return cases
if __name__=='__main__':
    q=np.random.default_rng(314159).normal(size=(4,12,3))
    c=np.array([.2,-.9,1.3])
    for a in (0.,.7,1.):
        assert np.max(abs(c@rows(*q,theta=a)@c-((q[0]@c)*(q[1]@c)-a*(2-a)*(q[2]@c)*(q[3]@c))))<1e-13
    print(json.dumps(dict(signs=signs(),both_gram_checks=matrices(),signed_rows=36),indent=2))
