"""Finite-scan profile upper test. The caller supplies completions at the true common prefix.
Numerical readout only. No routine here asserts stationarity, independence or exact rounding.
"""
import json,math
import numpy as np
from scipy.special import ive, logsumexp, roots_chebyu

def log_density(b,x):
    b=np.asarray(b,dtype=float);x=np.asarray(x,dtype=float)
    if b.ndim!=2 or b.shape[1]!=4 or not len(b) or not np.isfinite(b).all():
        raise ValueError('Expected a nonempty list of finite pin vectors of length four')
    if x.shape!=(4,) or abs(x@x-1)>1e-10:raise ValueError('Expected a unit quaternion')
    n=np.linalg.norm(b,axis=1)
    c=np.zeros_like(n);j=n>0
    c[j]=n[j]+np.log(2*ive(1,n[j])/n[j])
    return float(logsumexp(b@x-c)-math.log(len(b)))

def draw_pin(b,rng):
    b=np.asarray(b,dtype=float)
    if b.shape!=(4,) or not np.isfinite(b).all():raise ValueError('Invalid pin')
    while True:
        v=rng.standard_normal(4);v/=np.linalg.norm(v)
        if math.log1p(-rng.random())<=v@b-np.linalg.norm(b):return v

def one_factor(p,q,rng):
    # p and q are arrays of heat-bath fields, equal nonnegative weights in each list.
    choice=p if rng.integers(2) else q
    x=draw_pin(choice[rng.integers(len(choice))],rng)
    u=math.exp(-.5*abs(log_density(p,x)-log_density(q,x)))
    return 2*u/(1+u*u)

def product_sample(pairs,rng,binary=False):
    # Supply every stage, including the final one. Generate profile pairs independently
    # at fixed outer path, or meet the conditional-mean contract of PROFILES.md.
    v=1.
    for p,q in pairs:
        f=one_factor(p,q,rng)
        if binary:
            if rng.random()>f:return 1.
        else:v*=f
    return 1-v

def run():
    # Coaxial mixtures allow an independent one-dimensional integration.
    def pins(vals):return np.array([[u,0,0,0] for u in vals],dtype=float)
    x,w=roots_chebyu(160);w*=2/math.pi
    rng=np.random.default_rng(890123)
    pts=np.stack((x,np.sqrt(1-x*x),np.zeros_like(x),np.zeros_like(x)),axis=1)
    rows=[]
    for left,right in [([0],[0]),([2],[-2]),([2,-3,1],[0,1]),([15,-14],[13,-12,11])]:
        a,b=pins(left),pins(right)
        p=np.array([math.exp(log_density(a,v)) for v in pts])
        q=np.array([math.exp(log_density(b,v)) for v in pts])
        h=w@np.sqrt(p*q)
        assert max(abs(w@p-1),abs(w@q-1))<2e-13
        assert abs(h-w@((p+q)/2/np.cosh(.5*np.log(p/q))))<2e-13
        if left==[2]:assert abs(h-1/(math.exp(2)*ive(1,2)))<2e-13
        rows.append(float(f'{h:.11f}'))
    assert product_sample([(pins([0]),pins([0]))]*7,rng)==0
    a=pins([2,-3]);b=pins([-1,1.5])
    for bi in (False,True):
        for i in range(20):
            y=product_sample([(a,b)]*3,rng,binary=bi)
            assert 0<=y<=1
    # A fit from a single latent draw may be very noisy even for identical marginals.
    same=math.exp(-2)/ive(1,2)
    return dict(coaxial_affinities=rows,same_law_true_h=0,
                independent_one_pin_expected_h=round((1-same)/2,10),bounded_calls=40)
if __name__=='__main__':print(json.dumps(run(),indent=2))
