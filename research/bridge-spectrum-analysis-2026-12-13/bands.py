"""A double-wall spectrum check. Numerical diagnostics, not a Wilson gap proof."""
from __future__ import annotations
from itertools import product
from math import acos, cos, log, pi, sqrt, exp
from fractions import Fraction as F
import numpy as np


def purity(p):
    s = np.linalg.svd(np.sqrt(p),compute_uv=False)
    return float((s**4).sum())


def angle_lower(p,delta):
    if not (0 <= p <= 1 and delta >= 0):
        raise ValueError("purity or entropy loss out of range")
    return max(0.0,p**0.25*exp(-delta/2) -
               sqrt((1-sqrt(p))*(-np.expm1(-delta))))**4


def lower_rational(p,delta,scale=10**24):
    """Rational loss. exp(-delta/2) >= 1-delta/2. No floating-point roots."""
    from math import isqrt
    p,delta = F(p),F(delta)
    if not (0 <= p <= 1 and delta >= 0 and scale > 0):
        raise ValueError("invalid angle arguments")
    def low(t):
        return F(isqrt((t*scale*scale)//1),scale)
    v = low(p)
    z = (1-v)*min(F(1),delta)
    w = low(z)
    return max(F(0), low(v)*max(0,1-delta/2)-w-(w*w<z)*F(1,scale))**4


def _kl(a,b):
    # Use the compensated divergence a log(a/b) - a + b.
    # The plain sum of signed terms loses the 0.3**32 example in float64.
    from math import fsum
    def contribution(x,y):
        if x==0:
            return y
        d=(x-y)/y
        if abs(d)<.001:
            return y*fsum((-d)**k/(k*(k-1)) for k in range(2,11))
        return x*log(x/y)-x+y
    return fsum(contribution(float(x),float(y)) for x,y in zip(a.flat,b.flat,strict=True))


def binary_bridge(l,theta,h,k0,k1):
    """Stationary two-state chain. Each readout uses a centre and both arms."""
    if not 0<=2*h<l or not 0<=theta<1:
        raise ValueError("separate the two bands")
    def K(t):
        return (1+theta**t*np.array([[1.,-1.],[-1.,1.]]))/2
    W,H,A = K(l),K(h),K(l-2*h)
    Z = np.trace(K(2*l))
    ratio = np.trace(K(2*l-4*h))/Z
    x,y,u,v,r,s = np.indices((2,)*6).reshape(6,-1)
    base = W[x,y]**2/Z*H[x,u]*H[y,v]*H[x,r]*H[y,s]
    b1,b2 = A[u,v]/W[x,y],A[r,s]/W[x,y]
    assert abs(base@b1**2-ratio)<1e-11
    mass = base*b1*b2
    g = np.zeros((2,2,2,2))
    c0 = .15 + .5*(k0*(u==r)+(1-k0)*(x==u))
    d0 = .15 + .5*(k1*(v==y)+(1-k1)*(s==v))
    for c,d in product(range(2),repeat=2):
        np.add.at(g[:,c,:,d],(x,y),mass*(c0 if c else 1-c0)*(d0 if d else 1-d0))
    left,right = g.sum((2,3)),g.sum((0,1))
    p,q = g.sum((1,3)),g.sum((0,2))
    assert np.max(abs(p-W**2/Z)) < 1e-12
    cond = (q[None,:,None,:]*(left/left.sum(0))[:,:,None,None]*
            (right/right.sum(0))[None,None,:,:])
    growth = (p[:,None,:,None]*(left/left.sum(1)[:,None])[:,:,None,None]*
              (right/right.sum(1)[:,None])[None,None,:,:])
    loss,back = max(0.,_kl(g,cond)),max(0.,_kl(g,growth))
    log_ratio = float(np.log1p((theta**(2*l-4*h)-theta**(2*l))/Z))
    assert back <= 2*log_ratio+1e-11
    mid = purity(g.reshape(4,4))
    true,rough = purity(p),purity(q)
    bound = angle_lower(min(1.,rough),loss)
    assert abs(true-np.trace(K(4*l))/Z**2)<1e-11
    assert true+1e-10>=mid and mid+1e-10>=bound
    a,b = (np.linalg.svd(np.sqrt(z),compute_uv=False) for z in (p,q))
    assert np.linalg.norm(a-b)<=sqrt(loss)+sqrt(max(0,2*log_ratio))+1e-11
    return [true,rough,loss,back,mid,bound]


def _logsum(x):
    return np.logaddexp.reduce(x)


def ordered_distinct(logs,alt):
    """log sum over i != j of exp(logs[i]+alt[j]); no near-equal subtraction."""
    if len(logs)<2 or len(logs)!=len(alt):
        raise ValueError("need paired likelihoods from at least two roots")
    l = np.logaddexp.accumulate(alt)
    r = np.logaddexp.accumulate(alt[::-1])[::-1]
    b = np.logaddexp(np.r_[-np.inf,l[:-1]],np.r_[r[1:],-np.inf])
    return float(_logsum(np.asarray(logs)+b))


def swap_readout(cc,dd):
    """cc[i,j] and dd[i,j] are the log likelihoods of the j-th left/right report.
    Use an ordered pair of DISTINCT roots to generate the two reports per side.
    Conditional on the root data the four terminal noises must be independent.
    """
    cc,dd = np.asarray(cc),np.asarray(dd)
    if cc.ndim!=2 or cc.shape[1]!=2 or cc.shape!=dd.shape:
        raise ValueError("expected two n by 2 tables")
    p = ordered_distinct(cc[:,0]+dd[:,0],cc[:,1]+dd[:,1])
    q = ordered_distinct(cc[:,0]+dd[:,1],cc[:,1]+dd[:,0])
    if not np.isfinite(p):
        raise ValueError("impossible observation or overflow")
    x = exp(-abs(p-q)*.5)
    return 2*x/(1+x*x)


def _tables(lks):
    n = len(lks)
    if n<=1:
        raise ValueError("at least two roots")
    return sum((np.multiply.outer(a,b) for i,a in enumerate(lks)
                for j,b in enumerate(lks) if i!=j))/(n*(n-1))


def _aff(p):
    return float(np.sqrt(p*p.swapaxes(1,3)).sum())


def candidate_demo():
    """Independent enumeration including the forbidden equal-index contraction."""
    law = np.array([.28,.5,.22])
    c = np.array([[.94,.06],[.21,.79],[.41,.59]])
    d = np.array([[.87,.13],[.1,.9],[.63,.37]])
    lk = c[:,:,None]*d[:,None,:]
    truth = purity((law[:,None,None]*lk).sum(0))
    bounds=[]
    for n in range(2,8):
        t=0
        for indices in product(range(3),repeat=n):
            z = np.array(indices)
            p = _tables(lk[z])
            t += np.prod(law[z])*_aff(p)
        bounds.append(float(t))
    assert all(a<=b+1e-11 for a,b in zip(bounds,bounds[1:]+[truth]))
    assert sum(law[i]*purity(lk[i]) for i in range(3)) > truth+.01
    for ids in [[0,1],[1,2,2],[2,1,0,1]]:
        f=_tables(lk[ids])
        for a,b,u,v in product(range(2),repeat=4):
            x,y = f[a,b,u,v],f[a,v,u,b]
            exact = 2*sqrt(x*y)/(x+y)
            observed = swap_readout(np.log(c[ids][:,[a,u]]), np.log(d[ids][:,[b,v]]))
            assert abs(exact-observed)<2e-13
    assert abs(ordered_distinct([1000.,-1000.],[1000.,-1000.])-log(2))<1e-12
    return dict(true=truth,independent_roots=bounds,same_index_incorrect=1.)


def verify():
    rows=[binary_bridge(l,t,h,k,1-k)
          for l in (3,4,6,8,16,32,64) for t in (.01,.3,.7,.91,.996,.99999)
          for h in (0,1,(l-1)//2) for k in (.2,.6,.9)]
    weak=binary_bridge(16,.3,0,.2,.8)
    assert 3.69e-17<weak[2]<3.72e-17
    rational = lower_rational(F(3,5),F(1,10000))
    assert rational > F(5,9)
    for p in range(21):
        for d in range(41):
            assert float(lower_rational(F(p,20),F(d,20)))<=angle_lower(p/20,d/20)+1e-13
    return dict(cases=len(rows),tiny_kl=weak[2],candidate=candidate_demo(),rational=float(rational),
                coarse_is_too_optimistic=binary_bridge(8,.91,1,.6,.4))
