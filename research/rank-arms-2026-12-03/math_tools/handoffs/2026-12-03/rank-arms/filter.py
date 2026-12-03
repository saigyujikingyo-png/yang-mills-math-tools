"""Finite-dimensional numerical diagnostics for the source-specific tests."""
import numpy as np

def H(g,fields,s,q):
    """Row of blocks, already scaled by square roots of label weights."""
    n=g.shape[0]
    gt=g@g
    L=np.linalg.solve(q*gt+s*np.eye(n),q*gt)
    D=np.linalg.solve(gt+s*np.eye(n),g)
    return np.hstack([L@f@D for f in fields])
def blocks(g,words,s,q):
    return H(g,[w@g for w in words],s,q)
def shrink(x,theta):
    z=np.linalg.svd(x,compute_uv=False)
    return float(np.minimum(z*z,theta).sum())
def K(p,fields):
    z=sum((f/np.sqrt(p))@f.T.conj() for f in fields)
    return float(np.linalg.norm(z)**2)
def psi(x):
    x=np.asarray(x)
    a=x-1
    m=np.abs(a)<1.e-3
    return np.where(m,1/3+a/6-a*a/15+a**3/30,
                    x*(x*x-1-2*x*np.log(x))/np.where(m,1.,a**3))
def exact(p,fields,Q):
    w=sum(np.abs(f)**2 for f in fields)
    return float((w*psi(Q*p[:,None]/p[None,:])).sum())
def interval(g,fields,theta,Q,low,high,ratio):
    """Floating point enclosure before roundoff. Left/right endpoint sums plus two tails."""
    if not 0<low<high or ratio<=1:raise ValueError('ordered positive endpoints required')
    p,V=np.linalg.eigh(g@g)
    p=p.clip(min=0)
    weights=sum((np.abs(f@V)**2).sum(0) for f in fields)
    upper=weights@(low/(p+low)+p/(p+high))
    lower=0.
    a=low
    u=shrink(H(g,fields,a,Q),theta)
    while a<high:
        b=min(a*ratio,high)
        v=shrink(H(g,fields,b,Q),theta)
        if v>u+1.e-10:raise ArithmeticError('singular order')
        upper+=(b-a)*u
        lower+=(b-a)*v
        u,a=v,b
    return float(lower),float(upper)
