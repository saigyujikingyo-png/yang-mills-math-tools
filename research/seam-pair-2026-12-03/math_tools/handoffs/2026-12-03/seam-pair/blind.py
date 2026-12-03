"""Finite character models for mixed-position products, one-sheet losses and sharp failures."""
import numpy as np
import json
from itertools import product
def run():
    # Uniform fifth roots give exact character orthogonality through fourth order.
    n=5; grid=np.array(list(product(range(n),repeat=2)))
    root=np.exp(2j*np.pi/n)
    phases=root**grid
    psi=[np.real((phases*np.array([root**j,1]))@(phases*np.array([1,root**j])).T) for j in range(n)]
    assert all(abs(np.mean(a*a)-1)<1.e-14 for a in psi)
    rows=0;ev=[]
    for i,j in product(range(n),repeat=2):
        c=psi[i]*psi[j];d=psi[(i+1)%n]*psi[(j+1)%n]
        assert max(np.max(abs((c-d).mean(k))) for k in [0,1])<1e-14
        assert np.linalg.svd((c-d)/n**2,compute_uv=False)[0]<=1+1e-13
        rows+=1
    p=psi[0]
    # Use the true first phase on X and second phase on Y.
    for j in range(n):
        a=np.mean(p*np.real((phases*np.array([root**j,1]))@phases.T))
        b=np.mean(p*np.real(phases@(phases*np.array([1,root**-j])).T))
        c=np.mean(p*psi[j])
        assert abs(a-b)<1e-14 and abs(a-(1+c)/2)<1e-14
    x,y,z=psi[:3]
    V=np.mean(np.hypot(.5*(x*x-2*y*y+z*z),y*(x-z)))/2
    assert V>=(1-np.mean(x*z))/2-1e-13
    # Conditional projection bound on integer words, with zero columns allowed.
    rng=np.random.default_rng(315001)
    for _ in range(768):
        a=rng.integers(-4,5,size=(3,5,7)).astype(float)
        b=a.mean(-1,keepdims=True);e=a-b
        U=lambda x:np.roll(x,-1,axis=1)
        c=lambda x,j:np.mean(x*np.roll(x,-j,axis=1))
        D=c(a,0);r=c(e,0)/D
        x,y,z=a,U(a),U(U(a))
        lhs=np.hypot((.5*(x*x-2*y*y+z*z)).mean(-1),(y*(x-z)).mean(-1)).mean()/(2*D)
        rhs=(1-c(a,2)/D)/2-(r-c(e,2)/D)/2-np.sqrt(max(0,r*r-(c(e,1)/D)**2))
        assert lhs>=rhs-1e-12
        ev.append(1)
    return dict(cross_products=rows,full_pair=float('%.10g'%V),hidden_tests=len(ev),both_seams_equal=True)
if __name__=='__main__':print(json.dumps(run(),indent=2,sort_keys=True))
