"""Stationary inner-arm costs. Conditional transition time is not physical time."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import numpy as np


def upper(C):
    """Maximum endpoint-atom matrix for a feasible exact [0,1] moment list.

    Floating point diagnostic. Train the returned coefficients on separate data.
    """
    C = np.asarray(C, float)
    k, b = divmod(len(C)-1, 2)
    p = len(C[0])
    assert C.shape==(len(C),p,p)
    weights = np.zeros((k+1,p,p))
    weights[0] = np.eye(p)
    if k:
        M = np.block([[C[i+j+b] for j in range(k+1)] for i in range(k+1)])
        D = np.kron(np.diff(np.eye(k+1),axis=0).T,np.eye(p))
        H = D.T@M@D
        proj = np.linalg.pinv(H,hermitian=True,rcond=1e-11)@(D.T@M[:,:p])
        weights -= (D@proj).reshape(weights.shape)
    return fixed(C,weights,b),weights


def fixed(C,weights,b):
    """Evaluate a frozen linear combination without changing any coefficients."""
    assert b in (0,1) and len(C)>=2*len(weights)-1+b
    np.testing.assert_allclose(sum(weights),np.eye(C[0].shape[0]),atol=1e-11)
    return sum(a.T@C[i+j+b]@d for i,a in enumerate(weights)
               for j,d in enumerate(weights))


def circle():
    # The six-step example in whole-bridge-score. Conditional on three slices,
    # one fair update refreshes all the inside of just one arm.
    n=96
    x=2*np.pi*np.arange(n)/n
    delta=x[:,None]-x
    p=1+2*np.cos(delta)/3
    g=p@p/n
    h=np.cos(x)
    raw=(2/3)*(1-np.sin(x[:,None]))*np.sin(delta)/p
    b=((p*raw)@p/n)/g
    var=((p*raw**2)@p/n)/g-b*b
    law=g[:,:,None]*g[:,None,:]*g[None,:,:]
    law/=law.sum()
    target=np.sum(law*(h[:,None,None]+b[:,:,None]+b[:,None,:])**2)
    correction=4*np.sum(law*b[:,:,None]*b[:,None,:])
    noise=np.sum(law*(var[:,:,None]+var[:,None,:]))
    assert abs(correction-12/731)<1e-12
    C=np.array([[[target+noise/2**j]] for j in range(5)])
    est,coef=upper(C[:3])
    np.testing.assert_allclose(coef[:,0,0],[-1,2],atol=1.e-12)
    assert abs(est.item()-target)<1e-12
    # Exact rational coefficients for arbitrary sizes of the constant and residual.
    for t in (Q(1),Q(1,2)):
        assert (2*t-1)**2 == int(t==1)
    assert abs(2*C[1,0,0]-C[0,0,0]-target)<1e-12
    return {k:round(float(v),12) for k,v in dict(raw=C[0,0,0],lag1=C[1,0,0],
             lag2=C[2,0,0],signed=est.item(),truth=target,outer_correction=correction).items()}


def one_arm():
    # One chosen side for the full run, independent unequal relaxation rates.
    trials=0
    for r in (Q(0),Q(2,7),Q(7,8)):
        for s in (Q(0),Q(1,8),Q(4,5)):
            for j in range(8):
                u,v,w=Q(13,17),Q(2,11),Q(43,29)
                same_side=(u+v*r**j+w+u+v+w*s**j)/2
                both=u+v*r**j+w*s**j
                assert 2*same_side-(u+v+w)==both>=u
                if j and r!=s:
                    # Distinct arms need not share a common rate.
                    assert u+v*r**j+w*s**j<u+v+w
                trials+=1
    # Nonadditive product of signs. The one-arm formula would be negative.
    signs=(-1,1)
    change=sum(Q((x*y-u*y)**2,8) for x in signs for y in signs for u in signs)
    assert 1-change==-1
    # A self-adjoint flip of a fair bit has negative lag one.
    assert sum(Q(x*(-x),2) for x in signs)==-1
    return trials


def extensions():
    # Check the extremizing finite positive contraction, including rank loss.
    rng=np.random.default_rng(638247)
    count=0
    for n in [4,7,12]:
        for p in [1,2,3]:
            for trial in range(3):
                t=np.r_[1.,np.linspace(.19,.83,n-2),0.]
                A=rng.normal(size=(n,p))
                if trial==1: A[-1]=0
                if trial==2 and p>1: A[:,0]=A[:,1]
                C=np.array([A.T@(t[:,None]**j*A) for j in range(6)])
                previous=C[0]
                for ell in range(6):
                    k,b=divmod(ell,2)
                    U,weights=upper(C[:ell+1])
                    assert np.linalg.eigvalsh(U-np.outer(A[0],A[0])).min()>-2.e-8
                    assert np.linalg.eigvalsh(previous-U).min()>-2.e-8
                    previous=U
                    F=t[:,None]**(b/2)*A
                    T=np.eye(n)
                    if k:
                        E=np.hstack([t[:,None]**j*F for j in range(k)])
                        L=(1-t[:,None])*E
                        T-=L@np.linalg.pinv(E.T@L,hermitian=True,rcond=1.e-11)@L.T
                    lam,B=np.linalg.eigh((T+T.T)/2)
                    assert lam.min()>=-1.e-8 and lam.max()<=1+1.e-8
                    R=B.T@F
                    if b:
                        mask=lam>1.e-9
                        assert np.linalg.norm(R[~mask])<1.e-7
                        R[mask]/=np.sqrt(lam[mask,None])
                        R[~mask]=0
                        missing=C[0]-R.T@R
                        assert np.linalg.eigvalsh(missing).min()>-2.e-8
                    for j in range(b,ell+1):
                        np.testing.assert_allclose(R.T@(lam[:,None]**j*R),C[j],atol=2.e-8)
                    top=R[lam>1-1.e-8]
                    np.testing.assert_allclose(top.T@top,U,atol=2.e-8)
                    count+=1
    return count


def pilot():
    path=Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/gradient-probe/pilot-parity.npz"
    assert sha256(path.read_bytes()).hexdigest()=="e23e3a574f8946bddebcc3faa0b856490e643a7770814dd6aee56bd3f732e21b"
    def sym(r):
        a=np.zeros((3,3))
        a[np.triu_indices(3)]=r
        return a+a.T-np.diag(np.diag(a))
    with np.load(path,allow_pickle=False) as data:
        frames=data["frames"]
    assert frames.shape==(2,12,48,42)
    out={}
    for side,values in zip((4,6),frames):
        _,_,G,_,_,saved,_=map(sym,values.mean((0,1)).reshape(7,6))
        W=np.linalg.inv(np.linalg.cholesky(G))
        lo,_,hi=np.linalg.eigvalsh(W@saved@W.T)
        assert 0<lo<=hi<1
        out[str(side)]=[round(float(lo),10),round(float(hi),10)]
    return out


if __name__=="__main__":
    print(json.dumps(dict(circle=circle(),one_arm_checks=one_arm(),projection_checks=extensions(),
                          pilot_fraction_saved=pilot()),sort_keys=True,indent=2))
