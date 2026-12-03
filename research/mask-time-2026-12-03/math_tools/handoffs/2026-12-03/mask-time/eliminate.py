"""Eliminate the two time arms before taking Schur complements. Real symmetric costs.
radius counts noncentral layers on EACH side. None means the time-line infimum.
The caller supplies a central-only penalty for ONE specified lift.
"""
import numpy as np
from scipy.linalg import eigvalsh,solve
from scipy.optimize import brentq


def sym(a):
    return (a+a.T)/2


def norm(a):
    return float(np.linalg.norm(a))


def psd(a,rtol=1.e-11):
    a=np.asarray(a,float)
    if a.ndim!=2 or a.shape[0]!=a.shape[1] or not np.isfinite(a).all():
        raise ValueError("expected a finite square matrix")
    if norm(a-a.T)>rtol*norm(a):
        raise ValueError("asymmetric matrix")
    d,Q=np.linalg.eigh(sym(a))
    tol=rtol*max(abs(d),default=0.)
    if np.min(d,initial=0.) < -tol:
        raise ValueError("indefinite cost")
    keep=d>tol
    return d[keep],Q[:,keep],Q[:,~keep]


def action(A,b,rtol=1.e-11):
    """Moore-Penrose solve on the range. An inconsistent response is an error."""
    b=np.asarray(b,float)
    if not np.isfinite(b).all():raise ValueError("nonfinite response")
    d,U,V=psd(A,rtol)
    if norm(V.T@b)>10*rtol*norm(b):
        raise ValueError("response or cross block outside the cost range")
    return (U/d)@(U.T@b)


def modes(G,H,rtol=1.e-11):
    G,H=np.asarray(G,float),np.asarray(H,float)
    d,U,Z=psd(G,rtol)
    if G.shape!=H.shape or not np.isfinite(H).all() or norm(H-H.T)>rtol*norm(H):
        raise ValueError("invalid nearest-layer matrix")
    if norm(H@Z)>10*rtol*norm(H):raise ValueError("H acts on the null space of G")
    R=U/np.sqrt(d)
    lam,V=np.linalg.eigh(sym(R.T@(2*H)@R))
    if np.max(abs(lam),initial=0.)>1+rtol:
        raise ValueError("G+2H or G-2H is indefinite")
    # A critical mode can round inward after an oblique basis change. Identify
    # roundoff-scale endpoints and reject any incompatible null response later.
    lam=np.clip(lam,-1.,1.)
    near=1.-np.abs(lam)<=64*np.finfo(float).eps
    lam[near]=np.sign(lam[near])
    return lam,R@V,(U*np.sqrt(d))@V


def stiffness(lam,radius=None):
    if radius is not None and (not isinstance(radius,int) or radius<0):
        raise ValueError("radius must be a nonnegative integer or None")
    a=np.sqrt((1-np.abs(lam))*(1+np.abs(lam)))
    if radius is None:return a
    if radius==0:return np.ones_like(lam)
    r=np.empty_like(a)
    r[a==0]=1/(radius+1)
    r[a==1]=1.
    ok=(a>0)&(a<1)
    r[ok]=a[ok]/np.tanh((radius+1)*np.arctanh(a[ok]))
    return r


def time(G,H,radius=None):
    lam,_,B=modes(G,H)
    s=stiffness(lam,radius)
    if radius==0 or not np.any(H):return sym(np.asarray(G,float))
    return sym((B*s)@B.T)


def profile(G,H,c,radius):
    """The finite optimizer [center, +1, ..., +radius]. Reflect for the negative arm."""
    lam,R,B=modes(G,H)
    stiffness(lam,radius)
    if radius is None:raise ValueError("finite profile required")
    c=np.asarray(c,float)
    alpha=np.sqrt((1-np.abs(lam))*(1+np.abs(lam)))
    s=-lam/(1+alpha)
    out=[c]
    for k in range(1,radius+1):
        v=np.empty_like(s)
        v[alpha==0]=s[alpha==0]**k*(1-k/(radius+1))
        v[alpha==1]=0.
        good=(alpha>0)&(alpha<1)
        logq=-2*np.arctanh(alpha[good])
        v[good]=s[good]**k*np.expm1((radius+1-k)*logq)/np.expm1((radius+1)*logq)
        out.append(R@(v*(B.T@c)))
    return np.asarray(out)


def cost(G,H,penalty,radius=None):
    psd(penalty)
    return time(G,H,radius)+penalty


def value(K,j):
    return float(j@action(K,j))


def schur(K,j,old):
    """Block extension, including redundant added words and singular old costs."""
    K,j=np.asarray(K,float),np.asarray(j,float)
    psd(K)
    if not 0<old<len(K):raise ValueError("need a nonempty old and new block")
    O=K[:old,:old]; F=K[:old,old:]
    A=action(O,F)
    W=np.vstack((-A,np.eye(len(K)-old)))
    R=sym(W.T@K@W)
    r=W.T@j
    # Remove round-off only at the scale of the parent problem, then test range.
    tol=1.e-11*norm(K)*max(1.,norm(W)**2)
    d,U=np.linalg.eigh(R)
    if min(d)<-tol:raise ValueError("negative Schur remainder")
    good=d>tol
    if norm(U[:,~good].T@r)>1.e-10*norm(j)*max(1.,norm(W)):
        raise ValueError("residual response in a null direction")
    gain=float(np.sum(((U[:,good].T@r)**2)/d[good]))
    base=value(O,j[:old])
    total=value(K,j)
    if abs(total-gain-base)>2.e-8*max(abs(total),abs(base),abs(gain),1.e-25):
        raise ValueError("inconsistent rank or unresolved Schur complement")
    return W,R,r,gain


def split(G,H,penalty,j,old,radius=None):
    """The nested spaces are old everywhere, new only off center, then all new."""
    G,H,penalty,j=map(lambda a:np.asarray(a,float),(G,H,penalty,j))
    K=cost(G,H,penalty,radius)
    K0=cost(G[:old,:old],H[:old,:old],penalty[:old,:old],radius)
    W,R,r,gain=schur(K,j,old)
    base=value(K0,j[:old])
    side=value(K[:old,:old],j[:old])-base
    total=value(K,j)
    if side< -1.e-9*max(total,base,1.e-25):
        raise ValueError("violated nesting")
    return dict(cost=K.tolist(),old=base,side=max(0.,side),central=gain,total=total,
                half=total/2,orthogonal=W.T.tolist(),remainder=R.tolist(),
                response=r.tolist(),rank=len(psd(K)[0]))


def uncertainty(lo,hi,j):
    """One added word. Exact range over the Loewner interval in the PD case.
    Different endpoints for response and Schur cost may require different matrices.
    """
    psd(hi-lo)
    if min(eigvalsh(lo))<=0:raise ValueError("positive definite lower endpoint required")
    e=np.eye(len(j))[-1]
    lower=solve(hi,np.eye(len(j)),assume_a='pos')
    upper=solve(lo,np.eye(len(j)),assume_a='pos')
    M=sym((lower+upper)/2)
    D=sym((upper-lower)/2)
    def f(x,t):
        y=j-x*e
        return y@M@e+t*np.sqrt(max(0.,(e@D@e)*(y@D@y)))
    lim=1.+norm(j)*norm(upper)/(e@lower@e)
    a,b=[brentq(f,-lim,lim,args=(t,),xtol=1e-17) for t in (-1.,1.)]
    amin=max(0.,a,-b)
    amax=max(abs(a),abs(b))
    return dict(response=[a,b],remainder=[1/upper[-1,-1],1/lower[-1,-1]],
                central_outer=[amin**2*lower[-1,-1],amax**2*upper[-1,-1]],
                total=[float(j@lower@j),float(j@upper@j)])
