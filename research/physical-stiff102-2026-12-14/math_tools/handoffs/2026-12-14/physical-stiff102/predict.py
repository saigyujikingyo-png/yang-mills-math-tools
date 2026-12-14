"""Once-corrected temporal orientation on old SU(2) fields. NumPy and SciPy."""
import hashlib
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

RAW=Path(__file__).resolve().parents[4]/"scalar/mixed_paired_cover_probe_data"
DIGEST="9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
BETA=2.299188
AX=(3,2,1)
SIZE=(6,12,12,12)


def read():
    h=hashlib.sha256()
    for ci in range(8):
        for j in (16,48):
            data=(RAW/f"chain{ci}_draw{j}.f32").read_bytes()
            h.update(data)
            q=np.frombuffer(data,dtype="<f4").reshape(*SIZE,4,4).astype(float)
            norm=np.linalg.norm(q,axis=-1,keepdims=True)
            if np.max(abs(norm-1))>2e-6:
                raise ValueError("unexpected f32 quaternion")
            yield ci,j,q/norm
    if h.hexdigest()!=DIGEST:
        raise ValueError("old frame digest")


def mul(u,v):
    a,b=u[...,:1],v[...,:1]
    c,d=u[...,1:],v[...,1:]
    return np.concatenate((a*b-np.sum(c*d,axis=-1,keepdims=True),a*d+b*c+np.cross(c,d)),axis=-1)


def inv(u):
    return u*np.array([1.,-1.,-1.,-1.])


def matrix(u):
    v=u[...,1:]
    S=np.zeros(v.shape+(3,))
    for a in range(3):
        S[...,a,(a+1)%3]=-v[...,(a+2)%3]
        S[...,a,(a+2)%3]=v[...,(a+1)%3]
    return np.eye(3)+2*(u[...,0,None,None]*S+S@S)


def tr(U):
    return np.swapaxes(U,-2,-1)


def frob2(X):
    return np.sum(X*X,axis=(-1,-2))


def project(F):
    u,s,vh=np.linalg.svd(F,full_matrices=False)
    u[...,:,-1]*=np.linalg.det(u@vh)[...,None]
    return u@vh


def spatial(X):
    return tuple(np.roll(x,-1,axis=0) for x in X)


def forward(A,i):
    return np.roll(A,-1,axis=AX[i])


def pull(A,i,X,Y):
    return X[i]@forward(A,i)@tr(Y[i])


def diff(A,X,Y):
    return tuple(A-pull(A,i,X,Y) for i in range(3))


def div(d,X,Y):
    return sum(x-np.roll(tr(X[i])@x@Y[i],1,axis=AX[i]) for i,x in enumerate(d))


def heat(A,X,Y,n,green=False):
    G=0.
    for _ in range(n):
        if green:
            G=G+A/12.
        A=A-div(diff(A,X,Y),X,Y)/12.
    return G if green else A


def plaquette(q,i,j):
    x=q[...,i,:]
    y=q[...,j,:]
    return mul(mul(x,np.roll(y,-1,axis=(0,3,2,1)[i])),
               inv(mul(y,np.roll(x,-1,axis=(0,3,2,1)[j]))))


def coefficient(k,n):
    # Three spatial Gauss rules, time integral evaluated at separation one.
    p,g=roots_legendre(n)
    e=2-2*np.cos((np.pi/2)*(p+1))
    x=e[:,None,None]+e[None,:,None]
    z=e[None,None,:]
    w=x+z
    delta=np.sqrt(w*(w+4))
    q=2/(w+2+delta)
    return float(np.einsum("i,j,k,ijk->",g/2,g/2,g/2,z**k*x*q/delta))


def estimate(q,c0,k=1,s=1,j=1):
    X=tuple(matrix(q[...,i,:]) for i in (1,2,3))
    Y=spatial(X)
    C=np.sqrt(BETA)*plaquette(q,1,2)[...,1:,None]
    for _ in range(k):
        C=X[2]@forward(C,2)-C
    P=C@tr(np.roll(C,-1,axis=0))
    A0=heat(P/c0,X,Y,s)
    A=A0/np.maximum(1,np.sqrt(frob2(A0)/12.))[...,None,None]
    Z=heat(P/c0,X,Y,j)
    d=tuple(e@tr(A) for e in diff(A,X,Y))
    H=heat(div(d,X,X),X,X,j,True)
    out=A-(heat(A,X,Y,j)-Z)-H@A
    return C,P,A0,out,project(A0),project(out)


def gauge(q,g):
    return np.stack([mul(mul(g,q[...,i,:]),inv(np.roll(g,-1,axis=a)))
                     for i,a in enumerate((0,3,2,1))],axis=-2)


def old():
    k=1
    s=int(BETA**(4/7))
    j=int(BETA**(2/3)*np.log(BETA)**2)
    c0=coefficient(k,98)
    assert abs(c0-coefficient(k,70))<2e-9
    assert s>0 and j>0
    scores=[]
    for ci,draw,q in read():
        T=matrix(q[...,0,:])
        C,P,A0,out,Q0,Q=estimate(q,c0,k,s,j)
        prod=lambda X,Y:np.mean(np.sum(X*Y,axis=(-1,-2)))/3
        r=np.array([np.mean(plaquette(q,0,1)[...,0]),
                    np.mean(plaquette(q,1,2)[...,0]),
                    prod(P,T)/c0,prod(Q0,T),prod(Q,T)])
        scores.append(r)
        if ci==0 and draw==16:
            rng=np.random.default_rng(102)
            g=rng.normal(size=q.shape[:-2]+(4,))
            g=g/np.linalg.norm(g,axis=-1,keepdims=True)
            Cg,Pg,ag,og,q0g,qg=estimate(gauge(q,g),c0,k,s,j)
            L=matrix(g)
            R=tr(np.roll(L,-1,axis=0))
            assert np.max(abs(Cg-L@C))<2e-12
            for X,Xp in zip([P,A0,out,Q0,Q],[Pg,ag,og,q0g,qg]):
                assert np.max(abs(Xp-L@X@R))<2e-7
            U=np.roll(g,-1,axis=0)
            marked=mul(mul(g,q[...,0,:]),inv(U))
            assert np.max(abs(matrix(marked)-L@T@R))<2e-12
            assert np.max(abs(og-L@out@R))<5e-10
            reverse=q.copy()
            reverse[...,0,:]=inv(q[...,0,:])
            assert np.max(abs(estimate(reverse,c0,k,s,j)[3]-out))==0
            assert np.max(abs(out-estimate(q,c0,k,s+2,j+4)[3]))>1e-4
    r=np.array(scores).reshape(8,2,-1).mean(axis=1)
    print("16 archived SU2 frames. One forward difference. s,j,c",s,j,round(c0,9))
    print("electric, magnetic, scaled cross, uncorrected, corrected")
    print("chain means",*(round(x,8) for x in np.mean(r,axis=0)))
    print("one chain SE",*(round(x,8) for x in np.std(r,axis=0,ddof=1)/np.sqrt(8)))
    delta=r[:,-1]-r[:,-2]
    print("paired difference",round(delta.mean(),8),round(delta.std(ddof=1)/np.sqrt(8),8))
    return r


if __name__=="__main__":
    old()
