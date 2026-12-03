"""Positive half-space kernels including support, cancellation and extra wall cost."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import json
import numpy as np
here=Path(__file__).resolve().parent
def cheb(A,n):
    z=np.eye(len(A))
    if not n:return z
    b=A.copy()
    for i in range(1,n):z,b=b,2*A@b-z
    return b
def case(rng,n,r):
    # Conditional independence at an unobserved wall. No simulation errors.
    p=rng.integers(1,10,size=r).astype(float);p/=p.sum()
    C=rng.integers(1,10,size=(r,n)).astype(float);C/=C.sum(1)[:,None]
    mu=p@C
    W=p[:,None,None]*C[:,:,None]*C[:,None,:]
    A=W.sum(0);K=A/mu[:,None];I=np.eye(n)
    assert abs(A-A.T).max()<1e-13
    eig=np.linalg.eigvalsh(A/np.sqrt(mu[:,None]*mu[None,:]))
    assert eig.min()>-1e-13 and eig.max()<1+1e-13
    m=rng.normal(size=(n,n));m-=m.T
    F=rng.normal(size=(n,4));F[:,3]=F[:,1]-3*F[:,0]
    M=m[None,:,:]
    P=F[None,:,:,None].transpose(0,1,3,2)
    d=P-P.transpose(0,2,1,3)
    R=P-(C@F)[:,None,None,:]
    mat=lambda a,b:np.einsum('wij,wijc,wijd->cd',W,
        np.broadcast_to(a,(*W.shape,4)),np.broadcast_to(b,(*W.shape,4)))
    val=lambda a:np.einsum('wij,ij,wijc->c',W,m,np.broadcast_to(a,(*W.shape,4)))
    c0=mat(R,R);j0=val(R)
    h=np.linalg.solve(I+K,F)
    Y=h[:,None,:]-(K@h)[None,:,:]
    ck=mat(Y,Y)
    err=[abs(c0-mat(d,d)/2).max(),abs(j0-val(d)/2).max(),abs(j0-val(Y)).max(),
       abs(c0-F.T@(mu[:,None]*((I-K)@F))).max(),abs(mat(Y,P)-c0).max()]
    assert np.linalg.eigvalsh(c0-ck).min()>-1e-11
    # Average over actual opposite sides separates odd and remaining even information.
    mixed=rng.normal(size=(n,n))
    v=lambda a:np.einsum('wij,ij,wijc->c',W,mixed,np.broadcast_to(a,(*W.shape,4)))
    ax,ay=v(R),v(R.transpose(0,2,1,3));inv=np.linalg.pinv(c0,rcond=1e-11)
    err.append(abs((ax@inv@ax+ay@inv@ay)/2-v(d)@inv@v(d)/4-(ax+ay)@inv@(ax+ay)/4))
    for k in (1,2,3,4):
        Rk=cheb(2*K-I,k)/([1,-3,17,-99,577][k])
        # Polynomial definition via division by (1+x), inverse only for independent comparison
        H=h-Rk@h
        D=(H-h)[:,None,:]-(K@(H-h))[None,:,:]
        e=c0/([1,-3,17,-99,577][k]**2)-mat(D,D)
        assert np.linalg.eigvalsh(e).min()>-2e-13
    assert max(err)<2e-10
    return max(err)
def grid(rng):
    count=0
    for i in range(500):
        # Finite cyclic path at a single physical thickness. The two exterior walls matter.
        V=rng.uniform(.1,1,(2,2))
        T=V@V.T
        L=8
        labels=(np.arange(2**L)[:,None]>>np.arange(L))%2
        w=T[labels,np.roll(labels,1,1)].prod(1);w/=w.sum()
        flip=labels[:,(-np.arange(L))%L]
        m=np.exp(.2*(labels[:,2]+labels[:,1]))-np.exp(.2*(flip[:,2]+flip[:,1]))
        g=rng.normal(size=8)[labels[:,1:4]@np.array([1,2,4])]
        Sg=g[np.arange(256)]*0
        Sg[:]=g[flip@(2**np.arange(L))]
        def cond(f,idx):
            z=labels[:,idx]@(2**np.arange(len(idx)))
            return (np.bincount(z,w*f)/np.bincount(z,w))[z]
        old=[5,6];wall=[0,4];N=old+wall
        G=g-cond(g,N)
        assert abs(cond(g,wall)-cond(g,N)).max()<1e-12
        assert abs(w@G**2-w@(g-Sg)**2/2)<1e-12
        assert abs((w*m)@G-(w*m)@(g-Sg)/2)<1e-12
        D=cond(m,N)-cond(m,old)
        assert abs(w@D**2-(w@cond(m,N)**2-w@cond(m,old)**2))<1e-13
        count+=1
    return count
def floor(v,n):
    b=[1,3,17,99,577][n]
    # v is a downward rounded relative squared fraction in units of 10^-12.
    x=Q(isqrt(v*10**16),10**14)
    return int(10**12*(max(Q(),b*x-1)/(b+1))**2)
if __name__=='__main__':
    rng=np.random.default_rng(341553896)
    out=[case(rng,n,r) for n in range(3,10) for r in range(2,9) for _ in range(8)]
    values=json.loads((here/'wall.json').read_text())
    v=values['link_min'];f=values['full_old']
    assert floor(v,3)>0 and floor(f,4)>0
    print(json.dumps(dict(kernels=len(out),cycles=grid(rng),abs_error_below='2e-10',
               conditional_powers=[dict(degree=n-1,whole_e12=floor(v,n),old_e12=floor(f,n))
                   for n in (1,2,3,4)]),indent=2))
