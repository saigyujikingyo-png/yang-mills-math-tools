"""Optional NumPy/SciPy Wilson seam. Arrays are [x,y,z,direction,quaternion].
Time links omit the direction index. +x,+y,+z = 0,1,2, scalar coordinate first.
No production sampler or equilibrium claim. Floating point test only.
"""
from itertools import product
from pathlib import Path
import json
import numpy as np
from scipy.special import i1e, logsumexp

BITS=np.array(list(product((0,1),repeat=3)),dtype=int)
SIGNS=1-2*BITS

def mul(a,b):
    r=a[...,0]*b[...,0]-np.sum(a[...,1:]*b[...,1:],axis=-1)
    v=a[...,:1]*b[...,1:]+a[...,1:]*b[...,:1]+np.cross(a[...,1:],b[...,1:])
    return np.concatenate([r[...,None],v],axis=-1)
def inv(a):return a*np.array([1.,-1.,-1.,-1.])
def unit(rng,shape):
    a=rng.normal(size=(*shape,4))
    return a/np.linalg.norm(a,axis=-1)[...,None]
def rotate(a,q):
    # C e_i=e_{i+1}. A spatial vector also has its component axis cycled.
    z=np.transpose(a,tuple(np.roll(np.arange(3),q))+tuple(range(3,a.ndim)))
    return np.roll(z,q,axis=3) if a.ndim==5 else z
def flip(a,z):
    b=a.copy()
    for i in range(3):
        idx=[slice(None)]*3;idx[i]=-1
        b[tuple(idx)+(i,)]*=1-2*z[i]
    return b
def terms(last,first,g,q,beta):
    v=rotate(first,q)
    return np.stack([beta*np.sum(mul(last[...,i,:],np.roll(g,-1,axis=i))*
                       mul(g,v[...,i,:]),axis=-1) for i in range(3)],axis=-1)
def split(t):
    w=np.array([np.take(t[...,i],-1,axis=i).sum() for i in range(3)])
    return t.sum()-w.sum(),w
def weights(last,first,g,beta):
    # Each row is one q in {0,1,2}; constants common to all labels are omitted.
    out=[]
    for q in range(3):
        a,w=split(terms(last,first,g,q,beta))
        out.append(a+SIGNS@w)
    return np.array(out)
def cosh_weights(last,first,g,beta):
    ys=[]
    for q in range(3):
        a,w=split(terms(last,first,g,q,beta))
        ys.append(a+(np.logaddexp(w,-w)-np.log(2.)).sum())
    return np.array(ys)
def independent_mask(L):
    # The wrap is removed in all three directions for odd L.
    coords=np.indices((L,L,L))
    return ((coords.sum(axis=0)%2)==0)&(coords<L-(L%2)).all(axis=0)
def logZ(r):
    t=np.asarray(r);safe=np.where(t==0,1.,t)
    return np.where(t==0,0.,np.log(2*i1e(safe)/safe)+safe)
def field(last,v,g,beta):
    # At x, outgoing term g_x dot (U_{xi} g_{x+i} V_{xi}^{-1}).
    h=np.zeros_like(g)
    for i in range(3):
        a,b=last[...,i,:],v[...,i,:]
        h+=mul(mul(a,np.roll(g,-1,axis=i)),inv(b))
        h+=np.roll(mul(mul(inv(a),g),b),1,axis=i)
    return beta*h
def block(last,first,g,beta,mask):
    if mask.shape!=g.shape[:3] or mask.dtype!=bool:raise ValueError("boolean spatial mask required")
    if any(np.any(mask&np.roll(mask,1,axis=i)) for i in range(3)):raise ValueError("neighbours in cut")
    cols=[]; fields=[]
    raw=weights(last,first,g,beta)
    for q in range(3):
        v=rotate(first,q)
        hs=np.array([field(last,flip(v,z),g,beta)[mask] for z in BITS])
        base=raw[q]-np.sum(hs*g[mask],axis=(1,2))
        cols.append(base+logZ(np.linalg.norm(hs,axis=-1)).sum(axis=1))
        fields.append(hs)
    return np.array(cols),np.array(fields)

def heatbath(last,first,g,beta,mask,rng):
    # One reversible move for fixed mask. A production chain must also change the exterior.
    w,H=block(last,first,g,beta,mask)
    label=rng.choice(24,p=np.exp(w.ravel()-logsumexp(w)))
    q,z=divmod(label,8)
    h=H[q,z]
    cap=np.linalg.norm(h,axis=1)
    y=np.zeros_like(h);idx=np.arange(len(h))
    while len(idx):
        proposal=unit(rng,(len(idx),))
        accept=np.log(rng.random(len(idx)))<np.sum(h[idx]*proposal,axis=1)-cap[idx]
        y[idx[accept]]=proposal[accept]
        idx=idx[~accept]
    out=g.copy();out[mask]=y
    return q,BITS[z].copy(),out,float(np.exp(logsumexp(w[1:])-logsumexp(w)))

def spinor(a):
    s,x,y,z=np.moveaxis(a,-1,0)
    return np.stack([s+1j*x,y+1j*z,-y+1j*z,s-1j*x],axis=-1).reshape(*a.shape[:-1],2,2)
def audit():
    rng=np.random.default_rng(317031)
    cases=0;maximum=0.;spread=0.;checked=0
    for L,beta in ((3,2.299188),(4,2.299188),(6,2.510363)):
        shape=(L,)*3;mask=independent_mask(L)
        for _ in range(3):
            U=unit(rng,(*shape,3));X=unit(rng,(*shape,3));g=unit(rng,shape)
            w=weights(U,X,g,beta)
            def close(a,b):
                nonlocal maximum
                maximum=max(maximum,float(np.max(np.abs(a-b))))
                assert np.allclose(a,b,atol=4e-12,rtol=0)
            close(logsumexp(w,axis=1)-np.log(8.),cosh_weights(U,X,g,beta))
            # Independent complex matrix reconstruction of all oriented seam plaquettes.
            ug,gg=spinor(U),spinor(g)
            for q in range(3):
                v=spinor(rotate(X,q));s=0
                for i in range(3):
                    a=ug[...,i,:,:]@np.roll(gg,-1,axis=i)@v[...,i,:,:].conj().swapaxes(-1,-2)@gg.conj().swapaxes(-1,-2)
                    s+=np.trace(a,axis1=-1,axis2=-2).real.sum()*beta/2
                close(s,w[q,0])
                rev=weights(X,U,rotate(inv(g),-q),beta)
                close(w[q],rev[-q%3,np.roll(BITS,-q,axis=1)@np.array([4,2,1])])
            for t in BITS:
                w2=weights(flip(U,t),flip(X,t),g,beta)
                for q in range(3):
                    shift=(t+np.roll(t,q))%2
                    close(w2[q],w[q,((BITS+shift)%2)@np.array([4,2,1])])
                    checked+=8
            collapsed,h=block(U,X,g,beta,mask)
            new=unit(rng,shape);new[~mask]=g[~mask]
            w2=weights(U,X,new,beta)
            close(w2-w,np.sum(h*(new-g)[mask],axis=(2,3)))
            close(collapsed,block(U,X,new,beta,mask)[0])
            assert np.linalg.norm(h,axis=3).max()<6*beta+1e-12
            assert mask.sum()>0
            q,z,upd,b=heatbath(U,X,g,beta,mask,rng)
            close(np.linalg.norm(upd,axis=-1),1.)
            assert np.array_equal(g[~mask],upd[~mask]) and 0<=b<=1+1e-12
            spread=max(spread,float(np.ptp(w[1,(BITS.sum(axis=1)%2)==0])))
            cases+=1
    assert spread>1
    print(json.dumps(dict(spatial_sizes=[3,4,6],configurations=cases,flip_identities=checked,
        max_abs_conservative=4e-12,even_log_spread_larger_than=1,heatbath_updates=cases),indent=2))
if __name__=="__main__":audit()
