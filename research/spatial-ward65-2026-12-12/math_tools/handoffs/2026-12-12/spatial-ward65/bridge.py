"""Wilson SU(2) tree chords, independent conditional proposals, and two-ticket tests.

Existing archived fields are backgrounds only. Each attempt has its own random
draws. This checks the sampler against a conditional harmonic evaluation, not
the distribution of the original chain or a physical mass.
"""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from scipy.special import iv
from numpy.polynomial.legendre import leggauss

OLD = Path(__file__).resolve().parent.parent / 'spatial-record64'
sys.path.insert(0, str(OLD))
import fieldcheck as fc
from fieldcheck import mul, CONJ, B, SHAPE, ID, DATA


def product(x):
    y=np.broadcast_to(ID,x.shape[:-2]+(4,))
    acc=[]
    for v in np.moveaxis(x,-2,0):
        y=mul(y,v)
        acc.append(y)
    return np.stack(acc, axis=-2)


def uniform(rng, shape):
    v=rng.normal(size=shape)
    return v/np.linalg.norm(v,axis=-1,keepdims=True)


def conditional(rng, fields, size):
    """Gamma(3/2) rejection for 1-cos(theta), with small-field Haar branch."""
    k=len(fields)
    t=np.linalg.norm(fields,axis=1)
    out=np.empty((size,k,4))
    for j,s in enumerate(t):
        idx=np.arange(size)
        while len(idx):
            if s<1:
                trial=uniform(rng,(len(idx),4))
                ok=rng.random(len(idx))<np.exp(trial@fields[j]-s)
            else:
                r=rng.gamma(1.5,1/s,len(idx))
                ok=rng.random(len(idx))**2 < 1-r/2
                v=uniform(rng,(len(idx),3))*np.sqrt(np.maximum(0,r*(2-r)))[:,None]
                trial=mul(fields[j]/s,np.column_stack((1-r,v)))
            out[idx[ok],j]=trial[ok]
            idx=idx[~ok]
    return out


def spin(t, axis):
    return np.concatenate((np.cos(t)[...,None],np.sin(t)[...,None]*axis[:,None,:]),axis=-1)


def increments(c):
    return np.concatenate((c[:,:1],mul(c[:,:-1]*CONJ,c[:,1:])),axis=1)


def trial(draw, fields, z, coeff):
    c=product(draw)
    h=mul(c[:,-1],z*CONJ)
    b=np.linalg.norm(h[:,1:],axis=1)
    axis=h[:,1:]/b[:,None]
    theta=np.arctan2(b,h[:,0])
    a=theta[:,None]*np.cumsum(coeff)[None,:]
    pos=spin(a,axis)
    d=mul(pos*CONJ,c)
    x=increments(d)
    minus=increments(mul(pos*CONJ,d))
    plus=increments(mul(pos,d))
    score=lambda g: np.sum(g*fields,axis=(-2,-1))
    l0=score(x)
    l1=score(plus)
    l2=score(minus)
    cost=(1-np.cos(theta[:,None]*coeff))@np.linalg.norm(fields,axis=1)
    acc=2*np.exp(l0-cost-np.logaddexp(l1,l2))
    direct=np.einsum('bk,k->b',1-np.cos(theta[:,None]*coeff),np.linalg.norm(fields,axis=1))
    assert np.max(abs(l0-(l1+l2)/2)-direct)<1e-10
    assert np.all(acc>0) and np.all(acc<=1+1e-11)
    assert np.max(abs(d[:,-1]-z))<1e-12 and np.max(abs(draw-plus))<1e-12
    assert np.max(abs(product(x)[:,-1]-z))<1e-12
    return x,acc


def density(fields,z,cut=64):
    norm=np.linalg.norm(fields,axis=1)
    axes=fields/norm[:,None]
    t=np.clip(product(axes)[-1]@z,-1.,1.)
    a,b=0.,1.
    s=0.
    den=iv(1,norm)
    for n in range(1,cut+1):
        s+=n*np.prod(iv(n,norm)/den)*b
        a,b=b,2*t*b-a
    return s


def envelope(fields,coeff,n):
    x,w=leggauss(n)
    theta=(x+1)*np.pi/2
    loss=(1-np.cos(theta[:,None]*coeff))@np.linalg.norm(fields,axis=1)
    return np.sum(w*np.sin(theta)**2*np.exp(-loss))


def read_block(u, force, t, z0, y0, width):
    # Current chord at x=width. x=width-1 on the lower rail is fixed.
    # The product before conjugation is path(lower) * chord * path(upper)^-1.
    rail=u[1,t,z0,y0,:width]
    top=product(u[1,t,z0,y0+1,:width])[-1]
    g=u[2,t,z0,y0,width]
    direct=mul(mul(product(rail)[-1],g),top*CONJ)
    x=np.vstack((rail[:-1],mul(mul(rail[-1],g),top*CONJ)))
    y=force[1,t,z0,y0,:width-1]
    f=force[2,t,z0,y0,width]
    fields=np.vstack((y,mul(mul(rail[-1],f),top*CONJ)))
    assert np.max(abs(product(x)[-1]-direct))<1.e-13
    assert np.max(np.linalg.norm(fields,axis=1))<6*B+1.e-12
    return x,direct,fields


def fixture(seed=65177,n=1024):
    rng=np.random.default_rng(seed)
    src=sha256()
    out=[]
    maxerr=0.
    tree,_=fc.geometry()
    # None of these calls estimates an unconditioned Monte Carlo expectation.
    for j in range(16):
        c,d=j//2,(16,48)[j%2]
        buf=(DATA/('chain%d_draw%d.f32'%(c,d))).read_bytes()
        src.update(buf)
        v=np.frombuffer(buf,'<f4').astype(float).reshape(SHAPE+(4,4))
        v/=np.linalg.norm(v,axis=-1,keepdims=True)
        u,_=fc.gauge(np.moveaxis(v,-2,0),tree)
        # From now on keep this coordinate frame fixed during the raw update.
        force={i:B*sum(sum(fc.staple(u,i,l)) for l in range(4) if l!=i) for i in (1,2)}
        force=np.stack((np.zeros_like(u[0]),force[1],force[2]))
        old=fc.plaquettes(u)
        for ti,t in enumerate((0,3)):
            z0=(j+ti)%12
            y0=(2*j+4*ti)%12
            for k in (2,3,5,10):
                x,z,fields=read_block(u,force,t,z0,y0,k)
                norm=np.linalg.norm(fields,axis=1)
                assert norm.min()>0
                inv=1/norm
                coeff=inv/inv.sum()
                draws=conditional(rng,fields,n)
                xp,acc=trial(draws,fields,z,coeff)
                p=density(fields,z)
                assert p>0 and abs(p-density(fields,z,48))<1.e-10
                a=envelope(fields,coeff,80)
                assert abs(a-envelope(fields,coeff,48))<1.e-10
                target=a*p
                assert 0<target<=1+1.e-11
                ok=(rng.random(n)<acc)
                idx=int(np.argmax(ok))
                r=u.copy()
                r[1,t,z0,y0,:k-1]=xp[idx,:k-1]
                # The fixed rail[-1] and top path are identities after tree gauge.
                r[2,t,z0,y0,k]=xp[idx,-1]
                changed=B*np.sum(fc.plaquettes(r)-old)
                err=abs(changed-np.sum((xp[idx]-x)*fields))
                maxerr=max(maxerr,err)
                assert err<1.e-10
                _,znew,_=read_block(r,force,t,z0,y0,k)
                assert np.linalg.norm(znew-z)<1.e-12
                out.append((k,target,float(acc.mean()),float(ok.mean()),a))
    assert src.hexdigest()==fc.EXPECTED
    tab=np.array(out)
    assert len(tab)==128
    print('backgrounds',src.hexdigest(),'proposals',len(tab)*n,'max action discrepancy',maxerr)
    for k in (2,3,5,10):
        sub=tab[tab[:,0]==k]
        print('width',k,'target, mean coin, accepted, envelope',*sub[:,1:].mean(axis=0))
    # A deliberately loose independent-coin smoke check. Analytic validity is (30).
    assert abs(np.mean(tab[:,1]-tab[:,3]))<.02
    return tab


if __name__=='__main__':
    fixture()
