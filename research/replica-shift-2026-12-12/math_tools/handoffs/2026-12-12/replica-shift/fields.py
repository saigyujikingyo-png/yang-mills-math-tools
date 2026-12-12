"""Unaveraged, signed checks on archived SU(2) links. No fit or inference."""
from hashlib import sha256
from itertools import product
from pathlib import Path
import numpy as np

SHAPE=(6,12,12,12,4,4)
AXIS=(0,3,2,1)
CONJ=np.array([1.,-1.,-1.,-1.])
ARCHIVE_HASH="9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"


def step(a,i):
    return np.roll(a,-1,axis=AXIS[i])


def mul(a,b):
    s,x,y,z=np.moveaxis(a,-1,0)
    u,i,j,k=np.moveaxis(b,-1,0)
    return np.stack([s*u-x*i-y*j-z*k,s*i+x*u+y*k-z*j,
                     s*j+y*u+z*i-x*k,s*k+z*u+x*j-y*i],-1)


def matrix(a):
    s,x,y,z=np.moveaxis(a,-1,0)
    return np.stack([s+1j*x,y+1j*z,-y+1j*z,s-1j*x],-1).reshape(*s.shape,2,2)


def face(a,b,c,d):
    return np.sum(mul(a,b)*mul(c,d),axis=-1)


def plaquette(Y,Z):
    return [Y,step(Z,2),Z,step(Y,3)]


def hop(v,i):
    a=v[...,0,:]
    return mul(mul(a,step(v[...,i,:],0)),step(a,i)*CONJ)


def test(v):
    X=plaquette(v[...,2,:],v[...,3,:])
    Y=plaquette(hop(v,2),hop(v,3))
    M=[(x+y)/2 for x,y in zip(X,Y)]
    D=[x-y for x,y in zip(X,Y)]
    F=face(*X)
    a=matrix(v[...,0,:])
    def moved(i):
        return a@step(matrix(v[...,i,:]),0)@np.swapaxes(step(a,i).conj(),-1,-2)
    Z=plaquette(moved(2),moved(3))
    err=max(np.max(abs(z-matrix(y))) for z,y in zip(Z,Y))
    assert err<5.e-14
    assert np.max(abs(step(F,0)-face(*Y)))<2e-13
    h=0.
    rem=0.
    for mask in product(range(2),repeat=4):
        if sum(mask)%2==0:continue
        args=[(M,D)[j][i] for i,j in enumerate(mask)]
        term=face(*args)
        m1,m2,m3,m4=map(matrix,args)
        complex_term=np.sum((m1@m2)*np.conjugate(m3@m4),(-1,-2)).real/2
        assert np.max(abs(term-complex_term))<5e-14
        if sum(mask)==1:h=h+term
        else:rem=rem+term/4
    delta=F-face(*Y)
    assert np.max(abs(delta-h-rem))<3e-14
    prev=F-np.roll(F,1,axis=0)
    # All signed pairings share one true original field. Both thermally
    # separated and overlapping terms are retained in separate rows.
    m=np.stack([F,prev,delta,h,rem],axis=-1).reshape(-1,5)
    return m.T@m/len(m)


def verify():
    rng=np.random.default_rng(123)
    u=rng.normal(size=(8,4,5,6,4,4))
    u=u/np.linalg.norm(u,axis=-1,keepdims=True)
    val=test(u)
    g=rng.normal(size=u.shape[:-2]+(4,))
    g/=np.linalg.norm(g,axis=-1,keepdims=True)
    new=np.stack([mul(mul(g,u[...,i,:]),step(g,i)*CONJ) for i in range(4)],-2)
    assert np.max(abs(val-test(new)))<2e-14
    return dict(atoms=int(u[...,0,0].size),masks=8,signed_gram=val.round(11).tolist())


def original(folder):
    tables=[]
    hashes={}
    digest=sha256()
    for i in range(8):
        for j in (16,48):
            name='chain%d_draw%d.f32'%(i,j)
            raw=(Path(folder)/name).read_bytes()
            digest.update(raw)
            hashes[name]=sha256(raw).hexdigest()
            u=np.frombuffer(raw,dtype='<f4').reshape(SHAPE).astype(float)
            z=np.linalg.norm(u,axis=-1,keepdims=True)
            assert np.max(abs(z-1))<2e-7
            tables.append(test(u/z))
    assert digest.hexdigest()==ARCHIVE_HASH
    return dict(hashes=hashes,aggregate=digest.hexdigest(),atoms=len(tables)*int(np.prod(SHAPE[:-2])),
                columns=['F','F-F_previous','F-F_next','midpoint','cubic'],
                gram=np.mean(tables,axis=0).round(13).tolist(),
                table=np.asarray(tables).round(13).tolist())
