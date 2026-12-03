"""Independent complex 2x2 paths on a short fixture and on its gauge transform."""
from pathlib import Path
from collect import build
import numpy as np
import tempfile, subprocess as sp
from itertools import product
beta=2.299188
T=224
L=4


def adj(z):
    return z.conj().swapaxes(-2,-1)


def dot(x,y):
    return (x*y.conj()).real.sum(axis=(-1,-2))*.5


def conv(q):
    a,b,c,d=np.moveaxis(q,-1,0)
    out=np.empty(q.shape[:-1]+(2,2),complex)
    out[...,0,0]=a+1j*b
    out[...,0,1]=c+1j*d
    out[...,1,0]=-c+1j*d
    out[...,1,1]=a-1j*b
    return out


def origins(off):
    s=np.arange(4**3*56)
    return np.array([4*(s//64)+off,s%4,(s//4)%4,(s//16)%4])


def path(field,base,*dirs):
    k=base.copy()
    p=np.eye(2)
    for d in dirs:
        j=abs(d)-1
        m=T if j==0 else L
        if d<0:k[j]=(k[j]-1)%m
        q=field[(*k,j)]
        p=p@(adj(q) if d<0 else q)
        if d>0:k[j]=(k[j]+1)%m
    return p


def move(k,d,s):
    r=k.copy()
    r[d-1]=(r[d-1]+s)%(T if d==1 else L)
    return r


def score(fields,off):
    origin=origins(off)
    n=origin.shape[1]
    total=np.zeros(154)
    norm=0.
    for x in [2,3,4]:
        for y in sorted(set((2,3,4))-{x}):
            z=9-x-y
            f=fields[0]
            g=path(f,origin,z)
            def shifted(k):
                return np.roll(k.reshape(-1,4,4,4,4),-2,axis=5-x).reshape(-1,4)
            def face(f,k,y,z):
                return (path(f,k,y,z,-y,-z).trace(axis1=-2,axis2=-1).real)/2
            c=np.zeros((n,4,2,2),complex)
            mag=c[:,0].copy()
            for d in (x,-x,y,-y):
                mag+=path(f,origin,d,z,-d)
            for i,j in product([-1,1],repeat=2):
                for r,(d,e) in enumerate([(i*x,j*y),(i*y,j*x)]):
                    q=path(f,origin,d,e,z,-e,-d)
                    b=face(f,move(origin,abs(d),int(np.sign(d))),e,z)
                    c[:,2*r]+=i*j*q/4
                    c[:,2*r+1]+=i*j*path(f,origin,d,z,-d)*b[:,None,None]/4
            h=dot(c,g[:,None])
            tang=c-g[:,None]*h[:,:,None,None]
            norm=max(norm,np.max(abs(dot(tang,g[:,None]))))
            raw=[]; mi=[]; forces=[]; ss=[]
            for a in (-1,1):
                rawside=[]; oddside=[]; side=[]
                for w in fields[1:]:
                    term=[]
                    for j in range(3):
                        t=move(origin,1,a*j)
                        term.append([face(w,move(t,x,b),i*y,z) for i in (1,-1) for b in (1,-1)])
                    v=np.array(term)
                    rawside.append((v[:,0]-v[:,1]).T)
                    oddside.append(((v[:,0]-v[:,1]-v[:,2]+v[:,3])*.5).T)
                    electric=path(w,origin,a,z,-a)
                    side.append(3*h-beta*dot(tang,(mag+2*electric)[:,None]))
                raw.append(np.mean(rawside,axis=0));mi.append(np.mean(oddside,axis=0))
                forces.append(np.mean(side,axis=0))
                ss.append(np.mean([s.T@j for s,j in zip(side,oddside)],axis=0))
            r=[(a-shifted(a))*.5 for a in forces]
            for i in range(2):
                a=1-i
                allrows=[raw[i].T@raw[a],mi[i].T@mi[a],forces[i].T@raw[a],forces[i].T@mi[a],
                         r[i].T@mi[a],ss[i],forces[i].T@forces[a],r[i].T@r[a],
                         r[i].T@r[i],forces[i].T@forces[i],
                         dot(tang[:,:,None],tang[:,None,:]).sum(axis=0),
                         np.stack([forces[i].sum(axis=0),(3*h-beta*dot(tang,mag[:,None])).sum(axis=0)],axis=1)]
                total+=np.concatenate([a.ravel() for a in allrows])
    assert norm<2e-13
    return total/(12*n)


def check():
    with tempfile.TemporaryDirectory() as d:
        exe=build(Path(d))
        out=sp.check_output([exe,'7','2'])
    vector=np.frombuffer(out,dtype='=f8')
    expected=vector[-254:-100]
    q=vector[:-254].reshape(4,T,4,4,4,4,4).transpose(0,1,4,3,2,5,6)
    fields=conv(q)
    actual=score(fields,3)
    rng=np.random.default_rng(390029)
    w=rng.standard_normal((T,4,4,4,4));w/=np.linalg.norm(w,axis=-1,keepdims=True)
    G=conv(w)
    for i in range(4):
        fields[...,i,:,:]=G@fields[...,i,:,:]@adj(np.roll(G,-1,axis=i))
    again=score(fields,3)
    err=max(np.max(abs(expected-actual)),np.max(abs(actual-again)))
    print('154-column complex replay, then local gauge transformation',float(err))
    assert err<2e-12
if __name__=='__main__':check()
