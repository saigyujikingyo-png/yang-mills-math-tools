"""Independent complex-matrix differentiation for both box sizes and both initial states."""
from io import BytesIO
import subprocess
import numpy as np


def matrix_check(q):
    t,l=q.shape[:2]
    root=l**1.5
    beta=2.299188
    a,b,c,d=np.moveaxis(q,-1,0)
    U=np.empty(a.shape+(2,2),complex)
    U[...,0,0],U[...,0,1]=a+1j*b,c+1j*d
    U[...,1,0],U[...,1,1]=-c+1j*d,a-1j*b
    gens=np.asarray([[[1j,0],[0,-1j]],[[0,1],[-1,0]],[[0,1j],[1j,0]]])

    def at(v,i,j=1):
        return np.roll(v,-j,axis=(0,3,2,1)[i])
    def adj(v):
        return v.conj().swapaxes(-1,-2)
    def dot(u,v):
        return (u.conj()*v).sum(axis=(-1,-2)).real/2
    def total(v):
        return v.sum(axis=(1,2,3))
    def plaquette(i,k):
        u,r=U[...,i,:,:],U[...,k,:,:]
        return dot(u@at(r,i),r@at(u,k))
    cells=np.indices((l,l,l))
    score=np.zeros(q.shape[:4]+(3,6))
    collection=[]
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        m=total(plaquette(i,k)-plaquette(j,k))/root
        e=total(plaquette(0,i)-plaquette(0,j))/root
        f=e-at(e,0)+(m-at(m,0,2))/2
        link=U[...,i,:,:]
        other=U[...,k,:,:]
        # Differentiate the two oriented occurrences in the trace by the three generators.
        grad=np.zeros_like(link)
        for g in gens:
            d1=dot((g@link)@at(other,i),other@at(link,k))
            d2=dot(link@at(other,i),other@at(g@link,k))
            grad-=(beta/root)*(d1+at(d2,k,-1))[...,None,None]*(g@link)
        def pair(a):
            v=U[...,a,:,:]
            return (adj(at(v,a,-1))@at(link,a,-1)@at(at(v,i),a,-1),
                    v@at(link,a)@adj(at(v,i)))
        h=sum(pair(j)+pair(k))
        lap=3*(plaquette(i,k)+at(plaquette(i,k),k,-1))/root
        static=lap+dot(grad,h)
        pm,pp=[dot(grad,v) for v in pair(0)]
        rate=.2402907280+.019*np.maximum(0.,dot(h,h)-1/64-1e-9)
        inv=(1/at(rate,0)+1/at(rate,0,-1))/2
        score[...,i-1,:]=np.stack((grad[...,0,0].real,grad[...,0,0].imag,
                                   grad[...,0,1].real,grad[...,0,1].imag,static,rate),axis=-1)
        for parity in (0,1):
            mask=(cells[3-j]+cells[3-k])%2==parity
            sm=total((static+2*pm)*mask)
            sp=total((static+2*pp)*mask)
            rows=[-np.mean(f*at(f,0,2*j0+2)) for j0 in range(12)]
            rows += [np.mean(at(f,0,n)*sm-at(f,0,-n-2)*sp)/2 for n in (1,5,9)]
            sq=mask*(static+pm+pp)**2
            rows += [np.mean(total(sq*inv)),np.mean(total(sq*(1/.2402907280-inv)))]
            collection.append(rows)
    return score,np.mean(collection,axis=0)


def check(exe,L):
    out={}
    for i in (0,1):
        buf=BytesIO(subprocess.check_output([exe,str(-1-i),"1","0","1","2","420178991","130116847"]))
        field=np.frombuffer(buf.read(32*L**3*4*4*8),np.float64).reshape(32,L,L,L,4,4)
        pins=np.frombuffer(buf.read(32*L**3*3*6*8),np.float64).reshape(32,L,L,L,3,6)
        rows=np.fromstring(buf.read().decode(),sep=",")[2:].reshape(2,17)
        reference,values=matrix_check(field)
        delta=np.max(np.abs(reference-pins),axis=(0,1,2,3,4))
        error=float(np.max(np.abs(values-rows[0])))
        assert np.all(delta<1e-12) and error<1e-11
        out[["cold","hot"][i]]=dict(links=32*L**3*3,pin_error=float(delta.max()),row_error=error)
    return out
