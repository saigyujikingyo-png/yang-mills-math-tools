"""Raw SU(2) 12^3 x 6 archived frames. Deterministic diagnostics only."""
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.sparse import bsr_matrix,eye
from scipy.sparse.linalg import eigsh,cg
from finite import grid,rotation,square_energy,variation
RAW=Path(__file__).resolve().parents[4]/"scalar/mixed_paired_cover_probe_data"
DIGEST="9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4"
SIZE=(6,12,12,12)
AXIS=(0,3,2,1)


def read():
    h=sha256()
    for chain in range(8):
        for draw in (16,48):
            buf=(RAW/f"chain{chain}_draw{draw}.f32").read_bytes()
            h.update(buf)
            q=np.frombuffer(buf,dtype="<f4").astype(float).reshape(*SIZE,4,4)
            length=np.linalg.norm(q,axis=-1,keepdims=True)
            assert np.max(np.abs(length-1))<2e-6
            yield chain,draw,q/length
    if h.hexdigest()!=DIGEST:
        raise ValueError("old frame mismatch")


def matrix_field(q):
    v=q[...,1:]
    K=np.zeros(v.shape+(3,))
    for i in range(3):
        K[...,i,(i+1)%3]=-v[...,(i+2)%3]
        K[...,i,(i+2)%3]=v[...,(i+1)%3]
    return np.eye(3)+2*(q[...,0,None,None]*K+K@K)


def stencil(U):
    n=np.prod(SIZE)
    ids=np.arange(n).reshape(SIZE)
    inds,data=[],[]
    for j,a in enumerate(AXIS):
        T=U[...,j,:,:]
        for direction in (1,-1):
            inds.append(np.roll(ids,-direction,axis=a).ravel())
            data.append((T if direction>0 else np.roll(T,1,axis=a).swapaxes(-2,-1)).reshape(n,3,3))
    A=bsr_matrix((np.stack(data,axis=1).reshape(-1,3,3),np.stack(inds,axis=1).ravel(),
                  8*np.arange(n+1)),shape=(3*n,3*n))
    assert (A-A.T).nnz==0
    return 8*eye(3*n,format="csr")-A


def diagnostics():
    P,E=grid(3)
    boxroot=np.array([0,11,3,5])
    corners=(P+boxroot)%np.array(SIZE)
    vecs=np.eye(3)
    color_charge=[]
    volume=np.prod(SIZE)
    start=np.sin(.619*np.arange(3*volume)+1.777)
    for i,t,q in read():
        U=matrix_field(q)
        box=np.stack([U[tuple(corners[x])+(AXIS[axis],)] for x,y,axis in E])
        for e,(x,_,a) in enumerate(E):
            assert np.max(abs(box[e]-rotation(q[tuple(corners[x])+(AXIS[a],)])))<2e-15
        HB,R,g,b=square_energy(3,box,40)
        lbox=np.linalg.eigvalsh(HB)[0]
        # Compare against the full periodic operator before any fit.
        H=stencil(U)
        ix=np.ravel_multi_index(corners.T,SIZE)
        keep=(3*ix[:,None]+np.arange(3)).ravel()
        assert np.max(abs(H[keep][:,keep].toarray()-HB))<2.e-13
        vals,evec=eigsh(H,k=1,v0=start,which="SA",tol=1.e-8)
        low=vals[0]
        assert 0<low<lbox and np.linalg.norm(H@evec-low*evec)<1.e-7
        # All three components of one point source on the ordinary periodic grid.
        gs=[]
        for a in vecs:
            v=np.zeros(3*volume)
            v[:3]=a
            try:
                y,info=cg(H,v,rtol=1.e-10,atol=1.e-14)
            except TypeError:
                y,info=cg(H,v,tol=1.e-10,atol=1.e-14)
            assert info==0 and np.linalg.norm(H@y-v)<2.e-10
            gs.append(y)
        weights=np.sum(np.array(gs).reshape(3,*SIZE,3)**2,axis=(0,5))
        shell=[round(float(z),9) for z in weights.sum(axis=(1,2,3))]
        # A tree frame at the 3^4 cutout. The assigned axis order is t,z,y,x.
        paths=[np.eye(3)]
        for y in range(1,len(P)):
            ee,x=next((e,x) for e,(x,j,d) in enumerate(E) if j==y)
            paths.append(box[ee].T@paths[x])
        z=np.array([P[x,0] for x,y,d in E],float)
        X=np.array([paths[x][:,0]*.12 if d==1 else np.zeros(3) for x,y,d in E])
        base=variation(3,box,X)[0]
        x1=variation(3,box,X*np.cos(.5*z[:,None]))[0]
        x2=variation(3,box,X*np.sin(.5*z[:,None]))[0]
        gain=(x1+x2-base)/(.12**2*54)
        color_charge.append(dict(chain=i,draw=t,cutout=round(float(lbox),7),
                periodic=round(float(low),7),bubble=round(float(b.sum()),9),
                modulation=round(float(gain),9),temporal=shell))
    assert len(color_charge)==16
    return dict(digest=DIGEST,shape=list(SIZE),beta=2.299188,rows=color_charge)


if __name__=="__main__":
    print(diagnostics())
