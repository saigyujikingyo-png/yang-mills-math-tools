"""Independent complex SU(2) and real derivative tensor checks on frozen periodic fields."""
from pathlib import Path
from hashlib import sha256
from itertools import combinations,product
import json
import numpy as np
root=Path(__file__).resolve().parents[4]
up=root/'math_tools/handoffs/2026-12-03/charged-inverse'
b=2.299188
lam=b*max(1-1.5/b,68/157)/(b+2)
axes=(0,3,2,1)
basis=np.array([[[1,0],[0,1]],[[1j,0],[0,-1j]],[[0,1],[-1,0]],[[0,1j],[1j,0]]],complex)
def adj(x):return np.conjugate(x.swapaxes(-1,-2))
def tr(x):return ((x[...,0,0]+x[...,1,1])/2).real
def inner(a,b):return np.sum((a*b.conj()).real,axis=(-1,-2))/2
def shift(x,i,back=False):return np.roll(x,1 if back else -1,axis=axes[i])
def loops_and_grad(x):
    gx={1:-2*lam*x[1],2:2*lam*x[2],3:np.zeros_like(x[3])}
    faces=[];m=0.
    for h,sign in [(1,1),(2,-1)]:
        a=[x[h],shift(x[3],h),adj(shift(x[h],3)),adj(x[3])]
        faces.append(a)
        m=m+sign*tr(a[0]@a[1]@a[2]@a[3])
        for j,(orient,offset) in enumerate([(h,None),(3,h),(h,3),(3,None)]):
            t=a[(j+1)%4]@a[(j+2)%4]@a[(j+3)%4]
            grad=adj(t) if j<2 else t
            if offset is not None:grad=shift(grad,offset,True)
            gx[orient]+=sign*grad
    return faces,gx,m.mean(axis=(1,2,3))*np.sqrt(12**3)
def replacements(x,subset):
    ys=[];I=np.eye(2,dtype=complex)
    for r in product(range(4),repeat=len(subset)):
        a=list(x)
        for j,k in zip(subset,r):a[j]=basis[k]
        v=I
        for z in a:v=v@z
        ys.append(tr(v))
    return np.stack(ys,axis=-1)
def mixed_terms():
    # Tabulate every derivative over the four orthonormal matrices, then contract
    # only the unmarked slots. Two adjacent remaining edges form a matrix product.
    for degree in (2,3,4):
        for sub in combinations(range(4),degree):
            free=[i for i in range(4) if i not in sub]
            def take(v):
                a=[None]*4
                for j,k in zip(free,v):a[j]=basis[k]
                return replacements(a,sub)
            R=np.stack([take(v) for v in product(range(4),repeat=len(free))])
            yield degree,free,R@R.T
tables=list(mixed_terms())
def coords(x):return np.einsum('...ab,kab->...k',x,basis.conj()).real/2
def mixed(u,v):
    def features(ls,I):
        if len(I)==1:return ls[I[0]]
        a,b=I
        return (ls[a][..., :,None]*ls[b][...,None,:]).reshape(ls[a].shape[:-1]+(16,))
    u,v=list(map(coords,u)),list(map(coords,v))
    out=np.zeros((3,6))
    for k,I,H in tables:
        if not I:
            assert H[0,0]==64
            out[k-2]+=H[0,0]
        else:
            au=features(u,I).reshape(6,-1,len(H));av=features(v,I).reshape(6,-1,len(H))
            out[k-2]+=np.sum((au@H)*av,axis=2).mean(axis=1)
    return out
def read(raw):
    a=np.frombuffer(raw,dtype='<f4').reshape(6,12,12,12,4,4).astype(np.float64)
    a/=np.sqrt((a*a).sum(axis=-1,keepdims=True))
    u=np.einsum('...k,kab->...ab',a,basis)
    x=[u[...,i,:,:] for i in range(4)]
    y=[None]+[x[0]@shift(x[i],0)@adj(shift(x[0],i)) for i in (1,2,3)]
    h,dx,m=loops_and_grad(x);k,dy,n=loops_and_grad(y)
    assert abs(n-np.roll(m,-1)).max()<3e-12
    def ip(d,e):return sum(inner(d[i],e[i]).mean(axis=(1,2,3)) for i in (1,2,3))/b
    j=ip(dx,dy);d=ip(dx,dx);r=16*lam**2/b**2
    cross=sum(mixed(a,z) for a,z in zip(h,k))/b**np.arange(2,5)[:,None]
    diag=d+r+48/b**2+128/b**3+128/b**4
    signed=j+r+cross.sum(axis=0)
    assert np.all(signed<=(diag+np.roll(diag,-1))/2+1e-10)
    return np.stack([m*(m-np.roll(m,-2)),m*(np.roll(m,-1)-np.roll(m,-3)),diag,signed,j,*cross],axis=1)
def run():
    sha=sha256();values=[]
    for i in range(8):
        for j in (16,48):
            raw=(root/'scalar/mixed_paired_cover_probe_data'/f'chain{i}_draw{j}.f32').read_bytes()
            sha.update(raw);values.append(read(raw))
    older=json.loads((up/'frames.json').read_text())
    assert older['sha256']==sha.hexdigest()
    mat=np.stack(values).reshape(8,2,6,8).mean(axis=(1,2))
    for n,x in [('chains',mat),('mean',mat.mean(axis=0)),('chain_se',mat.std(axis=0,ddof=1)/np.sqrt(8))]:
        assert np.max(np.abs(x-np.array(older[n])))<5.01e-10,n
    return dict(fields=16,centers=96,elements=64,common_sha=sha.hexdigest(),stencils=len(tables),
                columns=older['columns'],mean=mat.mean(axis=0).round(8).tolist(),
                chain_se=(mat.std(axis=0,ddof=1)/np.sqrt(8)).round(8).tolist())
if __name__=='__main__':print(json.dumps(run(),indent=2))
