"""Independent complex 2 x 2 products on the archived 12^3 x 6 periodic fields."""
from pathlib import Path
from itertools import product
import hashlib,json
import numpy as np
here=Path(__file__).resolve().parent
root=here.parents[3]
H=here.parent/'loop-score'
units=np.array([[[1,0],[0,1]],[[1j,0],[0,-1j]],[[0,1],[-1,0]],[[0,1j],[1j,0]]],complex)
axis=[None,0,3,2,1]
def adj(x):return np.swapaxes(x.conj(),-2,-1)
def tr(x):return (x[...,0,0].real+x[...,1,1].real)*.5

def readings(raw):
    q=np.frombuffer(raw,dtype='<f4').reshape(6,12,12,12,4,4).astype(float)
    q/=np.linalg.norm(q,axis=-1,keepdims=True)
    field=np.einsum('...a,aij->...ij',q,units)
    def shift(X,t):
        return np.roll(X,-1 if t>0 else 1,axis=axis[abs(t)])
    def walk(*ds):
        val=np.eye(2)
        for t in reversed(ds):
            v=field[...,abs(t)-1,:,:]
            if t<0:v=adj(shift(v,t))
            val=v if val.ndim==2 else v@shift(val,t)
        return val
    values=[]
    for a in (2,3):
        face=(a,4,-a,-4)
        for i,j in zip(face,face[1:]+face[:1]):
            V=walk(j,1,-j,-i,-1,i)
            R=walk(j,-i,-j,i)
            alpha=shift(tr(walk(-i,-j,1,i,j,-1)),j)
            np.testing.assert_allclose(alpha,tr(R@adj(V)),rtol=0,atol=3e-14)
            M=(4*alpha*tr(V)-tr(R))/3
            direct=-sum(tr(e@R@adj(V)@e@V) for e in units[1:])/3
            np.testing.assert_allclose(M,direct,rtol=0,atol=3e-14)
            P=tr(walk(j,1,-j,-1))
            P2=shift(P,-i)
            values.append([tr(V).mean(),(P*P2).mean(),P.mean(),tr(R).mean(),M.mean(),(alpha**2).mean()])
    row=list(np.mean(values,axis=0))
    zh=[]
    for x,y in product((2,-2),(3,-3)):
        a,b=walk(x,4,-x),walk(y,4,-y)
        Q=tr(a@adj(b))
        np.testing.assert_allclose(Q,tr(walk(x,4,-x,y,-4,-y)),atol=3e-14,rtol=0)
        zh.append(Q.mean())
    return row+[np.mean(zh)]

def run():
    old=json.loads((H/'frames.json').read_text())
    dig=hashlib.sha256()
    rows=[]
    for chain in range(8):
        pair=[]
        for j in (16,48):
            buf=(root/'scalar'/'mixed_paired_cover_probe_data'/f'chain{chain}_draw{j}.f32').read_bytes()
            dig.update(buf)
            pair.append(readings(buf))
        rows.append(np.mean(pair,axis=0))
    assert dig.hexdigest()==old['sha256']
    rows=np.array(rows)
    np.testing.assert_allclose(rows[:,:3],np.asarray(old['chains'])[:,:3],rtol=0,atol=5.01e-10)
    rnd=lambda x:np.round(x,9).tolist()
    return dict(sha256=dig.hexdigest(),fields=16,centers=96,archived_only=True,
                labels='bent_time opposite_product temporal spatial root_mixed skew_squared bent_space_z'.split(),
                mean=rnd(rows.mean(axis=0)),chain_se=rnd(rows.std(axis=0,ddof=1)/np.sqrt(8)),chains=rnd(rows))
if __name__=='__main__':print(json.dumps(run(),indent=2))
