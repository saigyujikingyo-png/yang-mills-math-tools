"""Retrospective spatial test at every origin of the original 12^3 by 6 fields."""
import hashlib,sys,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'odd-curl'))
from frames import root,SHAPE,AXIS,star,mul,obs,flip,ahead

def scalar(x):
    out=0
    for i,j in ((1,2),(2,3),(3,1)):
        a,b=x[...,i,:],x[...,j,:]
        p=mul(mul(a,ahead(b,i)),mul(ahead(a,j)*star,b*star))[...,0]
        p=p+np.roll(p,1,axis=AXIS[i])
        out=out+p+np.roll(p,1,axis=AXIS[j])
    return out/12

def legs(u,l,shape):
    def sm(v,i,odd):
        out=v*0 if odd else v.copy()
        for k in range(1,l+1):
            s=np.roll(v,-k,axis=AXIS[i])
            t=np.roll(v,k,axis=AXIS[i])
            out+=(k*(s-t) if odd else s+t)*(2.**(-shape*k*k))
        return out
    def leg(I):
        v=u
        for i in (1,2,3):v=sm(v,i,i in I)
        return v
    return [leg(I) for I in ((3,),(1,2),(2,),(1,3))]

def det(x):
    a,b,c,d=x
    return a*b-c*d

def read(x,rng):
    o=obs(x)
    a,b=np.roll(o,1,0),np.roll(o,-1,0)
    p=(a+b)/2
    u=scalar(x)
    y=x.copy()
    h=rng.normal(size=x.shape[:-2]+(4,))
    h/=np.linalg.norm(h,axis=-1,keepdims=True)
    y[...,0,:]=h
    np.testing.assert_array_equal(scalar(y),u)
    y=np.stack([mul(mul(h,x[...,i,:]),ahead(h,i)*star) for i in range(4)],axis=-2)
    np.testing.assert_allclose(scalar(y),u,rtol=0,atol=1e-13)
    for i in range(4):
        y=flip(x,i)
        y[...,i,:]=np.roll(y[...,i,:],-1,axis=AXIS[i])*star
        np.testing.assert_allclose(scalar(y),flip(u,i),atol=1e-13,rtol=0)
    z=[np.mean(a*b)]
    for l,shape in configs:
        ell=legs(u,l,shape)
        d=det(ell)
        for i in range(4):
            np.testing.assert_allclose(det(legs(flip(u,i),l,shape)),(1 if not i else -1)*flip(d,i),atol=1e-11,rtol=0)
        # Cross-check the four convolutions at one origin by a direct 3D sum.
        q=np.arange(-l,l+1)
        X,Y,Z=np.meshgrid(q,q,q,indexing='ij')
        V=u[0,Z,Y,X]*(2.**(-shape*(X*X+Y*Y+Z*Z)))
        for a0,wt in zip(ell,[Z,X*Y,Y,X*Z]):
            assert abs(a0[0,0,0,0]-np.sum(V*wt))<1e-12
        g=np.sign(d)
        assert np.min(abs(d))>1e-13
        np.testing.assert_array_equal(g*g,1)
        R=2*(l+1)
        z.extend([np.mean(p*g),np.mean(p*d),np.mean(d*d),np.mean(g*np.roll(g,R,axis=1)),
                  np.mean((a-np.roll(a,R,axis=1))*(b-np.roll(b,R,axis=1)))/2])
    return z

configs=[(1,0),(2,0),(2,1)]
def run():
    digest=hashlib.sha256()
    rng=np.random.default_rng(77483)
    out=[]
    for i in range(8):
        vals=[]
        for draw in (16,48):
            data=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            digest.update(data)
            x=np.frombuffer(data,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            vals.append(read(x,rng))
        out.append(np.mean(vals,0))
    assert digest.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    out=np.array(out)
    def fmt(x):return np.asarray([float('%.10g'%v) for v in x.flatten()]).reshape(x.shape).tolist()
    return dict(sha256=digest.hexdigest(),columns=['H']+[f'{i}_{k}_{name}' for i,k in configs for name in ('b_sign','b_det','cost_det','overlap_sign','H-C')],mean=fmt(out.mean(0)),chain_se=fmt(out.std(0,ddof=1)/np.sqrt(8)),chains=fmt(out))
if __name__=='__main__':print(json.dumps(run(),indent=2))
