"""Old short circle. Only spatial links of one of the two cuts enter g."""
import sys,hashlib,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'odd-curl'))
from frames import root,SHAPE,AXIS,beta,loop,dot,obs,flip,star,mul,ahead

def mag(x):
    def sid(i,k,s):
        return (s/2)*(loop(x,i,s*k)-loop(x,-i,s*k))
    def term(i,j,k):
        return sum(s*dot(sid(i,k,s),sid(j,k,s)) for s in (1,-1))
    return beta*(term(2,3,4)-term(2,4,3))

def row(x,rng):
    o=obs(x)
    g=mag(x)
    t=AXIS[0]
    a=AXIS[3]
    for i in range(4):
        y=flip(x,i)
        y[...,i,:]=np.roll(y[...,i,:],-1,axis=AXIS[i])*star
        np.testing.assert_allclose(mag(y),(1 if i==0 else -1)*flip(g,i),atol=4e-13,rtol=0)
    h=rng.normal(size=x.shape[:-2]+(4,))
    h/=np.linalg.norm(h,axis=-1,keepdims=True)
    y=np.stack([mul(mul(h,x[...,i,:]),ahead(h,i)*star) for i in range(4)],axis=-2)
    np.testing.assert_allclose(mag(y),g,atol=4e-13,rtol=0)
    y=x.copy()
    y[...,0,:]=h
    np.testing.assert_array_equal(mag(y),g)
    A=np.roll(o,1,axis=t)
    B=np.roll(o,-1,axis=t)
    def shift(f,k=1):return np.roll(f,2*k,axis=a)
    H=np.mean(A*B)
    C=np.mean(A*(shift(B)+shift(B,-1)))/2
    loss=np.mean((A-shift(A))*(B-shift(B)))/2
    assert abs(H-C-loss)<1e-14
    b=np.mean(g*(A+B))/2
    G=np.mean(g*g)
    score=b/4-G/64
    return [H,C,loss,b,G,score,1.25*H-C-(3/4)*(63/65)*score]+[np.mean(g*shift(g,k)) for k in (1,2,3)]

def run():
    digest=hashlib.sha256()
    rng=np.random.default_rng(6643)
    out=[]
    for i in range(8):
        rows=[]
        for draw in (16,48):
            data=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            digest.update(data)
            x=np.frombuffer(data,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            rows.append(row(x,rng))
        out.append(np.mean(rows,axis=0))
    assert digest.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    out=np.array(out)
    def fmt(x):return x.round(12).tolist()
    return dict(sha256=digest.hexdigest(),columns=['H','C','H-C','b','G','score','slack','G1','G2','G3'],mean=fmt(out.mean(0)),chain_se=fmt(out.std(0,ddof=1)/np.sqrt(8)),chains=fmt(out))
if __name__=='__main__':print(json.dumps(run(),indent=2))
