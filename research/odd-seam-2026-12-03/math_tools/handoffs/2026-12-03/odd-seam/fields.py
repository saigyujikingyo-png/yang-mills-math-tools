"""Replay 8 x 2 archived SU(2) fields. The odd-lag sum is signed, not a conditional square."""
from pathlib import Path
import hashlib, json, sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[3]))
from scalar.shear_inverse_frames import ahead, beta, dot, mul, root, star, SHAPE, staple
from scalar.radial_shell_pilot import AXIS

def plane(x,i,j):
    a=x[...,i,:]
    b=x[...,j,:]
    return dot(mul(a,ahead(b,i)),mul(b,ahead(a,j)))

def read(x,duration):
    T,L,_,_=x.shape[:4]
    assert L==12 and T==6
    s=np.sqrt(duration*L**2)
    vol=duration*L**3
    def slab(z):
        return sum(np.roll(z,-j,axis=0) for j in range(duration))[:(T if duration<T else 1)]
    y,xind=np.indices((L,L))
    dots=[]; opp=[]; mag=[]; obs=[]; singles=[]
    for u,v,k in [(1,2,3),(2,3,1),(3,1,2)]:
        X,Y=staple(x,u,k),staple(x,v,k)
        cross=[dot(a,b) for a in X for b in Y]
        dots.append([float(z.mean()) for z in cross])
        opp.extend([dot(*X).mean(),dot(*Y).mean()])
        ax,ay=plane(x,u,k),plane(x,v,k)
        np.testing.assert_allclose(ax,dot(X[0],x[...,k,:]),rtol=0,atol=2e-14)
        np.testing.assert_allclose(ay,dot(Y[0],x[...,k,:]),rtol=0,atol=2e-14)
        # Only the difference and the alternating sum survive. The constant in Y cancels.
        sx,sy=[-beta*z.transpose(0,AXIS[k],AXIS[v],AXIS[u]).sum(axis=1) for z in (ax,ay)]
        m=beta*(ay-ax).sum(axis=(1,2,3))/np.sqrt(L**3)
        mag.append([float(m@m/T),float(np.mean(slab(m)**2)/duration)])
        parity=(-1.)**(xind-y)
        for bx,by,mm in zip(slab(sx),slab(sy),slab(m)):
            e,f=(np.sum(z*parity)/np.sqrt(vol) for z in (bx,by))
            singles.append([e*e+f*f,2*e*f])
            for a in (-1,1):
                for b in (-1,1):
                    d=(a*xind-b*y)%L
                    fx=bx if a==1 else np.roll(bx,1,axis=1)
                    fy=by if b==1 else np.roll(by,1,axis=0)
                    # B_j contains XZ at d=j but YZ at d=j+1.
                    B=(np.bincount(d.ravel(),weights=fx.ravel(),minlength=L)
                       -np.bincount(((d-1)%L).ravel(),weights=fy.ravel(),minlength=L))/s
                    c=np.array([B@np.roll(B,i)/L for i in range(L)])
                    p=B.sum()**2/L
                    q=(B@((-1.)**np.arange(L)))**2/L
                    assert abs(p-mm**2/duration)<3e-11 and abs(q-(a*e+b*f)**2)<3e-11
                    assert abs(p-q-2*np.sum(c[1::2]))<3e-11
                    obs.append([p,q,p-q,c[0],*c[1:L//2:2]])
    p,q,*res=np.mean(obs,axis=0)
    assert abs(np.mean(singles,axis=0)[0]-q)<3e-11
    assert abs(np.mean(mag,axis=0)[1]-p)<3e-11
    return np.array([np.mean(dots),np.mean(opp),np.mean(mag,axis=0)[0],
                     p,q,*res,np.mean(singles,axis=0)[1]])

def main():
    digest=hashlib.sha256()
    chains=[]
    rng=np.random.default_rng(28732)
    for i in range(8):
        frames=[]
        for d in [16,48]:
            data=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{d}.f32').read_bytes()
            digest.update(data)
            x=np.frombuffer(data,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            row=np.stack([read(x,d) for d in (2,4,6)])
            h=rng.normal(size=x.shape[:-2]+(4,))
            h/=np.linalg.norm(h,axis=-1,keepdims=True)
            u=np.stack([mul(mul(h,x[...,j,:]),ahead(h,j)*star) for j in range(4)],axis=-2)
            np.testing.assert_allclose(np.stack([read(u,d) for d in (2,4,6)]),row,atol=5e-11,rtol=0)
            frames.append(row)
        chains.append(np.mean(frames,axis=0))
    assert digest.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    def rounded(x):return np.round(x,9).tolist()
    y=np.array(chains)
    assert y.shape==(8,3,11)
    print(json.dumps(dict(sha256=digest.hexdigest(),window_lengths=[2,4,6],columns=
          'cross_pin opposite_pin W0 chi0 chi_pi chi0_minus_pi c0 c1 c3 c5 raw_pi_cross'.split(),
          mean=rounded(y.mean(axis=0)),chain_se=rounded(y.std(axis=0,ddof=1)/np.sqrt(8)),
          chains=rounded(y)),indent=2))

if __name__=='__main__':main()
