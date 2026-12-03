"""Three spatially odd, time-even plaquette-curl components. No calibration is assumed."""
from pathlib import Path
import json,hashlib,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
from scalar.shear_inverse_frames import dot,star,mul,root,SHAPE,AXIS,beta,ahead
from audit import row
def loop(x,a,b):
    u=x[...,abs(a)-1,:];v=x[...,abs(b)-1,:]
    A=AXIS[abs(a)-1];B=AXIS[abs(b)-1]
    if a<0:u=np.roll(u,1,axis=A)*star
    if b<0:v=np.roll(v,1,axis=B)*star
    return mul(mul(u,np.roll(v,-int(np.sign(a)),axis=A)),mul(np.roll(u,-int(np.sign(b)),axis=B)*star,v*star))[...,1:]
def obs(x):
    def side(i,j,s):
        return (s/2)*(loop(x,i,s*j)-loop(x,-i,s*j))
    def cl(i,j):
        return (side(i,j,1)+side(i,j,-1))/2
    def term(i,j,k):
        y=dot(cl(i,1),cl(j,1))
        # 1=time; the k plaquettes use half-steps in k, the time ones use the centered step.
        t=(np.roll(y,-1,axis=AXIS[k-1])-np.roll(y,1,axis=AXIS[k-1]))/2
        return t+sum(s*dot(side(i,k,s),side(j,k,s)) for s in (1,-1))
    return beta*(term(2,3,4)-term(2,4,3))
def flip(x,i):
    return np.roll(np.flip(x,axis=AXIS[i]),1,axis=AXIS[i])
def check(x,o,rng):
    for i in range(4):
        y=flip(x,i)
        y[...,i,:]=np.roll(y[...,i,:],-1,axis=AXIS[i])*star
        np.testing.assert_allclose(obs(y),(1 if i==0 else -1)*flip(o,i),atol=4e-13,rtol=0)
    h=rng.normal(size=x.shape[:-2]+(4,))
    h/=np.linalg.norm(h,axis=-1,keepdims=True)
    y=np.stack([mul(mul(h,x[...,i,:]),ahead(h,i)*star) for i in range(4)],axis=-2)
    np.testing.assert_allclose(obs(y),o,atol=4e-13,rtol=0)
def read(o):
    def C(t,k):return np.mean(o*np.roll(o,(-t,-2*k),axis=(0,1)))
    v=[C(0,0),-C(0,1)]
    for t in (2,3):
        z=[C(t,k) for k in range(6)]
        np.testing.assert_allclose(z[1:],z[:0:-1],atol=2e-14,rtol=0) if t==3 else None
        alt=sum((-1)**j*x for j,x in enumerate(z))
        u=sum((-1)**j*np.roll(o,-2*j,axis=1) for j in range(6))/np.sqrt(6)
        assert abs(alt-np.mean(u*np.roll(u,-t,axis=0)))<2e-14
        v.extend([z[0],alt])
        # Keep both signs of the shift on each individual field.
        for m in (1,2):
            w=row(m)
            est=z[0]+sum(float(w[j])*(z[j]+z[-j]) for j in range(1,m+1))
            v.extend([est,alt-est])
    return v
def run():
    sha=hashlib.sha256()
    rng=np.random.default_rng(8234)
    out=[]
    for i in range(8):
        vals=[]
        for draw in (16,48):
            data=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            sha.update(data)
            x=np.frombuffer(data,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            o=obs(x)
            check(x,o,rng);vals.append(read(o))
        out.append(np.mean(vals,axis=0))
    assert sha.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    out=np.array(out)
    def rnd(v):return v.round(12).tolist()
    labels=['C00','K']+[f'{s}_{t}' for t in (2,3) for s in ('H','G','A1','G-A1','A2','G-A2')]
    return dict(sha256=sha.hexdigest(),columns=labels,mean=rnd(out.mean(axis=0)),se=rnd(out.std(axis=0,ddof=1)/np.sqrt(8)),chains=rnd(out))
if __name__=='__main__':print(json.dumps(run(),indent=2))
