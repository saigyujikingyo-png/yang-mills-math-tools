"""Neighbouring-slice Wick contraction on the archived ordinary 12^3 x 6 Wilson fields."""
from pathlib import Path
import hashlib,json,sys
from itertools import combinations,product
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[4]))
from scalar.shear_inverse_frames import ahead,avg,beta,dot,mul,root,SHAPE,star,staple
L=beta*max(1-1.5/beta,68/157)/(beta+2)

def cycle(x,i):
    a,b=x[...,i,:],x[...,3,:]
    return [a,ahead(b,i),ahead(a,3)*star,b*star]

def paircost(x,y):
    # Sum the six second, four third and one fourth order contractions.
    v=[dot(a,b) for a,b in zip(x,y)]
    n=sum(dot(mul(x[i-1],x[i]),mul(y[i-1],y[i])) for i in range(4))
    return 4*(n+v[0]*v[2]+v[1]*v[3]),16*sum(v),64+0*v[0]

def brute():
    rng=np.random.default_rng(4511)
    g=rng.normal(size=(2,4,5,4))
    g/=np.linalg.norm(g,axis=-1,keepdims=True)
    x,y=g
    basis=np.eye(4)
    for i,z in enumerate(paircost(x,y),2):
        value=np.zeros(len(z))
        for sub in combinations(range(4),i):
            ls=np.array(list(product(range(4),repeat=i)))
            def read(row):
                v=[a[None,...] for a in row]
                for k,j in enumerate(sub):v[j]=basis[ls[:,k],None,:]
                return mul(mul(v[0],v[1]),mul(v[2],v[3]))[...,0]
            value+=(read(x)*read(y)).sum(axis=0)
        np.testing.assert_allclose(value,z,rtol=0,atol=2e-12)

def grad(x):
    return (sum(staple(x,3,1))-2*L*x[...,1,:],
            -sum(staple(x,3,2))+2*L*x[...,2,:],
            sum(staple(x,1,3))-sum(staple(x,2,3)))
def read(x):
    q=x[...,0,:]
    y=x.copy()
    for i in (1,2,3):
        y[...,i,:]=mul(mul(q,ahead(x[...,i,:],0)),ahead(q,i)*star)
    u,v=grad(x),grad(y)
    m=avg(dot(x[...,3,:],u[2]))*np.sqrt(np.prod(SHAPE[1:4]))/2
    cross=avg(sum(dot(a,b) for a,b in zip(u,v)))/beta
    diag=avg(sum(dot(a,a) for a in u))/beta+(16*L**2+48)/beta**2+128/beta**3+128/beta**4
    mix=sum(np.array([avg(a)/beta**j for j,a in enumerate(paircost(cycle(x,i),cycle(y,i)),2)]) for i in (1,2))
    j=cross+16*L**2/beta**2+mix.sum(axis=0)
    assert np.all(j<=(diag+np.roll(diag,-1))/2+1e-11)
    return np.stack([m*(m-np.roll(m,-2)),m*(np.roll(m,-1)-np.roll(m,-3)),diag,j,cross,*mix],axis=1)
def run():
    brute()
    sha=hashlib.sha256()
    rng=np.random.default_rng(89453)
    out=[]
    for i in range(8):
        ch=[]
        for draw in (16,48):
            raw=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            sha.update(raw)
            x=np.frombuffer(raw,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            row=read(x)
            h=rng.normal(size=x.shape[:-2]+(4,))
            h/=np.linalg.norm(h,axis=-1,keepdims=True)
            other=np.stack([mul(mul(h,x[...,k,:]),ahead(h,k)*star) for k in range(4)],axis=-2)
            np.testing.assert_allclose(read(other),row,atol=1e-11,rtol=0)
            ch.append(row.mean(axis=0))
        out.append(np.mean(ch,axis=0))
    assert sha.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    def rnd(x):return np.round(x,9).tolist()
    out=np.array(out)
    return dict(sha256=sha.hexdigest(),columns="d0 d1 diagonal cross first mixed2 mixed3 mixed4".split(),
                mean=rnd(out.mean(axis=0)),chain_se=rnd(out.std(axis=0,ddof=1)/np.sqrt(len(out))),chains=rnd(out))
if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    print(json.dumps(run(),indent=2))
