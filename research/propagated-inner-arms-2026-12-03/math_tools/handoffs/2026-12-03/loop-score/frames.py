"""Check the mixed contractions with direct ordered Wilson paths in the original frame."""
from pathlib import Path
import numpy as np,json,sys,hashlib
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'charged-inverse'))
sys.path.insert(0,str(base.parents[3]))
from scalar.shear_inverse_frames import avg, dot, mul, beta, root, SHAPE, star
from scalar.radial_shell_pilot import AXIS
import importlib.util
spec=importlib.util.spec_from_file_location('charged_frames',base.parent/'charged-inverse'/'frames.py')
ch=importlib.util.module_from_spec(spec)
spec.loader.exec_module(ch)

def path(x,ds):
    # axes here are numbered 1..4; the time axis has number 1
    delta=[0]*4
    v=np.array([1.,0,0,0])
    for step in ds:
        i=abs(step)-1
        delta[i]-=int(step<0)
        a=np.roll(x[...,i,:],tuple(-j for j in delta),axis=AXIS)
        if step<0:a=a*star
        v=mul(v,a)
        delta[i]+=int(step>0)
    assert delta==[0]*4
    return v[...,0]
def staplecheck(x):
    s6=op=tm=0
    for i in (2,3):
        shift=np.zeros(4,dtype=int)
        p=[i,4,-i,-4]
        ps=[]
        for a,b in zip(p,p[1:]+p[:1]):
            s6+=avg(np.roll(path(x,[a,b,1,-b,-a,-1]),tuple(-shift),axis=AXIS))
            ps.append(np.roll(path(x,[a,1,-a,-1]),tuple(-shift),axis=AXIS))
            shift[abs(a)-1]+=1 if a>0 else -1
        op+=avg(ps[0]*ps[2]+ps[1]*ps[3])
        tm+=sum(avg(w) for w in ps)
    old=ch.read(x)
    np.testing.assert_allclose((s6+op)*4/beta**2,old[:,5],atol=4e-13,rtol=0)
    np.testing.assert_allclose(tm*16/beta**3,old[:,6],atol=4e-13,rtol=0)
    return np.stack([s6/8,op/4,tm/8,old[:,2]*beta**2,old[:,3]*beta**2],axis=1)
def check():
    sha=hashlib.sha256();out=[]
    for i in range(8):
        rows=[]
        for j in [16,48]:
            data=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{j}.f32').read_bytes()
            sha.update(data)
            x=np.frombuffer(data,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            rows.append(staplecheck(x))
        out.append(np.mean(rows,axis=(0,1)))
    assert sha.hexdigest()==json.loads((base.parent/'charged-inverse'/'frames.json').read_bytes())['sha256']
    def rnd(x):return np.round(x,9).tolist()
    out=np.array(out)
    return dict(sha256=sha.hexdigest(),columns=['chair','opposite_product','temporal','diag_scaled','cross_scaled'],
                mean=rnd(out.mean(axis=0)),se=rnd(out.std(axis=0,ddof=1)/np.sqrt(8)),chains=rnd(out))
if __name__=='__main__':print(json.dumps(check(),indent=2))
