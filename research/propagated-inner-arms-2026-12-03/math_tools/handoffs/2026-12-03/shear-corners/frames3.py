"""Both reflection arms, all eight corners and the 27 ordered differences at every site."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
from corners import expand,qs,wrap
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'shear-aperture'))
from fields import SHAPE,root,obs,scalar,det,legs,configs,AXIS
def shift(x,p,R):return np.roll(x,tuple(R*i for i in p),axis=AXIS[1:])
def run():
    sha=hashlib.sha256()
    rows=[]
    for i in range(8):
        chain=[]
        for draw in (16,48):
            d=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            sha.update(d)
            x=np.frombuffer(d,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            u,o=scalar(x),obs(x)
            a,b=np.roll(o,1,0),np.roll(o,-1,0)
            rec=[np.mean(a*b)]
            for R in (4,6):
                A,B=a.copy(),b.copy()
                W=1.
                for q,axis in zip(qs,AXIS[1:]):
                    p=float(q)
                    W*=1-p*p
                    A-=p*np.roll(A,R,axis=axis)
                    B-=p*np.roll(B,R,axis=axis)
                amp=np.mean(A*B)/W
                raw=sum(float(c)*np.mean(a*shift(b,pos,R)) for pos,c in expand())
                assert abs(amp-raw)<2e-14
                rec.extend([amp,amp*float(wrap((12//R,)*3))])
            for l,k in configs:
                R=2*(l+1)
                g=np.sign(det(legs(u,l,k)))
                # These are RP tests for transverse filtering, not pointwise sign assertions.
                for axis,q in zip(AXIS[1:],qs):
                    g=sum(float(q)**j*np.roll(g,-j*R,axis=axis) for j in range(12//R))/float(1-q**(12//R))
                rec.append(np.mean(g*g)*np.prod([float(1-q*q) for q in qs])/float(wrap((12//R,)*3)))
            chain.append(rec)
        rows.append(np.mean(chain,0))
    rows=np.array(rows)
    assert sha.hexdigest()=='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'
    return dict(sha256=sha.hexdigest(),columns=['H','D4','wrap4*D4','D6','wrap6*D6','dual_10','dual_20','dual_21'],mean=rows.mean(0).round(11).tolist(),chain_se=(rows.std(0,ddof=1)/np.sqrt(8)).round(11).tolist(),chains=rows.round(11).tolist())
if __name__=='__main__':print(json.dumps(run(),indent=2))
