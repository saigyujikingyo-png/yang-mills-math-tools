"""True two-arm sums, grouped site costs, and the inverse on all three sign trials."""
from pathlib import Path
from itertools import product
import sys
import json
import hashlib
import numpy as np

from cube import PROFILES,profile,stencil,combine,factors,wrap
from slab import forward,inverse
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'shear-aperture'))
from fields import scalar,obs,root,SHAPE,AXIS,det,legs,configs


def shift(x,k):
    return np.roll(x,k,axis=AXIS[1:])


def apply(x,cs,axis,R):
    return sum(float(c)*np.roll(x,j*R,axis=axis) for j,c in enumerate(cs))


def one(x):
    u=scalar(x)
    o=obs(x)
    left,right=np.roll(o,1,0),np.roll(o,-1,0)
    trials={(k,l): np.sign(det(legs(u,k,l))) for k,l in configs}
    scores=[]
    H=np.mean(left*right)
    legacy=[H]
    for R in [4,6]:
        n=12//R
        # Only x mod L is grouped. Opposite lags are sampled separately.
        lagged={k:np.mean(left*shift(right,k)) for k in product(range(0,12,R),repeat=3)}
        for name in PROFILES:
            power,qs,_=profile(name)
            a,b=left,right
            for axis,q in zip(AXIS[1:],qs):
                a=apply(a,forward(q,power),axis,R)
                b=apply(b,forward(q,power),axis,R)
            D=float(factors(name))*np.mean(a*b)
            raw=sum(float(v)*lagged[tuple((i*R)%12 for i in k)] for k,v in stencil(name).items())
            grouped=sum(float(v)*lagged[k] for k,v in combine(name,R,(12,)*3).items())
            assert abs(D-raw)+abs(grouped-raw)<5e-13
            if name=='eight':
                legacy+=[D,D*float(wrap(name,(n,)*3))]
            scores.append([H,D,D-.4*H])
    inverse_scores=[]
    for (k,l),g in trials.items():
        R=2*(k+1)
        n=12//R
        assert np.all(g*g==1)
        for name in PROFILES:
            power,qs,_=profile(name)
            a,b,v=left,right,g
            for axis,q in zip(AXIS[1:],qs):
                a=apply(a,forward(q,power),axis,R)
                b=apply(b,forward(q,power),axis,R)
                v=apply(v,inverse(n,q,power),axis,-R)
            for f,y in [(left,a),(right,b)]:
                assert abs(np.mean(f*g)-np.mean(y*v))<2e-13
            price=np.mean(v*v)/float(factors(name))
            if name=='eight':
                legacy.append(price/float(wrap(name,(n,)*3)))
            inverse_scores.append([np.mean(left*g),np.mean(right*g),price])
    return np.array(legacy),np.array(scores),np.array(inverse_scores)


def run():
    saved=json.loads((here.parent/'shear-corners'/'frames3.json').read_text())
    digest=hashlib.sha256()
    rows=[]
    for i in range(8):
        both=[]
        for draw in (16,48):
            data=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            digest.update(data)
            x=np.frombuffer(data,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            both.append(one(x))
        rows.append([np.mean(p,axis=0) for p in zip(*both)])
    assert saved['sha256']==digest.hexdigest()
    old,direct,dual=map(np.array,zip(*rows))
    np.testing.assert_allclose(old,saved['chains'],rtol=0,atol=5.2e-12)
    def table(a,labels):
        return dict(labels=labels,mean=a.mean(axis=0).round(12).tolist(),
                    se=(a.std(axis=0,ddof=1)/np.sqrt(8)).round(12).tolist(),
                    chains=a.round(12).tolist())
    return dict(sha256=digest.hexdigest(),old_entries=int(old.size),fields=16,
                direct=table(direct,[[R,p] for R in [4,6] for p in PROFILES]),
                dual=table(dual,[[k,l,p] for k,l in configs for p in PROFILES]))


if __name__=='__main__':
    print(json.dumps(run(), indent=2))
