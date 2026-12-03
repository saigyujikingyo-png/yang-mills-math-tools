"""All regressions in this file are retrospective. No automatic confidence statements."""
from pathlib import Path
from hashlib import sha256
import json
import numpy as np

here=Path(__file__).resolve().parent

def stats(a):
    y=np.asarray(a)
    assert y.shape==(16,)
    delete=(y.sum()-y)/15
    return [round(float(v),14) for v in (y.mean(),y.std(ddof=1)/4,delete.min(),delete.max(),
                                          y[::2].mean(),y[1::2].mean())]

def read():
    p=here/'modes.csv'
    assert sha256(p.read_bytes()).hexdigest()=='814aefd691c3497284438c07657c0897532a994316be8b6b520178102c604f29'
    data=np.loadtxt(p,delimiter=',').reshape(16,216,4)
    old=np.loadtxt(here.parent/'rank-arms/local.csv',delimiter=',')
    v0,r0,f0,g0,*_=old.reshape(8,96,2,10).mean(1).reshape(16,10).T
    assert np.max(abs(data.sum(1)-np.stack([v0,g0,f0,r0],axis=-1)))<1.e-14
    v,g,f,r=data.transpose(2,0,1)
    assert v.min()>0
    k=np.indices((6,6,6)).reshape(3,-1)
    dist=(np.minimum(k,6-k)**2).sum(0)
    assert np.allclose(data,data.reshape(16,6,6,6,4)[:,(-np.arange(6))%6]
            [:,:,(-np.arange(6))%6][:,:,:,(-np.arange(6))%6].reshape(16,216,4),rtol=0,atol=2.e-16)
    output={'parameters':{'L':6,'beta':2.510363,'chains':16,'frames_per_chain':96,'new_chains':0},
            'columns':['mean','chain_se','delete_min','delete_max','even','odd'],
            'raw':{str(i):stats(a.sum(1)) for i,a in enumerate([v,g,f,r])}}
    for name,total,cross,u in [('single',f,g,1/40),('signed',5*f-4*r,2*g-f,1/20)]:
        cost=u*u*v
        gain=2*u*cross-cost
        resid=total-gain
        entries={}
        for d in (-1,0,1,2,3,5,8,12,16,20,27):
            inside=dist<=d
            def pair(x):
                return [stats(x[:,inside].sum(1)),stats(x[:,~inside].sum(1))]
            entries[str(d)]={'rank':int(inside.sum()),'power':pair(total),'gram':pair(cost),'residual':pair(resid)}
        a=cost.mean(0)
        gram={f'1e-{d}':round(float(np.where(a<=10.**-d,a,2*np.sqrt(a*10.**-d)-10.**-d).sum()),14)
              for d in (6,7,8,9)}
        output[name]={'u':u,'gain':stats(gain.sum(1)),'total':stats(total.sum(1)),
                      'residual':stats(resid.sum(1)),'plug_in_gram':gram,'balls':entries}
    folded=5*f-(4-3519/50000)*r-(2*g-f)/10+v/400
    output['folded']={'signed_cap':stats(folded.sum(1)),
                      'norm_difference_cap':stats((f-r).sum(1)),
                      'outside_27':stats(folded[:,dist>3].sum(1))}
    p=here.parent/'rank-residual/odd.csv'
    assert sha256(p.read_bytes()).hexdigest()=='10884978454d687f9b3b4f79f87767162f1610c7e9264a83561461dc09ccd5c9'
    old=np.loadtxt(p,delimiter=',').reshape(64,96,7)
    assert np.all(old[:,:,0]==np.arange(64)[:,None]) and np.all(old[:,:,1]==np.arange(96))
    v,g,f,r=old.mean(1).T[2:6]
    def stat64(t):
        assert t.shape==(64,)
        return [round(float(z),14) for z in (t.mean(),t.std(ddof=1)/8,t[::2].mean(),t[1::2].mean())]
    witness=(g-f)/24-v/2304-f/8
    assert abs(witness.mean()-1.8768081e-5)<1.e-12
    gain=(2*g-f)/10-v/400
    output['separate_64']={'columns':['mean','chain_se','cold','hot'],
        'original_odd':stat64(witness),'C3':stat64(r),'raw':stat64(5*f-4*r),
        'gain':stat64(gain),'signed_cap':stat64(5*f-(4-3519/50000)*r-gain),
        'drop_C3':stat64(5*f-gain)}
    return output

if __name__=='__main__':print(json.dumps(read(),indent=2))
