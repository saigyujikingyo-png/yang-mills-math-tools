"""Paired signs on the 12^3 x 6 stored fields. Unnormalized quantities only."""
from hashlib import sha256
from math import sqrt
import json
import numpy as np
from control import ROOT

RAW=ROOT/'scalar'/'mixed_paired_cover_probe_data'
HASH='9186d8b9a221b50823d28de5e673fb8b5655d1f3951141043da0ca6897edaad4'

def mul(x,y):
    a,b=x[...,1:],y[...,1:]
    return np.concatenate([x[...,:1]*y[...,:1]-np.sum(a*b,axis=-1,keepdims=True),
                           x[...,:1]*b+y[...,:1]*a+np.cross(a,b)],axis=-1)

def row(u):
    beta=2.299188
    A=4/beta
    y,z=u[...,2,:],u[...,3,:]
    p=np.sum(mul(y,np.roll(z,-1,2))*mul(z,np.roll(y,-1,1)),axis=-1)
    f=p-np.roll(p,-2,2)
    g=f-np.roll(f,-1,3)
    out=[]
    for n in (1,2):
        lo,hi=np.roll(f,n,0),np.roll(f,-n,0)
        D=np.mean(lo*hi)
        numerator=A/8*np.mean(g*(np.roll(g,n,0)+np.roll(g,-n,0)))
        tag=0.
        den=0.
        for sign in (-1,1):
            w=(1+sign*g/4)/2
            pair=(lo+sign*A)*(hi+sign*A)/2
            tag+=np.mean(pair*(w-np.roll(w,1,3)))
            den+=np.mean(pair)
        assert abs(tag-numerator)<3.e-15 and abs(den-D-A*A)<3.e-14
        W=np.mean(np.roll(g,n,0)*np.roll(g,-n,0))
        assert abs(W-(2*D-np.mean(hi*(np.roll(lo,1,3)+np.roll(lo,-1,3)))))<1.e-14
        floor=2/(513*beta*2881**n)
        out.append([D,W,numerator,numerator-floor*den])
    return np.array(out)

def stats(x):
    return {'columns':['D','W2n(g)','numerator','numerator-floor*(D+A^2)'],
            'sha256':HASH, 'rows_n':[1,2],'chains':x.tolist(),
            'mean':np.mean(x,axis=0).round(12).tolist(),
            'SE':(np.std(x,axis=0,ddof=1)/sqrt(len(x))).round(12).tolist()}

def sample():
    digest=sha256()
    chains=[]
    for j in range(8):
        records=[]
        for draw in (16,48):
            raw=(RAW/f'chain{j}_draw{draw}.f32').read_bytes()
            digest.update(raw)
            u=np.frombuffer(raw,dtype='<f4').reshape(6,12,12,12,4,4).astype(float)
            records.append(row(u/np.linalg.norm(u,axis=-1,keepdims=True)))
        chains.append(np.mean(records,axis=0))
    assert digest.hexdigest()==HASH
    return stats(np.array(chains).round(12))

def check(stored):
    rng=np.random.default_rng(438598)
    u=rng.normal(size=(6,4,4,4,4,4))
    row(u/np.linalg.norm(u,axis=-1,keepdims=True))
    assert stats(np.array(stored['chains']))==stored
    if (RAW/'chain0_draw16.f32').exists():
        assert sample()==stored
        print('Raw field replay with both tags passed.')
    else:
        print('Stored chain summaries and synthetic shifts checked. Raw fields not included.')

if __name__=='__main__':
    print(json.dumps(sample(),indent=2))
