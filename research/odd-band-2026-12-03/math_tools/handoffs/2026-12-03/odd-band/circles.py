"""Both arms and the periodic inverse on sixteen previously published fields."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
from slab import forward, inverse, lag, cost_weights

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'parabolic-slab'))
from fields import mag, obs, SHAPE, AXIS, root, star, flip


def properties(x):
    """Change one whole exterior. Hold both end slices and the proper time edges."""
    o=obs(x)
    for i,space,times in [(1,[4,5],[3,4,5]),(-1,[1,2],[0,1,2])]:
        y=x.copy()
        y[space,...,1:,:]*=star
        y[times,...,0,:]*=star
        np.testing.assert_array_equal(o[i],obs(y)[i])
    return o


def diagnostic(x):
    z=AXIS[3]
    shift=lambda x,k:np.roll(x,k,axis=z)
    o=properties(x)
    left,right=np.roll(o,1,axis=0),np.roll(o,-1,axis=0)
    old=mag(x)
    ref=flip(x,3)
    ref[...,3,:]=np.roll(ref[...,3,:],-1,axis=z)*star
    np.testing.assert_allclose(mag(ref),-flip(old,3),rtol=0,atol=4e-13)
    output=[]
    for R in (2,4,6):
        def trial(g):
            return sum(shift(g,k) for k in range(1-R//2,R//2))/(R-1)
        g=trial(old)
        copy=x.copy()
        copy[...,0,:]*=star
        for k in range(-5,7):
            if abs(k)>R//2:
                copy[:,k,...,1:,:]*=star
            if k==R//2:
                copy[:,k,...,3,:]*=star
        np.testing.assert_array_equal(trial(mag(copy))[:,0],g[:,0])
        # Forward filter, and the exact inverse adjoint with the whole wrap.
        D=forward()
        K=inverse(12//R)
        apply=lambda f,a,l:sum(float(c)*shift(f,i*l) for i,c in enumerate(a))
        cost=apply(g,K,-R)
        L,T=apply(left,D,R),apply(right,D,R)
        mean=np.mean
        H=mean(left*right)
        bl,br=mean(g*left),mean(g*right)
        G=mean(g*g)
        B=mean(cost*cost)
        energy=mean(L*T)
        sym=lambda i:mean(left*(shift(right,i)+shift(right,-i)))/2
        assert abs(sum(float(c)*sym(k*R) for k,c in enumerate(lag(D)))-energy)<2e-13
        assert abs(sum(float(c)*mean(g*shift(g,k)) for k,c in cost_weights(R,12).items())-B)<2e-13
        assert abs(mean(L*cost)-bl)+abs(mean(T*cost)-br)<2e-13
        output.append([H,bl,br,G,B,energy])
    return np.array(output)


def run():
    hand=json.loads((here.parent/'parabolic-slab'/'fields.json').read_text())
    digest=hashlib.sha256()
    by_chain=[]
    for i in range(8):
        rows=[]
        for draw in (16,48):
            data=(root/'mixed_paired_cover_probe_data'/f'chain{i}_draw{draw}.f32').read_bytes()
            digest.update(data)
            x=np.frombuffer(data,dtype='<f4').reshape(SHAPE).astype(float)
            x/=np.linalg.norm(x,axis=-1,keepdims=True)
            rows.append(diagnostic(x))
        by_chain.append(np.mean(rows,axis=0))
    assert digest.hexdigest()==hand['sha256']
    a=np.array(by_chain)
    u=np.array(hand['chains'])
    np.testing.assert_allclose(np.column_stack([a[:,0,0],a[:,0,1:3].mean(axis=1),a[:,0,3]]),
                               u[:,[0,3,4]],atol=5.2e-13,rtol=0)
    rows=[]
    for k,R in enumerate((2,4,6)):
        x=a[:,k]
        # Retrospective split only. Fit one coefficient with the exact cyclic cost.
        b=x[:,1:3].mean(axis=1)
        lam=F(round(4096*b[:4].mean()/x[:4,4].mean()),4096)
        score=2*float(lam)*b-float(lam)**2*x[:,4]
        joint=np.column_stack([x,score,score-.380494*x[:,0],x[:,5]-score])
        old=2*float(F(89,4096))*b-float(F(89,4096))**2*x[:,3]
        if k==0:
            assert abs(old[4:].mean()-.000190613)<1e-9
        rows.append(dict(R=R,M=12//R,lambda_fit=str(lam),
                         last4_mean=joint[4:].mean(axis=0).round(12).tolist(),
                         last4_se=(joint[4:].std(axis=0,ddof=1)/2).round(12).tolist(),
                         chains=joint.round(12).tolist()))
    return dict(sha256=digest.hexdigest(),fields=16,description="retrospective, no normalization",
                columns=['H','left','right','G','inverse_cost','filtered','score','score-.380494H',
                         'filtered-score'],rows=rows)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
