"""Same-frame linear rows of the two independent winding cohorts, with all cross-covariances."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from bounds import INPUTS, Y, sqrt_up

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "measure44"
HASHES = ["7a676e92b20e4db7967d22f325eb634fd996e51818dc93f3d7388c1d3efa349b",
          "e316bacf65640630d1d5bfa15f47dcf43dc4d95f68772fda79fc7b336ae6af19"]
C = (F(1,256), F(-11,64), F(1))


def heat(length):
    return F(".420")**(length//8) * F(".898")**(length%8)


def interval(values, tail, pad=0):
    means = values.mean(axis=1)
    mean, se = means.mean(), means.std(ddof=1)/np.sqrt(len(means))
    half = student.ppf(1-tail/2, len(means)-1)*se+float(pad)
    return [float(mean-half),float(mean+half)], float(se)


def near_polynomial(ell):
    # p(x)=1-2x(1-q(x))/(1+x) with q(-1)=1.
    u = F(13,20)**ell
    if ell == 1:
        normal = 2*(-1-2/u)**2-1
        q1, q2 = -8/u/normal, 8/u**2/normal
        # (1-q)/(1+x) = (-q1+q2)-q2*x
        coeff = [F(1),2*(q1-q2),2*q2]
    else:
        assert ell == 2
        normal = -1-2/u
        coeff = [F(1),4/u/normal]
    for x in (F(0), u/2, u, F(1,7)):
        z = 2*x/u-1
        q = (2*z*z-1 if ell==1 else z)/normal
        p = sum(a*x**i for i,a in enumerate(coeff))
        assert (1+x)*(p-1) == -2*x*(1-q)
    return coeff, 2/abs(normal)


def lag_row(ell):
    coeff, err = near_polynomial(ell)
    row = [F(0)]*8
    for i, a in enumerate(coeff):
        for j, c in enumerate(C):
            row[2*ell*i+j] += a*c
    return row,err


def signed(frames, row):
    weights=np.array([float(x) for x in row])
    pad=sum(abs(x)*(192*(heat(288-j)+heat(288))+F("1.5e-9")) for j,x in enumerate(row,1))
    values=frames[:,:,:8] @ weights
    ci,se=interval(values,.004,pad)
    covariance=np.cov(frames[:,:,:8].mean(1).T)/len(frames)
    assert np.isclose(se**2,weights@covariance@weights,atol=1e-24,rtol=2e-11)
    return ci,se


def run():
    seen=set()
    rows=[]
    base=[*C,*([F(0)]*5)]
    for idx,(prefix,name) in enumerate((("","original_with_cost"),("confirm-","second_cohort"))):
        with np.load(DATA/(prefix+"frames.npz"),allow_pickle=False) as archive:
            frames=archive["frames"]
        assert frames.shape == (32, (32,96)[idx],100)
        assert sha256(frames.tobytes()).hexdigest() == HASHES[idx]
        primitive=frames[:,:,64:96].reshape(*frames.shape[:2],4,8)
        np.testing.assert_allclose(primitive[:,:,0]-primitive[:,:,1]/2,frames[:,:,:8],rtol=0,atol=7e-16)
        tags=(frames[:,:,62].astype("uint64") << np.uint64(32))|frames[:,:,63].astype("uint64")
        ids=set(map(int,tags.ravel()))
        assert len(ids)==tags.size and ids.isdisjoint(seen)
        seen.update(ids)
        costs=np.array([float(C[i]*C[j]*(1 if i==j else 2)) for i in range(3) for j in range(i,3)])
        np.testing.assert_allclose(frames[:,:,50:56]@costs,frames[:,:,56],rtol=0,atol=2e-17)
        base_pad=sum(abs(c)*(192*(heat(288-j)+heat(288))+F("1.5e-9")) for j,c in enumerate(base,1))
        raw,_=interval(frames[:,:,:8]@np.array(list(map(float,base))),.001,base_pad)
        source,_=interval(frames[:,:,56],.001,1e-9*np.abs(costs).sum())
        squared,_=interval(frames[:,:,59],.001,F("2.25e-9")+144*(heat(286)+heat(288)))
        r,A,W=INPUTS[name]
        assert raw[0]>r and (1+float(heat(288)))*source[1]<A and squared[1]<W
        items=[]
        for ell in (1,2):
            row, relative_err=lag_row(ell)
            ci,se=signed(frames,row)
            err=relative_err*Y**(2*ell-1)*sqrt_up(A*W)
            items.append(dict(ell=ell,lag_weights=[str(x) for x in row],chain_se=se,
                              polynomial_interval=ci,analytic_error=float(err),
                              additive_remainder_interval=[ci[0]-float(err),ci[1]+float(err)]))
        rows.append(dict(cohort=name,frames=tags.size,raw=raw,source_upper=(1+float(heat(288)))*source[1],
                         propagated_trial_squared=squared,additive_rows=items))
    return dict(distinct_frames=len(seen),cohorts=rows)
