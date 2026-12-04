"""Frozen contrasts and the complete four-reader, three-source box check."""
from pathlib import Path
import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
CSTAR=np.array([1/256,-11/64,1])
PRICE=32.
SHARE=1e-6

def sym(rows,start,d):
    m=np.empty(rows.shape[:-1]+(d,d))
    for j,(a,b) in enumerate(zip(*np.triu_indices(d))):
        m[...,a,b]=m[...,b,a]=rows[...,start+j]
    return m

def mean_error(x):
    return (x.mean(axis=0),x.std(axis=0,ddof=1)/np.sqrt(len(x)))

def pair(x):
    return [np.asarray(v).tolist() for v in mean_error(x)]

def matrix_gate(R,W,H,D):
    scale=np.sqrt(np.diag(W[:16].mean(axis=0)))
    cost=(W[:16]+PRICE*H[:16]).mean(axis=0)/np.outer(scale,scale)
    eig,vec=np.linalg.eigh(cost)
    coeff=vec@((vec.T@(R[:16].mean(axis=0)/scale[:,None]))/np.maximum(eig,.10)[:,None])/scale[:,None]
    cross=coeff.T@R[16:]
    event=(1+PRICE)*(cross+cross.swapaxes(-1,-2)-coeff.T@(W[16:]+PRICE*H[16:])@coeff)-(1+PRICE*SHARE)*D[16:]
    m,se=mean_error(event)
    crit=t.ppf(1-.05/(2*6*2),15)
    mag=np.abs(coeff).sum(axis=0)
    pad=1e-9*((1+PRICE)*(mag[:,None]+mag[None,:]+(1+PRICE)*np.outer(mag,mag))+1+PRICE*SHARE)
    error=crit*se+pad
    return dict(train_coeff=coeff.tolist(),mean=m.tolist(),chain_se=se.tolist(),critical=crit,
                lower=float(np.linalg.eigvalsh(m)[0]-np.linalg.norm(error,2)),
                point_min=float(np.linalg.eigvalsh(m)[0]),
                blind_score=pair(CSTAR@event@CSTAR))

def run(filename=None):
    with np.load(filename or HERE/'frames.npz',allow_pickle=False) as z:
        frames=z['frames'];anchors=z['anchors']
    assert frames.shape==(2,32,24,53) and anchors.shape==(2,2,53)
    ids=frames[...,50:52].reshape(-1,2)
    assert len(np.unique(ids,axis=0))==1536 and np.isfinite(frames).all()
    with np.load(HERE.parent/'physical39-measure'/'frames.npz') as old:
        archive=old['frames']
        np.testing.assert_array_equal(anchors[...,50:52],archive[:,0,:2,58:60])
        previous=archive[...,58:60].reshape(-1,2)
        assert len(set(map(tuple,previous)).intersection(map(tuple,ids)))==0
    out={}
    for i,side in enumerate((4,6)):
        rows=frames[i].mean(axis=1)
        R=rows[:,:12].reshape(32,4,3)
        RB=rows[:,38:50].reshape(32,4,3)
        W,H,D=(sym(rows,k,d) for k,d in ((12,4),(22,4),(32,3)))
        assert np.abs(D[:,0,2]-D[:,1,1]).max()<2e-13
        resp=R@CSTAR
        raw=RB@CSTAR
        m,se=mean_error(resp[:,2])
        crit=t.ppf(.9875,31)
        pad=1e-9*np.abs(CSTAR).sum()
        interval=[m-crit*se-pad,m+crit*se+pad]
        original_mean,original_se=mean_error(raw[:,2])
        out[str(side)]=dict(primary=dict(mean=m,se=se,interval=interval,critical=crit,pad=pad,
                        raw_mean=original_mean,raw_se=original_se,raw_to_integrated_se=original_se/se,
                        same_frame_difference=pair(raw[:,2]-resp[:,2])),
                response_by_trial=pair(resp),all_signed_rows=pair(R),raw_signed_rows=pair(RB),
                bare_cost=pair(W),old_upper=pair(H),denominator=pair(D),
                full_wave=pair(CSTAR@D@CSTAR),
                starting_groups={f'{part}-{kind}':pair(resp[cs,2]) for part,lo in (('train',0),('hold',16))
                                 for kind,cs in (('cold',slice(lo,lo+16,2)),('hot',slice(lo+1,lo+16,2)))},
                full_three=matrix_gate(R,W,H,D))
    return out

if __name__=='__main__':
    import json
    print(json.dumps(run(),indent=2))
