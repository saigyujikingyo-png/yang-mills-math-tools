"""Independent uncorrected far-pair holdout with all admissible three-slab placements."""
from hashlib import sha256
from fractions import Fraction as F
import json
from math import sqrt

import numpy as np

from check import HERE, N, PAD, M_MAX, Q_MAX, ONE, WAVE, interval, tail, distance


def time_moments(walls, inside):
    q=inside[...,1]
    m=inside[...,0]
    qleft=np.roll(q[:,:,:,1,:],1,axis=2)
    cq=[(.5*(q[:,:,:,0,:]+qleft)*walls).mean(axis=(2,3))]
    def placed(a,b,directions):
        values=[]
        for start in (1,2):
            for delta in directions:
                blocks,residue=divmod(start+delta,3)
                if blocks and residue:
                    other=np.roll(b[:,:,:,residue-1,:],-blocks,axis=2)
                    values.append((a[:,:,:,start-1,:]*other).mean(axis=(2,3)))
        return np.stack(values).mean(axis=0),len(values)
    counts=[]
    for j in (2,3):
        val,count=placed(q,m,(-j,j))
        cq.append(val)
        counts.append(count)
    cm=[]
    for k in range(2,7):
        val,count=placed(m,m,(k,))
        cm.append(val)
        counts.append(count)
    assert counts==[2,4,1,2,1,1,2]
    cq,cm=np.stack(cq,axis=-1),np.stack(cm,axis=-1)
    # Independent direct enumeration of every oriented time coordinate for a real chain.
    for ch,fr in ((0,0),(-1,-1)):
        z=np.empty((N,3,3))
        z[::3]=np.nan
        z[::3,:,0]=walls[ch,fr]
        z[1::3]=inside[ch,fr,:,0,:,:]
        z[2::3]=inside[ch,fr,:,1,:,:]
        for lag in range(1,7):
            if lag<=3:
                terms=[z[i,:,1]*z[(i+d)%N,:,0] for i in range(N) if i%3
                       for d in (-lag,lag) if ((lag==1 and (i+d)%3==0) or
                       (lag>1 and (i+d)%3 and i//3 != ((i+d)%N)//3))]
                np.testing.assert_allclose(np.mean(terms),cq[ch,fr,lag-1],atol=2e-16,rtol=0)
            if lag>=2:
                terms=[z[i,:,0]*z[(i+lag)%N,:,0] for i in range(N) if i%3 and (i+lag)%3
                       and i//3!=((i+lag)%N)//3]
                np.testing.assert_allclose(np.mean(terms),cm[ch,fr,lag-2],atol=2e-16,rtol=0)
    return cq,cm


def assemble(q, m, space):
    spatial_pad=PAD+2*Q_MAX**2*tail(N)
    j=interval(space[...,0],.005,spatial_pad,True)
    h=interval(space[...,1],.004,spatial_pad,True)
    assert j["hi"]>0 and h["hi"]>0
    suffix=4*Q_MAX*sqrt(tail(192))
    sources={}
    for name,wave,a,c in (("PM",ONE,.004,.006),("f",WAVE,.007,.009)):
        omega=np.convolve(wave,wave)
        row=interval(m@omega,a,PAD*abs(wave).sum()**2,True)
        area=(1+tail(N))*row["hi"]
        eps=sum(abs(x)*(PAD+M_MAX*Q_MAX*(tail(N-k)+tail(N))) for k,x in enumerate(wave,1))
        contact=interval(q@wave,c,eps)
        cap=(distance(contact)/(sqrt(j["hi"])+suffix))**2
        net=dict(affordable_A_with_ends=cap,old_sqrt_cost=sqrt(j["hi"]),endpoint_sqrt_cost=suffix)
        if area>0:
            old=sqrt(area*j["hi"])
            fee=old+sqrt(area)*suffix
            delta=max(0.,distance(contact)-fee)
            net.update(required_contact=fee,old_interval=[contact["lo"]-old,contact["hi"]+old],
                       with_ends=[contact["lo"]-fee,contact["hi"]+fee],net_abs_lower=delta,
                       fraction_lower=delta**2/(area*h["hi"]))
        else:
            net.update(status="nonpositive norm upper; no gate")
        sources[name]=dict(signed_contact=contact,thermal_square=row,vacuum_norm_upper=area,net=net)
    return dict(sources=sources,reflection=j,raw_reader_squared=h)


def analyze():
    assert sha256((HERE/"confirmation.json").read_bytes()).hexdigest()=="8ac1be85fef48b8bb383d97a1f9ddb0be16d5cfcc52714a81dafc1ae88975b3c"
    with np.load(HERE/"confirmation.npz",allow_pickle=False) as src:
        ids,space,walls,inside=[src[k] for k in ("ids","spatial","walls","interior")]
    assert ids.shape==(24,20,2) and space.shape==(24,20,N,5)
    assert walls.shape==(24,20,96,3) and inside.shape==(24,20,96,2,3,3)
    assert all(np.isfinite(x).all() for x in (space,walls,inside))
    with np.load(HERE/"frames.npz",allow_pickle=False) as pilot:
        old_ids=pilot["frames"][...,:2].astype("<u4").reshape(-1,2)
    assert len(np.unique(np.concatenate([old_ids,ids.reshape(-1,2)]),axis=0))==672
    q,m=time_moments(walls,inside)
    spatial=space.mean(axis=2)
    report=assemble(q,m,spatial)
    leave=[]
    for ch in range(24):
        mask=np.arange(24)!=ch
        leave.append(assemble(q[mask],m[mask],spatial[mask]))
    omega=np.convolve(WAVE,WAVE)
    contributions=m.mean(axis=1)*omega
    report.update(unique_parents=480,independent_parent_total=672,combined_risk=.05,
                  lag_weights=omega.tolist(),response_placements=[2,2,4],norm_placements=[1,2,1,1,2],
                  primitive_contact_means=q.mean(axis=(0,1)).tolist(),
                  primitive_norm_means=m.mean(axis=(0,1)).tolist(),
                  signed_lag_contributions=contributions.mean(axis=0).tolist(),
                  covariance_of_five_contributions=(np.cov(contributions.T)/24).tolist(),
                  contact_covariance_of_mean=(np.cov(q.mean(axis=1).T)/24).tolist(),
                  diagnostics={
                      "raw_reflection_mean":float(spatial[...,4].mean()),
                      "raw_reflection_se":float(spatial[...,4].mean(axis=1).std(ddof=1)/sqrt(24)),
                      "old_h_square_mean":float(spatial[...,2].mean()),
                      "old_h_q_mean":float(spatial[...,3].mean()),
                      "norm_cross_PM_f":float((m[...,:3]@WAVE).mean()),
                      "delete_one_source_fraction_ranges":{name:[min(v),max(v)] for name in ("PM","f")
                            for v in [[x["sources"][name]["net"].get("fraction_lower",0.) for x in leave]]}
                  },arrays_sha256={name:sha256(x.tobytes()).hexdigest() for name,x in
                    (("ids",ids),("spatial",space),("walls",walls),("interior",inside))})
    assert F(".015")+F(".005")+F(".004")+F(".004")+F(".007")+F(".006")+F(".009")==F(".050")
    return report


if __name__=="__main__":
    import argparse
    from check import compare
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true")
    args=parser.parse_args()
    result=analyze()
    if args.record:
        with (HERE/"holdout.json").open("x") as out: json.dump(result,out,indent=2,allow_nan=False)
    else:compare(result,json.loads((HERE/"holdout.json").read_text()))
    print("old reflection upper", result["reflection"]["hi"],"Q2 upper", result["raw_reader_squared"]["hi"])
    for k,v in result["sources"].items(): print(k, v["vacuum_norm_upper"],v["net"])
