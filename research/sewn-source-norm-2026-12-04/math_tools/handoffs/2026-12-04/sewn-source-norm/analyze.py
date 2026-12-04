"""Frozen one-sided same-source analysis and the two distinct oriented-plane costs."""
import argparse
from hashlib import sha256
import json
from math import sqrt

import numpy as np
from scipy.stats import t

from sample import HERE, SPLITS, design

C = np.array([1.,-44.,256.])/256
CENTRAL = [(s//2, s-s//2) for s in range(2,7)]
CONTRASTS = [pair for pair in SPLITS if pair not in CENTRAL]


def load_rows(cohort):
    cfg=design()[cohort]
    with np.load(HERE/(cohort+".npz"),allow_pickle=False) as z:
        rows, ids = z["values"], z["ids"]
    assert rows.shape == (cfg["chains"],cfg["frames"],len(SPLITS))
    assert ids.shape == (*rows.shape[:2],2) and ids.dtype == np.uint32
    assert np.isfinite(rows).all()
    return rows, ids


def linear_rows(rows):
    y=sum(C[i-1]*C[j-1]*rows[...,SPLITS.index(tuple(sorted((i,j))))]
          for i in range(1,4) for j in range(1,4))
    z=np.stack([rows[...,SPLITS.index(pair)] - rows[...,SPLITS.index(CENTRAL[sum(pair)-2])]
                for pair in CONTRASTS],axis=-1)
    return y,z


def coefficients():
    rows,_=load_rows("pilot")
    y,z=linear_rows(rows)
    y=y.reshape(-1,8).mean(axis=1)
    z=z.reshape(-1,8,len(CONTRASTS)).mean(axis=1)
    y-=y.mean()
    z-=z.mean(axis=0)
    sd=z.std(axis=0,ddof=1)
    active=sd>0
    b=np.zeros(len(CONTRASTS))
    if np.any(active):
        standardized=z[:,active]/sd[active]
        matrix=standardized.T@standardized/(len(y)-1) + np.eye(active.sum())/4
        rhs=standardized.T@y/(len(y)-1)
        b[active]=-np.linalg.solve(matrix,rhs)/sd[active]
    costs=np.abs(b)@sd
    if costs>3*y.std(ddof=1):
        b*=3*y.std(ddof=1)/costs
    return dict(splits=CONTRASTS,denominator=2**18,
                numerators=np.rint(b*2**18).astype(int).tolist(),
                pilot_sha256=sha256((HERE/"pilot.npz").read_bytes()).hexdigest())


def descriptive(chain_means):
    return {"mean":float(np.mean(chain_means)),
            "se":float(np.std(chain_means,ddof=1)/np.sqrt(len(chain_means)))}


def bound(cohort, b, report_working=False):
    rows,ids=load_rows(cohort)
    y, z = linear_rows(rows)
    selected=(y+z@b).mean(axis=1)
    baseline=y.mean(axis=1)
    stat=descriptive(selected)
    info=dict(stat,raw=descriptive(baseline),cold=descriptive(selected[::2]),
              hot=descriptive(selected[1::2]),raw_to_adjusted_se=descriptive(baseline)["se"]/stat["se"],
              controls=[descriptive(col) for col in z.mean(axis=1).T],
              field_fingerprints=int(len(np.unique(ids.reshape(-1,2),axis=0))))
    if report_working:
        critical=float(t.ppf(.985,len(selected)-1))
        pad=2e-9*(1+np.abs(C).sum()**2+2*np.abs(b).sum())
        cap=float((1+.420**36)*(stat["mean"]+critical*stat["se"]+pad))
        info.update(critical=critical,numerical_pad=float(pad),vacuum_upper=cap,
                    singleton_risk=.015,purity_risk=.015)
    return info


def joint_results(upper, prior):
    result={}
    for label, source in prior["layouts"].items():
        residual=source["two_leg_D_square"]["upper"]
        old=source["signed_old_H_contribution_upper"]
        target=prior["target"]
        out=dict(residual_upper=residual, signed_h_contribution=old,
                 required_source_upper=(target-old)**2/residual,
                 source_upper_ratio=upper/((target-old)**2/residual),
                 union_risk_per_layout=.015+.015+.005+.004)
        if upper>0:
            cost=old+sqrt(residual*upper)
            out.update(signed_old_upper=cost,passes=bool(cost<=target),
                       required_residual_upper=(target-old)**2/upper,
                       surplus_vs_target=cost-target)
        result[label]=out
    return result


def study():
    frozen=json.loads((HERE/"coefficients.json").read_text())
    assert json.loads(json.dumps(coefficients()))==frozen
    b=np.array(frozen["numerators"])/frozen["denominator"]
    raw_prior=(HERE.parent/"signed47"/"report.json").read_bytes()
    prior=json.loads(raw_prior)
    ids=[load_rows(cohort)[1].reshape(-1,2) for cohort in ("pilot","confirmation")]
    with np.load(HERE.parent/"signed47"/"source-inputs.npz",allow_pickle=False) as prev:
        ids += [prev[name][...,:2].astype(np.uint32).reshape(-1,2) for name in prev.files]
    with np.load(HERE.parent/"signed47"/"frames.npz",allow_pickle=False) as prev:
        ids.append(prev["ids"].reshape(-1,2))
    merged=np.concatenate(ids)
    assert len(np.unique(merged,axis=0))==len(merged), "duplicate parent-field fingerprint"
    pilot=bound("pilot",b)
    conf=bound("confirmation",b,True)
    return dict(prior_sha256=sha256(raw_prior).hexdigest(),parent_ids_checked=len(merged),
                pilot=pilot,confirmation=conf,comparison=joint_results(conf["vacuum_upper"],prior))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fit",action="store_true")
    cli.add_argument("--write",action="store_true")
    args=cli.parse_args()
    result=coefficients() if args.fit else study()
    data=json.dumps(result,indent=2,allow_nan=False)+"\n"
    if args.write:
        path=HERE/("coefficients.json" if args.fit else "report.json")
        with path.open("x") as stream:
            stream.write(data)
    print(data,end="")
