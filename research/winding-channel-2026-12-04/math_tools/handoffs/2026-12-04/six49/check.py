"""Offline readback of coupled-winding observations and corrected two-time contacts."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import ceil, factorial, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
L, N, CHAINS, FRAMES, BLOCKS = 6, 288, 16, 12, 96
WAVE = np.array([1., -44., 256.])/256
ONE = np.array([1., 0., 0.])
ALPHA = 1/16
M_MAX, Q_MAX = 2*sqrt(216), 12
PAD = 2e-9


def tail(j):
    return .256**(j//6)*.797**(j%6)


def interval(series, risk, pad, upper=False):
    chain = series.mean(axis=1)
    mean = float(chain.mean())
    se = float(np.std(chain, ddof=1)/sqrt(len(chain)))
    critical = ceil(1e10*t.ppf(1-risk/(1 if upper else 2), len(chain)-1))/1e10
    hi = float(np.nextafter(mean+critical*se+pad, np.inf))
    lo = None if upper else float(np.nextafter(mean-critical*se-pad, -np.inf))
    return dict(mean=mean, se=se, lo=lo, hi=hi, risk=risk, pad=pad,
                cold=float(chain[::2].mean()), hot=float(chain[1::2].mean()),
                early=float(series[:, :series.shape[1]//2].mean()), late=float(series[:, series.shape[1]//2:].mean()),
                chain_means=chain.tolist())


def split(frames):
    rawlen = N*3*L*3
    head = 2+rawlen
    body = head+BLOCKS*3
    assert frames.shape == (CHAINS, FRAMES, body+BLOCKS*2*3*3)
    assert np.isfinite(frames).all()
    ids = frames[..., :2]
    assert (ids == ids.astype("<u4")).all() and len(np.unique(ids.reshape(-1, 2), axis=0)) == CHAINS*FRAMES
    plane = frames[..., 2:head].reshape(CHAINS, FRAMES, N, 3, L, 3)
    wall = frames[..., head:body].reshape(CHAINS, FRAMES, BLOCKS, 3)
    inside = frames[..., body:].reshape(CHAINS, FRAMES, BLOCKS, 2, 3, 3)
    assert abs(plane).max() <= Q_MAX and abs(wall).max() <= M_MAX
    return plane, wall, inside


def primitives(plane, wall, inside):
    # The mirror depth-one read at the left of wall b is depth two of slab b-1.
    left = np.roll(inside, 1, axis=2)[:, :, :, ::-1]
    right = inside
    contacts = []
    for w in (1, 2):
        moments = []
        for j in range(3):
            m_l = wall if j == 0 else left[:, :, :, j-1, :, 0]
            m_r = wall if j == 0 else right[:, :, :, j-1, :, 0]
            v = (right[:, :, :, 0, :, w]*m_l + left[:, :, :, 0, :, w]*m_r)/2
            moments.append(v.mean(axis=(2, 3)))
        contacts.append(np.stack(moments, axis=-1))
    a_l = np.concatenate((left[..., 0].swapaxes(-2, -1), np.roll(wall, 1, axis=2)[..., None]), axis=-1)
    a_r = np.concatenate((right[..., 0].swapaxes(-2, -1), np.roll(wall, -1, axis=2)[..., None]), axis=-1)
    gram = np.einsum("cfbni,cfbnj->cfij", a_l, a_r)/(BLOCKS*3)
    gram = (gram+gram.swapaxes(-1,-2))/2
    np.testing.assert_allclose(np.einsum("i,cfij,j->cf", WAVE, gram, WAVE),
                               ((a_l@WAVE)*(a_r@WAVE)).mean(axis=(2, 3)), rtol=0, atol=1e-16)
    h, qraw, q = np.moveaxis(plane, -1, 0)
    def shift(x, k): return np.roll(x, -k, axis=-1)
    def avg(x): return x.mean(axis=(2, 3, 4))
    qplus, qminus, hplus, hminus = shift(q, 1), shift(q, -2), shift(h, 1), shift(h, -1)
    bq = avg((qplus-ALPHA*h)*(qminus-ALPHA*h))
    bh = avg((hplus-ALPHA*h)*(hminus-ALPHA*h))
    spatial = dict(q_mirror=avg(qplus*qminus), h_q=avg(h*(qplus+qminus)/2), h2=avg(h*h),
                   q2_raw=avg(qraw*qraw), raw_q_mirror=avg(shift(qraw,1)*shift(qraw,-2)),
                   raw_h_q=avg(h*(shift(qraw,1)+shift(qraw,-2))/2))
    np.testing.assert_allclose(bq, spatial["q_mirror"]-2*ALPHA*spatial["h_q"]+ALPHA**2*spatial["h2"],
                               atol=5e-16, rtol=0)
    return *contacts, gram, bq, bh, spatial


def contact_band(q, h, c, qcoef, hcoef, risk):
    scale = abs(qcoef)+abs(hcoef)
    eps = sum(abs(coef)*(PAD+M_MAX*Q_MAX*(tail(N-j)+tail(N))) for j,coef in enumerate(c, 1))*scale
    return interval((qcoef*q+hcoef*h)@c, risk, eps)


def distance(r):
    return max(0., r["lo"], -r["hi"])


def budget(c, b):
    coef = sqrt(b["hi"]) if b["hi"]>0 else None
    loss = 4*Q_MAX*sqrt(tail(192))
    if coef is None: return dict(status="invalid nonpositive cost upper")
    d = distance(c)
    return dict(distance=d, old_coefficient=coef, endpoint_coefficient=loss,
                affordable_A_old_only=(d/coef)**2, affordable_A_with_ends=(d/(coef+loss))**2)


def calculate():
    with np.load(HERE/"frames.npz", allow_pickle=False) as src: frames = src["frames"]
    fp = sha256(frames.tobytes()).hexdigest()
    assert fp == "ec85cedd68e17af26cfbd235daf527c5927979f3ce3319c961857eb3babe01b5"
    assert sha256((HERE/"design.json").read_bytes()).hexdigest() == "dd4bb284c729bd2e4977683036a1514e491c06f11a1ac9dfd1e9b07087f9d613"
    q,h,gram,bq,bh,spatial = primitives(*split(frames))
    c = contact_band(q, h, WAVE, 1, -ALPHA, .025)
    spat_pad = (1+ALPHA)**2*(PAD+2*Q_MAX**2*tail(N))
    b = interval(bq, .01, spat_pad, True)
    second = {label: contact_band(q,h,vec,cq,ch,.025/5)
              for label,vec,cq,ch in (("PM_Q",ONE,1,0),("PM_h",ONE,0,1),("f_Q",WAVE,1,0),
                                      ("f_h",WAVE,0,1),("f_Q-h/2",WAVE,1,-.5))}
    signed, norms = {}, {}
    costs = {"Q":interval(bq,.003,spat_pad,True), "h":interval(bh,.003,spat_pad,True)}
    for name,vec in (("PM",ONE),("f",WAVE)):
        x = np.einsum("i,cfij,j->cf", vec, gram, vec)
        norms[name] = interval(x*(1+tail(N)),.004,(1+tail(N))*PAD*np.abs(vec).sum()**2,True)
        for w,cq,ch in (("Q",1,-ALPHA),("h",0,1-ALPHA)):
            row = contact_band(q,h,vec,cq,ch,.003)
            fit = budget(row,costs[w])
            if norms[name]["hi"] > 0 and "old_coefficient" in fit:
                norm = sqrt(norms[name]["hi"])
                charge = norm*(fit["old_coefficient"]+fit["endpoint_coefficient"])
                fit.update(required_contact=charge,
                           signed_net_with_ends=[row["lo"]-charge,row["hi"]+charge],
                           signed_net_old_only=[row["lo"]-norm*fit["old_coefficient"],
                                                row["hi"]+norm*fit["old_coefficient"]])
            signed[name+"_"+w] = dict(contact=row,budget=fit)
    eps = sum(abs(x)*(PAD+M_MAX**2*(tail(N-j-1)+tail(N))) for j,x in enumerate(WAVE,1))
    off = interval(np.einsum("i,cfij,j->cf", ONE,gram,WAVE),.004,eps)
    # A columnwise zero is a necessary falsifier for any joint positive lower
    # bound derived only from these scalar old-subtracted interval boxes.
    possible = {name: all(row["budget"]["signed_net_old_only"][0] <= 0 <= row["budget"]["signed_net_old_only"][1]
                          for key,row in signed.items() if key.startswith(name+"_"))
                for name in ("PM","f")}
    first_tail = F(22)*F(23,20)**21/factorial(21)
    omitted = first_tail/(1-F(23,22)*F(23,20)/22)
    assert omitted < F(9,10**18)
    assert F(".015")+4*F(".003")+3*F(".004")+2*F(".003")==F(".045")
    return dict(frames_sha256=fp,unique_parents=CHAINS*FRAMES,
                primary=dict(contact=c, B_far=b,gate=budget(c,b),joint_risk=.05),
                secondary=second, secondary_joint_with_purity=.04,
                two_source=dict(contacts=signed,norm_upper=norms,norm_cross=off,reflection_upper=costs,
                                permits_zero_column_in_signed_boxes=possible,joint_risk=.045),
                raw_spatial_diagnostic={key:dict(mean=float(x.mean()),se=float(x.mean(axis=1).std(ddof=1)/4))
                                        for key,x in spatial.items()},
                primitive_contacts=[dict(reader=w,mean=x.mean(axis=(0,1)).tolist(),
                                         covariance_of_chain_mean=(np.cov(x.mean(axis=1).T)/CHAINS).tolist())
                                    for w,x in (("Q",q),("h",h))],
                character_tail=[str(omitted.numerator),str(omitted.denominator)])


def compare(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for key in x: compare(x[key],y[key])
    elif isinstance(x,list):
        assert len(x)==len(y)
        for a,b in zip(x,y): compare(a,b)
    elif isinstance(x,float):
        np.testing.assert_allclose(x,y,rtol=1e-11,atol=1e-18)
    else: assert x==y


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record",action="store_true")
    p.add_argument("--pilot-only",action="store_true")
    p.add_argument("--purity",action="store_true")
    args=p.parse_args()
    report=calculate()
    if args.record:
        with (HERE/"report.json").open("x") as out: json.dump(report,out,indent=2,allow_nan=False)
    else:
        compare(report,json.loads((HERE/"report.json").read_text()))
    for label,row in (("signed contact",report["primary"]["contact"]),("reflection cost",report["primary"]["B_far"])):
        print(label,{k:row[k] for k in ("mean","se","lo","hi")})
    print("primary",report["primary"]["gate"])
    for key,val in report["two_source"]["contacts"].items(): print(key,val["budget"])
    if args.purity:
        from purity import validate
        print("six-box original short circle",validate())
    if not args.pilot_only:
        from holdout import analyze
        holdout=analyze()
        if args.record:
            with (HERE/"holdout.json").open("x") as out: json.dump(holdout,out,indent=2,allow_nan=False)
        else:
            compare(holdout,json.loads((HERE/"holdout.json").read_text()))
        for k,v in holdout["sources"].items(): print("independent",k,v["net"])
        from old_span import analyze as analyze_span
        span=analyze_span()
        if args.record:
            with (HERE/"old-span-report.json").open("x") as out: json.dump(span,out,indent=2)
        else:
            compare(span,json.loads((HERE/"old-span-report.json").read_text()))
        print("all real alpha, maximum payable A",span["max_payable_A_all_real_alpha"])
