"""Limit on all scalar old-h corrections at the independent six-box source cap."""
from fractions import Fraction as F
from hashlib import sha256
import json
from math import sqrt

import numpy as np

from check import HERE, N, PAD, M_MAX, Q_MAX, WAVE, interval, tail


def extremal(x): return max(abs(x["lo"]),abs(x["hi"]))


def previous():
    file=HERE/"six-time.npz"
    assert sha256(file.read_bytes()).hexdigest()=="c346b38f8e3328976cd33b10099c7340e4adb22fed741bd52251d226ee71f25f"
    with np.load(file,allow_pickle=False) as upstream:
        raw=upstream["blocks"]
        ids=upstream["ids"]
    assert raw.shape==(32,16,48,30)
    m=raw[...,:15].reshape(32,16,48,5,3)
    reader=raw[...,15:27].reshape(32,16,48,2,2,3)
    wall=raw[...,27:]
    left=np.roll(m,1,axis=2)[:,:,:,::-1,:]
    right=m
    left_wave=np.einsum("j,cfbjn->cfbn",WAVE,left[:,:,:,:3,:])
    right_wave=np.einsum("j,cfbjn->cfbn",WAVE,right[:,:,:,:3,:])
    a=interval((left_wave*right_wave).mean(axis=(2,3)),.0125,PAD*sum(abs(WAVE))**2,True)
    a["vacuum_hi"]=a["hi"]*(1+tail(N))
    l=WAVE[0]*wall+WAVE[1]*left[:,:,:,0,:]+WAVE[2]*left[:,:,:,1,:]
    r=WAVE[0]*wall+WAVE[1]*right[:,:,:,0,:]+WAVE[2]*right[:,:,:,1,:]
    products=.5*(l[:,:,:,None,:]*reader[:,:,:,0]+r[:,:,:,None,:]*np.roll(reader,1,axis=2)[:,:,:,1])
    h,q=np.moveaxis(products.mean(axis=(2,4)),-1,0)
    pad=sum(abs(x)*(PAD+Q_MAX*M_MAX*(tail(N-k)+tail(N))) for k,x in enumerate(WAVE,1))
    hband=interval(h,.005,pad)
    dband=interval(q-h/16,.005,pad*(1+1/16))
    assert 4.05034e-7<a["vacuum_hi"]<4.05035e-7
    assert 3.86448e-6<dband["hi"]<3.86451e-6 and 4.61591e-6<hband["hi"]<4.61594e-6
    return a,hband,dband,ids


def analyze():
    a,hband,dband,old=previous()
    with np.load(HERE/"confirmation.npz",allow_pickle=False) as holdout:
        spatial=holdout["spatial"].mean(axis=2)
        ids=holdout["ids"]
    with np.load(HERE/"frames.npz",allow_pickle=False) as pilot:
        first=pilot["frames"][...,:2]
    all_ids=np.concatenate([x.reshape(-1,2).astype("<u4") for x in (old,ids,first)])
    assert len(np.unique(all_ids,axis=0))==1184
    pad=PAD+2*Q_MAX**2*tail(N)
    b_lo=-interval(-spatial[...,0],.004,pad,True)["hi"]
    g_lo=-interval(-spatial[...,2],.004,pad,True)["hi"]
    kband=interval(spatial[...,3],.004,pad)
    kmax=extremal(kband)
    schur=b_lo-kmax**2/g_lo
    assert g_lo>0 and schur>0
    hmax,dmax=extremal(hband),extremal(dband)
    qmax=dmax+hmax/16
    payable=hmax**2/g_lo+(qmax+kmax*hmax/g_lo)**2/schur
    bhigh=interval(spatial[...,0],.005,pad,True)["hi"]
    fee=sqrt(a["vacuum_hi"])*(sqrt(bhigh)+4*Q_MAX*sqrt(tail(192)))
    # The second inequality for the wall error can sharpen the negligible time fee.
    bcost=sqrt(a["vacuum_hi"]*bhigh)
    tighter=bcost+min(4*Q_MAX*sqrt(a["vacuum_hi"]*tail(192)),
                       16*Q_MAX*M_MAX*sum(abs(WAVE))*tail(192))
    assert F(".015")+F(".0125")+2*F(".005")+3*F(".004")==F(".0495")
    return dict(source_A=a["vacuum_hi"],source_risk=.0125,h_interval=[hband["lo"],hband["hi"]],
                d_interval=[dband["lo"],dband["hi"]],h_abs_max=hmax,q_abs_max=qmax,
                B0_lower=b_lo,G_lower=g_lo,K_interval=[kband["lo"],kband["hi"]],
                schur_lower=schur,max_payable_A_all_real_alpha=payable,
                given_cap_over_max_payable=a["vacuum_hi"]/payable,all_alpha_risk=.0495,
                uncorrected_B_upper=bhigh,uncorrected_required_contact=fee,
                uncorrected_required_contact_tighter_time=tighter,
                zero_alpha_max_A_at_observed_cost=(qmax/(sqrt(bhigh)+4*Q_MAX*sqrt(tail(192))))**2,
                zero_alpha_B_required_at_given_A=qmax**2/a["vacuum_hi"],
                signed_net_given_historical_contact=[dband["lo"]+hband["lo"]/16-tighter,
                                                      dband["hi"]+hband["hi"]/16+tighter],
                zero_alpha_cross_event_risk=.0425,
                all_alpha_historical_and_new_primary_risk=.0845)


if __name__=="__main__":
    import argparse
    from check import compare
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true")
    args=parser.parse_args()
    result=analyze()
    if args.record:
        with (HERE/"old-span-report.json").open("x") as out: json.dump(result,out,indent=2)
    else: compare(result,json.loads((HERE/"old-span-report.json").read_text()))
    print(json.dumps(result,indent=2))
