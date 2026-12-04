"""Joint whole-chain analysis of the prespecified two-time prefix test."""
from itertools import combinations_with_replacement
from pathlib import Path
from math import sqrt
import json
import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
CRIT=float(student.ppf(1-.05/28,31))
PAD=1e-9
ORDER=list(combinations_with_replacement(range(4),2))
TRIALS={"M":np.array([1.,0.]),"R_minus_17M_over_16":np.array([-17./16,1.])}


def summary(x):
    n=len(x);mu=x.mean();se=x.std(ddof=1)/sqrt(n)
    return dict(mean=float(mu),se=float(se))


def interval(x,q=CRIT,pad=PAD):
    s=summary(x);radius=q*s["se"]+pad
    return [float(np.nextafter(s["mean"]-radius,-np.inf)),
            float(np.nextafter(s["mean"]+radius,np.inf))]


def squared_endpoints(x):
    return [0. if x[0]<=0<=x[1] else min(t*t for t in x),
            max(t*t for t in x)]


def signed_gate(ci,di,wi,hi):
    c2=squared_endpoints(ci)
    # Physical intersection of the stated simultaneous intervals.
    dh=max(0.,di[1]);dl=max(0.,di[0])
    hh=max(0.,min(hi[1],wi[1]));hl=max(0.,hi[0])
    assert di[1]>=0 and hi[1]>=0 and wi[1]>0 and hl<=hh
    return [float(np.nextafter(c2[0]-dh*hh,-np.inf)),
            float(np.nextafter(c2[1]-dl*hl,np.inf))]


def fraction(ci,di,wi,hi):
    c2=squared_endpoints(ci)[0]
    if not c2 or di[1]<=0 or wi[0]<=0:return 0.
    a=min(1.,sqrt(c2/(di[1]*wi[1])))
    b=sqrt(np.clip(hi[1]/wi[0],0.,1.))
    return float(max(0.,a*sqrt(1-b*b)-b*sqrt(1-a*a))**2)


def crossed(c,d,h):
    n=len(c)
    return float((c.sum()**2-c@c-d.sum()*h.sum()+d@h)/(n*(n-1)))


def ustat(c,d,h):
    u=crossed(c,d,h);n=len(c)
    deletes=[crossed(*(np.delete(x,i) for x in (c,d,h))) for i in range(n)]
    se=sqrt((n-1)/n*np.sum((deletes-np.mean(deletes))**2))
    return dict(mean=u,delete_chain_se=se)


def squareform(x):
    mat=np.empty((len(x),2,2));mat[:,0,0]=x[:,0];mat[:,1,1]=x[:,2]
    mat[:,1,0]=mat[:,0,1]=x[:,1];return mat


def blockform(x):
    mat=np.empty((len(x),4,4))
    for p,(i,j) in enumerate(ORDER):mat[:,i,j]=mat[:,j,i]=x[:,p]
    return mat


def form(mat,x,y=None):
    return np.einsum("i,nij,j->n",x,mat,x if y is None else y)


def data():
    with np.load(HERE/"source.npz",allow_pickle=False) as a:src=a["frames"]
    with np.load(HERE/"cost.npz",allow_pickle=False) as a:cost=a["frames"]
    assert src.shape==(2,32,32,71) and cost.shape==(2,32,32,48)
    np.testing.assert_array_equal(src[...,69:71],cost[...,46:48])
    assert len(set(map(tuple,src[...,69:71].reshape(-1,2))))==2048
    if not np.isfinite(src).all() or not np.isfinite(cost).all():raise ValueError("nonfinite frame")
    for start in (21,45):
        m=src[...,start:start+21].reshape(2,32,32,7,3)
        np.testing.assert_allclose(m[...,3,:]-m[...,5,:],src[...,start+21:start+24],
                                   rtol=0,atol=3e-13)
    return src,cost


def heat(side,coef,w):
    power,rate=(8,.43) if side==4 else (6,.27)
    def tail(span):
        return rate**((288-span)//power)+rate**(288//power)
    g=side*(2*abs(w[0])+(8/3)*abs(w[1]));f=2*(1+coef)*sqrt(side**3)
    return dict(C=g*f*tail(2),D=f*f*tail(4),W=g*g*tail(0),A=g*g*tail(4))


def decompose(side,src,cost,c):
    def slab(start):
        m=src[:,start:start+21].reshape(-1,7,3)
        a=squareform(m[:,2:5,0])
        l=m[:,1:3,:2].transpose(0,2,1)/sqrt(side)
        return a,l
    a,l=slab(45)
    w=squareform(cost[:,:3]);h1=squareform(cost[:,3:6]);wcut=squareform(cost[:,6:9])
    h=blockform(cost[:,9:19]);diag=blockform(cost[:,19:29]);single_xy=blockform(cost[:,29:39])
    raw_c=cost[:,39:43].reshape(-1,2,2);raw_a=squareform(cost[:,43:46])
    return dict(A=a,L=l,W=w,H=h,H1=h1,Wcut=wcut,branch_self=diag,same_xy=single_xy,
                raw_A=raw_a,raw_L=raw_c,single_A=slab(21)[0],single_L=slab(21)[1])


def one(source,words,mat,side,coef,kind="A",q=CRIT,tovacu=False):
    c=form(mat["L"],words,source);d=form(mat["A"],source);w=form(mat["W"],words)
    factor=dict(A=(1.,0.),B=(0.,1.),affine=(-1.,2.),color=None)[kind]
    if factor is None:h=form(mat["H1"],words)
    else:
        direction=np.concatenate([factor[0]*words,factor[1]*words])
        h=form(mat["H"],direction)
    pads=heat(side,coef,words) if tovacu else dict(C=0,D=0,W=0,A=0)
    ci,di,wi,hi=[interval(arr,q,PAD+err) for arr,err in zip((c,d,w,h),pads.values())]
    gate=signed_gate(ci,di,wi,hi);cs=squared_endpoints(ci)
    raw_gate=[float(np.nextafter(cs[0]-max(0.,di[1])*max(0.,hi[1]),-np.inf)),
              float(np.nextafter(cs[1]-max(0.,di[0])*max(0.,hi[0]),np.inf))]
    desc=dict(C=summary(c),D=summary(d),W=summary(w),H=summary(h),raw_cost_margin=raw_gate,
              endpoints=dict(C=ci,D=di,W=wi,H=hi),margin=gate,angle_lower=fraction(ci,di,wi,hi),
              U=ustat(c,d,h),possible_H_upper_for_pass=cs[0]/di[1] if di[1]>0 else None,
              covariance_of_mean=(np.cov(np.array([c,d,w,h]))/len(c)).tolist(),
              hot_minus_cold={key:float(x[1::2].mean()-x[::2].mean()) for key,x in zip("CDWH",(c,d,w,h))})
    desc["decision"]="positive" if gate[0]>0 else "negative_for_this_cost" if gate[1]<0 else "contains_zero"
    if factor is not None:
        desc["same_site_H"]=summary(form(mat["same_xy"],direction))
        desc["space_cross"]=summary(h-form(mat["same_xy"],direction))
        desc["same_branch"]=summary(form(mat["branch_self"],direction))
    return desc


def full_stats(mat):
    ans={}
    for key in ("A","L","W","H","H1","Wcut","same_xy","branch_self"):
        arr=mat[key]
        items={}
        for i in range(arr.shape[1]):
            for j in range(arr.shape[2]):
                if key!="L" and j<i:continue
                x=arr[:,i,j]
                items[f"{i}{j}"]=dict(**summary(x),endpoints=interval(x))
        ans[key]=items
    return ans


def report():
    sources,costs=data()
    out={}
    for k,(side,c) in enumerate(((4,.053988),(6,.047070))):
        s=np.array([-c,1.])
        mat=decompose(side,sources[k].mean(1),costs[k].mean(1),c)
        early=decompose(side,sources[k,:,:16].mean(1),costs[k,:,:16].mean(1),c)
        late=decompose(side,sources[k,:,16:].mean(1),costs[k,:,16:].mean(1),c)
        both={}
        for label,w in TRIALS.items():
            row=one(s,w,mat,side,c)
            row["heat_cost"]=heat(side,c,w)
            row["separate_vacuum_margin"]=one(s,w,mat,side,c,tovacu=True)["margin"]
            row["first_minus_last"]=dict(C=summary(form(early["L"]-late["L"],w,s)),
                                         D=summary(form(early["A"]-late["A"],s)))
            row["raw_difference"]=dict(C=summary(form(mat["raw_L"]-mat["L"],w,s)),
                                       D=summary(form(mat["raw_A"]-mat["A"],s)))
            row["noise"]=dict(raw_C_se=summary(form(mat["raw_L"],w,s))["se"],
                              raw_D_se=summary(form(mat["raw_A"],s))["se"],
                              single_C_se=summary(form(mat["single_L"],w,s))["se"],
                              single_D_se=summary(form(mat["single_A"],s))["se"])
            both[label]=row
        aux={kind:{key:one(s,w,mat,side,c,kind) for key,w in TRIALS.items()}
             for kind in ("B","affine","color")}
        cal=one(np.array([1.,0.]),TRIALS["M"],mat,side,0.)
        out[str(side)]=dict(c=c,primary=both,secondary=aux,first_column=cal,full=full_stats(mat))
    return dict(chains_per_box=32,frames_per_chain=32,frames_matched=2048,
                critical=CRIT,primary_nominal_risk=.05,per_box_heat_risk=.015,
                new_window_estimate=False,boxes=out)

if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
