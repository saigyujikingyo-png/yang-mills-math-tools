"""Signed projection envelopes from the 26 predeclared chain rows in each box."""
from itertools import product
from math import sqrt
import numpy as np
from scipy.stats import t as student

NAMES=("signed","source_noise","A","U","U_w","one","trial_gain","old_ff","old_fg",
       "old_gg","LH","GH","HH")
def intersect(x,y):
    v=[max(x[0],y[0]),min(x[1],y[1])]
    if v[0]>v[1]+1e-13:
        raise ValueError("inconsistent simultaneous Wilson moment enclosure")
    return v

def heat_bound(L,t):
    n,r,z=(8,.420,.898) if L==4 else (6,.256,.797)
    return r**(t//n)*z**(t%n)

def constants(L,local):
    mag=2. if local else 2*sqrt(L**3)
    f=301/256*mag
    g=4. if local else 3.*L
    H=2. if local else 2.*L
    w=.8*(mag if local else g)
    z=1.25*g
    bound=[f*z,f*f,f*f,z*z,(z+w)**2,z*z,2*z*w+w*w,f*f,f*g,g*g,f*H,g*H,H*H]
    return f,g,bound

def intervals(raw,L,local,vacuum,paired,step):
    _,_,bounds=constants(L,local)
    means=raw.mean(axis=1)
    if paired:
        means=means.reshape(-1,2,len(NAMES)).mean(axis=1)
    k=len(means)
    t=float(student.ppf(1-.035/(2*26),k-1))
    thermal=heat_bound(L,288)+heat_bound(L,288-8*step) if vacuum else 0.
    rows={}
    for name,values,bound in zip(NAMES,means.T,bounds):
        center=float(values.mean())
        se=float(values.std(ddof=1)/sqrt(k))
        pad=2e-9*(1+bound)+thermal*bound
        radius=t*se+pad
        rows[name]={"mean":center,"se":se,"interval":[center-radius,center+radius],"pad":pad}
    return rows

def smallest_square(interval):
    lo,hi=interval
    return 0. if lo<=0<=hi else min(lo*lo,hi*hi)

def enclose(rows,L,local,vacuum,step):
    R={k:v["interval"] for k,v in rows.items()}
    def upper_pos(k):
        if R[k][1]<0:
            raise ValueError(f"negative upper bound for positive population row {k}")
        return R[k][1]
    A=upper_pos("A")
    U=upper_pos("U")
    VF=upper_pos("source_noise")
    # Both b and b+w are measurable at the two true endpoints.
    W=min(U,min(upper_pos("U_w"),U)+2*upper_pos("one"))
    direct=R["signed"]
    root=sqrt(A*U)
    cross=[-root,root]
    for i,j in product(range(9),repeat=2):
        s,t=i/8,j/8
        radius=sqrt(A*((1-s)**2*U+max(0.,2*s-1)*W))
        radius+=s*sqrt(U*((1-t)**2*A+t*t*VF))
        cross=intersect(cross,[s*t*direct[0]-radius,s*t*direct[1]+radius])
    var_lower=max(0.,R["U"][0]-W,R["trial_gain"][0]-2*upper_pos("one"))
    Uff,Ugg=upper_pos("old_ff"),upper_pos("old_gg")
    lff=lgg=0.
    lfg=[0.,0.]
    if R["HH"][0]>0:
        lff=smallest_square(R["LH"])/R["HH"][1]
        lgg=smallest_square(R["GH"])/R["HH"][1]
        corners=[a*b/h for a,b,h in product(R["LH"],R["GH"],R["HH"])]
        lfg=[min(corners),max(corners)]
    cap=sqrt(min(A,Uff)*Ugg)
    if min(A,Uff)<lff or Ugg<lgg:
        raise ValueError("old plane witness exceeds a simultaneous Gram bound")
    fee=[-cap,cap]
    rad=sqrt((Uff-lff)*(Ugg-lgg))/2
    fee=intersect(fee,[(R["old_fg"][0]+lfg[0])/2-rad,(R["old_fg"][1]+lfg[1])/2+rad])
    rad=sqrt((min(A,Uff)-lff)*(Ugg-lgg))
    fee=intersect(fee,[lfg[0]-rad,lfg[1]+rad])
    f,g,_=constants(L,local)
    result={"true_nonadditive_cross":cross,"residual_reader_norm_upper":U,
            "full_endpoint_minus_additive_reader_norm_sq":[var_lower,U],
            "unresolved_reader_error_sq_upper":W,
            "undirected_to_oriented_old_cross_no_time_faces":fee,
            "source_norm_sq":[max(0.,R["A"][0]),A],
            "usable_positive_weak_source_denominator":bool(R["A"][0]>0)}
    if vacuum:
        delta=32*f*g*heat_bound(L,192)
        far=[fee[0]-delta,fee[1]+delta]
        result.update({"half96_fee":far,"half96_heat_allowance":delta})
        if L==4 and not local and step==1:
            result["historical_signed_threshold_pass"]=bool(far[1]<=.000020)
    return result

def study(archive,step=1):
    assert step in (1,4)
    with np.load(archive,allow_pickle=False) as z:
        data=z["frames"]
    assert data.shape==(3,16,16,28) and np.isfinite(data).all()
    out={}
    for n,L in enumerate([4,6,8]):
        labels=("local","winding")
        box={label:{} for label in labels}
        for vacuum in ([False,True] if L!=8 else [False]):
            for paired in [False,True]:
                key=("vacuum" if vacuum else "circle")+("_paired" if paired else "_chains")
                failed=[]
                for ci,label in enumerate(labels):
                    raw=data[n,:,:,2+ci*13:2+(ci+1)*13]
                    margins=intervals(raw,L,label=="local",vacuum,paired,step)
                    try:
                        bounds=enclose(margins,L,label=="local",vacuum,step)
                    except ValueError as err:
                        bounds=None
                        failed.append(label+": "+str(err))
                    box[label][key]={"margins":margins,"bounds":bounds}
                for label in labels:
                    box[label][key]["joint_failures"]=failed
                    if failed:
                        box[label][key]["bounds"]=None
        out[str(L)]=box
    return out
