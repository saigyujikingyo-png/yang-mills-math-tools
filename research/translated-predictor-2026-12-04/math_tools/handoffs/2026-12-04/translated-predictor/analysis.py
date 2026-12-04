"""The 52 prespecified whole-chain marginal intervals and all signed branch products."""
from math import sqrt
from pathlib import Path
import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
PAD=1e-9
CRIT=float(t.ppf(1-.05/104,23))
RECT=(244/4096,232/4096)
CANCEL=(.053988,.047070)
LABELS=("uA1","uA2","uB1","uB2","gJ1","gJ2")+tuple(
    f"{mode}_{sign}_{col}" for mode in "ABJY" for sign in ("plus","minus") for col in ("one","contrast")
)+("KA_uB1","KA_uB2","KB_uA1","KB_uA2")


def time_basis(x,c):
    y=x.copy()
    y[...,1]=16*(x[...,1]-c*x[...,0])
    return y


def states(a,c):
    n=len(a);a=a.reshape(n,-1,98)
    b=a[...,18:].reshape(n,-1,4,20)
    arms=time_basis(b[...,:16].reshape(n,-1,4,4,2,2),c)
    fixed=np.broadcast_to(a[:,:,None,:6],(*b.shape[:3],6))
    return np.concatenate((fixed,arms.reshape(*b.shape[:3],16),b[...,16:]),axis=-1)


def grams(a,c):
    values=states(a,c);r=values.shape[2];n=values.shape[1]
    total=values.sum(axis=2)
    self_m=np.einsum("nfri,nfrj->nij",values,values,optimize=True)/(n*r)
    all_m=np.einsum("nfi,nfj->nij",total,total,optimize=True)/(n*r)
    return (all_m-self_m)/(r-1),self_m


def maps():
    eye=np.eye(len(LABELS))
    def sel(i):
        return eye[:,i:i+2]
    def both(i):
        return (sel(i)+sel(i+2))/2
    ua,ub,gj=sel(0),sel(2),sel(4)
    a,b,j,y=(both(i) for i in (6,10,14,18))
    ma,mb=sel(22)-ua/16,sel(24)-ub/16
    return dict(ua=ua,ub=ub,gj=gj,a=a,b=b,j=j,y=y,yp=sel(18),ym=sel(20),
                x=(a-b)/2,ea=a-ua/256,eb=b-ub/256,z=ua-ub+(ma-mb)/2,
                h=(ma+mb)/2,ra=(1-1/16)*(ua+ub)/2)


def matrices(gram):
    u=maps()
    def pair(left,right=None):
        x=u[left];y=u[right or left]
        return x.T@gram@y
    def sym(x):
        return (x+x.swapaxes(-2,-1))/2
    x=pair("x");s=(pair("ea")+pair("eb"))/2
    return dict(direct=x/2-s,W=pair("z"),H=pair("h"),D=sym(pair("ym","yp")),
                Jcost=pair("j"),R=pair("ra","y"),G=pair("gj"),T=pair("gj","y"),
                X=x,S=s,UA=pair("a"),UB=pair("b"),AB=pair("a","b"),
                Hbranch=(pair("a")-pair("b")),oldcross=pair("ua","ub"),
                Kcross=gram[:,22:24,24:26],
                Eplus=(pair("yp")+pair("ym"))/2)


def band(x):
    avg=x.mean(0);se=x.std(0,ddof=1)/sqrt(len(x))
    r=CRIT*se+PAD
    return np.stack((np.nextafter(avg-r,-np.inf),np.nextafter(avg+r,np.inf)),axis=-1)


def summary(x):
    return {"mean":x.mean(0).tolist(),"se":(x.std(0,ddof=1)/sqrt(len(x))).tolist(),
            "endpoints":band(x).tolist()}


def eig_range(e):
    # The sign of the off-diagonal remains free in this simultaneous enclosure.
    hi=max(abs(e[0,1,0]),abs(e[0,1,1]));d0,d1=e[0,0],e[1,1]
    lo=(d0[0]+d1[0]-np.hypot(d0[0]-d1[0],2*hi))/2
    up=(d0[1]+d1[1]+np.hypot(d0[1]-d1[1],2*hi))/2
    return float(lo-1e-15),float(up+1e-15)


def linear(v,e):
    co=np.multiply.outer(v,v)
    return [float(np.sum(np.where(co>=0,co*e[...,i],co*e[...,1-i]))) for i in (0,1)]


def mul(a,b):
    p=[x*y for x in a for y in b]
    return min(p),max(p)


def singular(e):
    a,b=mul(e[0,0],e[1,1]),mul(e[0,1],e[1,0])
    det=[a[0]-b[1],a[1]-b[0]]
    df=0. if det[0]<=0<=det[1] else min(abs(x) for x in det)
    fn=np.linalg.norm(np.maximum(abs(e[...,0]),abs(e[...,1])))
    return max(0.,df/fn-1e-15) if fn else 0.,list(map(float,det))


def norm_image(v,e):
    rows=[]
    for col in e:
        a=sum(min(s*l,s*h) for s,(l,h) in zip(v,col))
        b=sum(max(s*l,s*h) for s,(l,h) in zip(v,col))
        rows.append(0. if a<=0<=b else min(abs(a),abs(b)))
    return max(0.,float(np.linalg.norm(rows))-1e-15)


def phi(x):
    assert 0<=x<=.25
    return 2*x/(1+sqrt(1-4*x))


def assess(bands,v=None):
    if v is None:
        d=eig_range(bands["D"])[1];j=eig_range(bands["Jcost"])[1]
        direct=eig_range(bands["direct"]);resp=singular(bands["R"])[0]
        capture=singular(bands["T"])[0]
    else:
        v=np.asarray(v);d=linear(v,bands["D"])[1];j=linear(v,bands["Jcost"])[1]
        direct=linear(v,bands["direct"]);resp=norm_image(v,bands["R"])
        capture=norm_image(v,bands["T"])
    n=min(d,j)
    assert n>0
    w=eig_range(bands["W"])[1];h=eig_range(bands["H"])[1]
    g=eig_range(bands["G"])[1]
    assert min(w,h,g)>0
    signed_dual=resp-sqrt(n*h)
    low=max(0.,direct[0], max(0.,signed_dual)**2/w)
    return dict(raw_D_upper=d,finite_J_upper=j,N_upper=n,N_lower=capture*capture/g,
                direct_signed_lower=direct[0],direct_enclosure=direct,dual_response_lower=resp,
                dual_signed_lower=signed_dual,dual_cost_H_upper=h,
                dual_cost_W_upper=w,predictor_difference_quarter_lower=low,
                relative_V_over_N=phi(low/n),relative_V_over_D=phi(low/d),
                measurable_J_fraction=capture*capture/(g*d))


def box_report(a,i):
    c=CANCEL[i];gram,same=grams(a,c)
    true,self_data=matrices(gram),matrices(same)
    keys=("direct","W","H","D","Jcost","R","G","T")
    e={k:band(true[k]) for k in keys}
    # Off-diagonals of symmetric matrices are a single marginal.
    mat_rows=[]
    for k in keys:
        inds=[(a,b) for a in range(2) for b in range(2) if k in ("R","T") or a<=b]
        mat_rows.extend(true[k][:,s,t] for s,t in inds)
    rows=np.asarray(mat_rows)
    assert rows.shape==(26,24)
    result=dict(weakest=assess(e),det_R=singular(e["R"])[1],det_T=singular(e["T"])[1],
                matrices={k:summary(m) for k,m in true.items()},
                full_gram=gram.mean(0).tolist(),full_se=(gram.std(0,ddof=1)/sqrt(24)).tolist(),
                marginal_covariance_of_mean=(np.cov(rows)/24).tolist(),
                hot_minus_cold=(rows[:,1::2].mean(1)-rows[:,::2].mean(1)).tolist())
    for name,v in dict(first=[1,0],mirror=[0,1/16],rectangle=[c-RECT[i],1/16]).items():
        v=np.array(v)
        result[name]=dict(**assess(e,v),same_source={k:summary(v@true[k]@v)
                          for k in ("X","S","direct","D","Jcost","UA","UB")},
                          wrong_same_arm_X=summary(v@self_data["X"]@v))
    # A raw time pair on the very same original fields, separate calibration.
    raw=time_basis(a[...,6:10].reshape(24,-1,2,2),c)
    rb=time_basis(a[...,10:14].reshape(24,-1,2,2),c)
    for name,x in (("raw",raw),("color",rb)):
        d=np.einsum("nsi,nsj->nij",x[:,:,0],x[:,:,1])/x.shape[1]
        d=(d+d.swapaxes(-1,-2))/2
        result[name+"_minus_D"]=summary(d-true["D"])
    return result


def report():
    with np.load(HERE/"arms.npz",allow_pickle=False) as arr:a=arr["arms"]
    assert a.shape==(2,24,16,12,98) and np.isfinite(a).all()
    keys=a[:,:,:,0,16:18]
    assert (keys[...,None,:]==a[...,16:18]).all() and len({tuple(x) for x in keys.reshape(-1,2)})==768
    for i,l in enumerate((4,6)):
        chain,frame,cut=np.indices((24,16,12))
        assert np.array_equal(a[i,...,14],(chain+frame)%24+24*cut)
        assert np.array_equal(a[i,...,15],(chain+frame+cut%6)%l)
    return dict(frames=768,cuts=9216,per_box_marginals=26,critical=CRIT,labels=LABELS,
                boxes={str(l):box_report(a[i],i) for i,l in enumerate((4,6))})


if __name__=="__main__":
    import json
    print(json.dumps(report(),indent=2,allow_nan=False))
