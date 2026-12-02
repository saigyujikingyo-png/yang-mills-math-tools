"""Same-path Schwinger–Dyson and temporal-plaquette projection diagnostics."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ive
from scipy.stats import t

from mixed_paired_transport_probe import FOLDER, best, independent_moment


def single_edge_check():
    """Independent one-dimensional Haar integral for the edgewise divergence."""
    for kappa in (.1,1.,7.,12.):
        expectation=ive(2,kappa)/ive(1,kappa)
        density=lambda z:np.sqrt(1-z*z)*np.exp(kappa*(z-1))
        normalization=quad(density,-1,1,epsabs=1e-13,epsrel=1e-13)[0]
        first=quad(lambda z:z*density(z),-1,1,epsabs=1e-13,epsrel=1e-13)[0]/normalization
        second=quad(lambda z:z*z*density(z),-1,1,epsabs=1e-13,epsrel=1e-13)[0]/normalization
        np.testing.assert_allclose([first,second],[expectation,1-3*expectation/kappa],atol=8e-13)


def load():
    data=np.empty((8,64,8,2,4))
    max_original=0.
    for c in range(8):
        with (FOLDER/f"chain{c}.csv").open() as f:
            original=list(csv.DictReader(f))
        with (FOLDER/f"ward_chain{c}.csv").open() as f:
            records=list(csv.DictReader(f))
        assert len(records)==len(original)==512
        for j,(r,ref) in enumerate(zip(records,original)):
            draw,it=divmod(j,8)
            for label in ("chain","draw","offset","inner"):assert r[label]==ref[label]
            for arm in (0,1):
                f,grad,div,ward,adj=[float(r[name+str(arm)]) for name in ("f","q","d","w","adj")]
                for measure in ("f","q","d"):
                    name=measure+str(arm)
                    max_original=max(max_original,abs(float(ref[name])-float(r[name])))
                data[c,draw,it,arm]=[f,grad+div,ward,adj-f]
    assert max_original<5e-13
    return data,max_original


def statistics(data,k,coefficients):
    records=data[:,:,:k].mean(axis=2)
    bases=data[:,:,:,:,0].mean(axis=(1,2,3))
    offset=independent_moment(bases,bases)
    records=np.concatenate((records,(records[:,:,:,1:2]+records[:,:,:,2:3])/2),axis=3)
    names=("f","g","ward","edge","av")
    a,b=records[:,:,0],records[:,:,1]
    covariance=(np.einsum("abi,abj->ij",a,b)+np.einsum("abi,abj->ij",b,a))/(2*a.shape[0]*a.shape[1])
    same=(np.einsum("abi,abj->ij",a,a)+np.einsum("abi,abj->ij",b,b))/(2*a.shape[0]*a.shape[1])
    covariance[0,0]-=offset
    same[0,0]-=offset
    result={"ff":covariance[0,0],"gw":covariance[1,2],
            "ww_minus_gg":covariance[2,2]-covariance[1,1],
            "fw_minus_fg":covariance[0,2]-covariance[0,1],
            "zero_ward_pair":covariance[1,1]+covariance[2,2]-2*covariance[1,2],
            "one_arm_ward_ratio":same[2,2]/same[1,1]}
    for j,name in enumerate(names[1:],1):
        c=coefficients.get(name,0.)
        fc,cc=covariance[0,j],covariance[j,j]
        result.update({f"{name}_mean":.5*(a[:,:,j]+b[:,:,j]).mean(),
                       f"{name}_cross":fc,f"{name}_self":cc,
                       f"{name}_same":same[j,j],f"{name}_same_cross":same[0,j],
                       f"{name}_delta1":2*fc+cc,
                       f"{name}_q1":covariance[0,0]+2*fc+cc,
                       f"{name}_deltafit":2*c*fc+c*c*cc,
                       f"{name}_qfit":covariance[0,0]+2*c*fc+c*c*cc})
    return result


def jack(data,k,coefficients):
    obs=statistics(data,k,coefficients)
    n=len(data)
    leave=[statistics(np.delete(data,j,axis=0),k,coefficients) for j in range(n)]
    out={}
    for key,point in obs.items():
        se=np.sqrt(n-1)*np.std([row[key] for row in leave])
        radius=t.ppf(.975,n-1)*se
        out[key]={"estimate":point,"se":se,"low":point-radius,"high":point+radius}
    return out


def separate(data,k,coefficients):
    """Center each arm, time depth and proxy by products across distinct chains."""
    m=data[:,:,:k].mean(axis=2)
    left=m[:,:,0]-m[:,:,0].mean(axis=(0,1))
    right=m[:,:,1]-m[:,:,1].mean(axis=(0,1))
    n=len(data)
    raw=(np.einsum("abi,abj->ij",left,right)+np.einsum("abi,abj->ij",right,left))/(2*n*left.shape[1])
    means_l,means_r=left.mean(axis=1),right.mean(axis=1)
    for i in range(4):
        for j in range(4):
            raw[i,j]-=(independent_moment(means_l[:,i],means_r[:,j])+
                       independent_moment(means_l[:,j],means_r[:,i]))/2
    out={"ff":raw[0,0],"gw":raw[1,2],"ww_minus_gg":raw[2,2]-raw[1,1],
         "arm_f_shift":m[:,:,0,0].mean()-m[:,:,1,0].mean()}
    for j,label in enumerate(("g","ward","edge"),1):
        c=coefficients[label]
        fg,gg=raw[0,j],raw[j,j]
        out.update({f"{label}_cross":fg,f"{label}_self":gg,f"{label}_q1":raw[0,0]+2*fg+gg,
                    f"{label}_delta1":2*fg+gg,f"{label}_deltafit":2*c*fg+c*c*gg,
                    f"{label}_qfit":raw[0,0]+2*c*fg+c*c*gg})
    return out


def separate_jack(data,k,coefficients):
    full=separate(data,k,coefficients)
    n=len(data)
    samples=[separate(np.delete(data,j,axis=0),k,coefficients) for j in range(n)]
    result={}
    for key,point in full.items():
        se=np.std([r[key] for r in samples])*np.sqrt(n-1)
        radius=se*t.ppf(.975,n-1)
        result[key]=dict(estimate=point,se=se,low=point-radius,high=point+radius)
    return result


def main():
    single_edge_check()
    data,error=load()
    train=statistics(data[:4],8,{})
    choices={name:best(train[name+"_cross"],train[name+"_self"]) for name in ("g","ward","edge","av")}
    groups={"all":data,"A":data[:4],"B":data[4:],"hot":data[1::2],"cold":data[::2],
            "early":data[:,:32],"late":data[:,32:]}
    out={key:jack(a,8,choices) for key,a in groups.items()}
    for k in (1,2,4):
        out[f"depth{k}"]=jack(data,k,choices)
    centering={}
    for name,group in groups.items():
        centering[name]=separate_jack(group,8,choices)
    for k in (1,2,4):
        centering[f"depth{k}"]=separate_jack(data,k,choices)
    shifted=data+np.array([[1.12,-2.1,.73,1.54],[-.83,1.23,-.97,1.86]])
    first=separate(data,8,choices)
    second=separate(shifted,8,choices)
    assert max(abs(first[x]-second[x]) for x in first if x!="arm_f_shift")<4e-16
    doc={"max_old_error":error,"training":choices,"statistics":out,"separate_centering":centering}
    (FOLDER/"ward_results.json").write_text(json.dumps(doc,indent=2)+"\n")
    print("replay",error,"training",choices)
    for key in ["all","A","B"]:
        print(key)
        labels=list(out[key]) if key=="all" else ["ward_cross","ward_self","ward_delta1","ward_deltafit",
                                                  "edge_cross","edge_self","edge_delta1","edge_deltafit"]
        for label in labels:
            stat=out[key][label]
            print(f"{label:25s} {stat['estimate']:.8g} +/- {stat['se']:.4g} "
                  f"[{stat['low']:.6g}, {stat['high']:.6g}]")


if __name__=="__main__":
    main()
