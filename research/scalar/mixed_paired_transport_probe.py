"""Signed conditional covariance matrix and blind training/confirmation replay."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE = Path(__file__).parent
FOLDER = HERE/"mixed_paired_transport_probe_data"
ORIGINAL = HERE/"mixed_paired_cover_probe_data"


def read():
    data = np.empty((8,64,8,2,3))
    error = 0
    for chain in range(8):
        with (FOLDER/f"chain{chain}.csv").open() as stream:
            records = list(csv.DictReader(stream))
        assert len(records) == 512
        for index,row in enumerate(records):
            draw,it = divmod(index,8)
            assert [int(row[k]) for k in ("chain","draw","offset","inner")] == [
                chain,draw,(chain+draw)%3,it]
            data[chain,draw,it] = [[float(row[f"{k}{arm}"]) for k in ("f","q","d")]
                                    for arm in (0,1)]
        with (ORIGINAL/f"chain{chain}.csv").open() as stream:
            original = list(csv.DictReader(stream))
        assert len(original) == 256
        for r in original:
            m = data[chain,int(r["draw"]),:int(r["k"]),:,0].mean(axis=0)
            error = max(error,*abs(m-np.array([float(r["m1"]),float(r["m2"])])))
    assert error < 2e-13
    return data,error


def independent_moment(a,b):
    return (a.sum()*b.sum()-a@b)/(len(a)*(len(a)-1))


def stats(data,k,c):
    means = data[:,:,:k].mean(axis=2)
    fa,fb = means[:,:,:,0].transpose(2,0,1)
    q,d = means[:,:,:,1],means[:,:,:,2]
    ga,gb = (q+d).transpose(2,0,1)
    chain_f = data[:,:,:,:,0].mean(axis=(1,2,3))
    chain_g = (data[:,:,:,:,1]+data[:,:,:,:,2]).mean(axis=(1,2,3))
    ff = (fa*fb).mean()-independent_moment(chain_f,chain_f)
    fg = .5*(fa*gb + fb*ga).mean()
    gg = (ga*gb).mean()
    efg = independent_moment(chain_f,chain_g)
    egg = independent_moment(chain_g,chain_g)
    gmean = .5*(ga+gb).mean()
    mult = 6*12**3
    info = {"mean_f": .6+chain_f.mean(),"mean_g": gmean,
            "mean_grad": q.mean(),"mean_div": d.mean(),
            "ff": ff,"fg": fg,"gg": gg,
            "f_plus_g": ff+2*fg+gg,"delta_1": 2*fg+gg,
            "f_plus_cg": ff+2*c*fg+c*c*gg,"delta_c": 2*c*fg+c*c*gg,
            "fg_old_center": fg-.001897*gmean,
            "fg_fitted_means": fg-efg,"gg_fitted_means": gg-egg,
            "arm_g2": .5*(ga**2+gb**2).mean(),
            "arm_f2": .5*(fa**2+fb**2).mean()-independent_moment(chain_f,chain_f),
            "arm_fg": .5*(fa*ga+fb*gb).mean(),
            "projected_variance_unnorm": 4*mult**2*(ff+2*c*fg+c*c*gg)}
    return info


def errors(data,k,c,paired=False):
    def compute(a):
        if not paired:
            return stats(a,k,c)
        first = stats(a[:,:32],k,c)
        last = stats(a[:,32:],k,c)
        return {key:last[key]-first[key] for key in first}
    obs=compute(data)
    n=len(data)
    leave=[compute(np.delete(data,j,axis=0)) for j in range(n)]
    result={}
    for key,point in obs.items():
        se=np.sqrt(n-1)*np.std([d[key] for d in leave])
        width=se*t.ppf(.975,n-1)
        result[key]=dict(estimate=point,se=se,low=point-width,high=point+width)
    return result


def best(fg,gg):
    choices=[-2.,0.,2.]
    if gg>0: choices.append(float(np.clip(-fg/gg,-2,2)))
    return min(choices,key=lambda c:(2*c*fg+c*c*gg,abs(c),c))


def main():
    data, error=read()
    train=stats(data[:4],8,0)
    c=best(train["fg"],train["gg"])
    groups={"all":data,"A":data[:4],"B":data[4:],"cold":data[::2],"hot":data[1::2]}
    out={"f_replay_max_error":error,"trained_coefficient":c,"statistics":{}}
    for key,group in groups.items():
        out["statistics"][key]=errors(group,8,c)
    out["statistics"]["late_minus_early"]=errors(data,8,c,True)
    for k in (1,2,4):
        out["statistics"][f"depth{k}"]=errors(data,k,c)
    (FOLDER/"results.json").write_text(json.dumps(out,indent=2)+"\n")
    print(f"F max replay error={error:.6g}, training c={c:.9g}")
    for key,items in out["statistics"].items():
        print(key)
        names=(items.keys() if key=="all" else
               ("mean_g","ff","fg","gg","delta_1","delta_c","f_plus_cg"))
        for name in names:
            stat=items[name]
            print(f"  {name:28s} {stat['estimate']:.9g} +/- {stat['se']:.4g}  "
                  f"[{stat['low']:.6g}, {stat['high']:.6g}]")


if __name__=="__main__":
    main()
