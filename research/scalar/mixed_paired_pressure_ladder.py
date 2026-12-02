"""Read the prespecified ordinary Wilson pressure increments, including the sewing anchor."""
import gzip
import json
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import t as student

from scalar.mixed_paired_pressure_ladder_run import DATA, REPLICATES, coupling, path, settings
from scalar.mixed_wilson_measure import bar, influence_se, load_chain, round_trips


def read(m, factor, i):
    config = settings(m, factor, i)
    if m == 2:
        raw = load_chain(path(m, factor, i))
        keys = ("K", "warm", "measured", "stride", "seed", "hot", "L", "T", "beta")
        assert all(int(raw["meta"][k]) == config[j] for j,k in enumerate(keys[:-1]))
        assert abs(float(raw["meta"]["beta"])-config[-1])<=5.1e-12
        assert raw["meta"]["sewn"] == "1" and raw["score"].shape == (config[2]//config[3], config[0])
        return raw
    with gzip.open(path(m, factor, i), "rt") as stream:
        meta = stream.readline().split()
        n = [2,4,6,7,9,11,13,15,17,19]
        assert np.allclose([float(meta[j]) for j in n], config, rtol=1e-13, atol=0)
        matrix, ward, wsteps, diagnostics = [], [], [], {}
        for line in stream:
            row = line.split()
            if row[0] != "#":
                matrix.append(list(map(float,row)))
            elif row[1] == "ward":
                wsteps.append(int(row[2]))
                ward.append(list(map(float,row[3:])))
            elif row[1] == "swaps":
                diagnostics["swaps"] = np.array([v.split("/") for v in row[2:]],int)
            elif row[1] == "trips":
                diagnostics["trips"] = np.array(row[2:], int)
            elif row[1] == "action_drift":
                diagnostics["drift"] = float(row[2])
    a = np.asarray(matrix)
    k, count, stride = config[4], config[6], config[7]
    assert a.shape==(count//stride,k+3) and np.isfinite(a).all()
    assert np.array_equal(a[:,0],np.arange(stride,count+1,stride))
    assert np.array_equal(wsteps,a[3::4,0]) and diagnostics["drift"]<1e-5
    wards = np.asarray(ward).reshape(-1,k,6)
    assert np.isfinite(wards).all() and np.min(wards[:,:,3]) >= -1e-10
    nf = 6*config[0]**3*config[1]
    # The same per-face constant cancels exactly in 2 F_short-F_long.
    return dict(score=(a[:,1:k+1]-.55*nf)*(config[3]-config[2]),
                action=a[:,1:k+1], ward=wards, labels=a[:,-2:].astype(int), **diagnostics)


def branch(m, factor):
    raw = [read(m,factor,i) for i in range(REPLICATES)]
    samples = np.stack([item["score"] for item in raw])
    val, overlap, infl = bar(samples)
    def estimate(mask):
        return float(bar(samples[mask])[0])
    leave = np.array([estimate(np.arange(REPLICATES)!=i) for i in range(REPLICATES)])
    jack = math.sqrt((REPLICATES-1)/REPLICATES*np.square(leave-leave.mean()).sum())
    groups=np.arange(REPLICATES)
    diag={"free_energy":float(val),"se":max(jack,float(influence_se(infl,4))),
          "leave_one_ladder_se":jack,"first_half":float(bar(samples[:,:samples.shape[1]//2])[0]),
          "second_half":float(bar(samples[:,samples.shape[1]//2:])[0]),
          "cold":estimate(groups%2==0),"hot":estimate(groups%2==1),
          "short_burn":estimate(groups<6),"long_burn":estimate(groups>=6),
          "skip_window":float(bar(samples,2)[0]),"overlap":overlap.tolist(),
          "trapezoid":float(np.trapz(samples.mean(axis=(0,1)),dx=1/(samples.shape[-1]-1)))}
    swaps=np.stack([r["swaps"] for r in raw])
    diag["min_swap"]=float((swaps[:,:,0]/swaps[:,:,1]).min())
    trips=[(r["trips"] if "trips" in r else round_trips(r["labels"],samples.shape[-1])).sum() for r in raw]
    diag["min_total_trips"]=int(min(trips))
    if m!=2:
        diag["max_action_drift"]=max(r["drift"] for r in raw)
        diag["ward_mean"] = np.stack([r["ward"][:,:,:3].mean(axis=0) for r in raw]).mean(axis=0).tolist()
        diag["confirm_bridge"]=controlled_bridge(raw,coupling(m)-coupling(m-1))
        nf=6*(2*m)**3*m*factor
        means=np.stack([r["action"].mean(axis=0)/nf for r in raw])
        diag["plaquette_mean"]=means.mean(axis=0).tolist()
        diag["plaquette_ladder_se"]=(means.std(axis=0,ddof=1)/np.sqrt(REPLICATES)).tolist()
    return diag


def controlled_bridge(raw, span):
    # Each training root and all regression coefficients are fixed on an independent
    # set of complete ladders. Held-out rows from each box estimate positive means.
    train=np.array([0,3,4,7,8,11]); test=np.setdiff1d(np.arange(REPLICATES),train)
    score=np.stack([r["score"] for r in raw]); ward=np.stack([r["ward"] for r in raw])
    k=score.shape[2]; h=span/(k-1)
    roots=[]; left=[]; right=[]
    for j in range(k-1):
        g0=score[:,:,j]/(k-1);g1=score[:,:,j+1]/(k-1)
        lo=min(g0[train].min(),g1[train].min())-40
        hi=max(g0[train].max(),g1[train].max())+40
        theta=brentq(lambda v:expit(g0[train]-v).mean()-expit(v-g1[train]).mean(),lo,hi)
        roots.append(theta)
        for f,sign,index,output in ((expit(g0-theta),1,j,left),(expit(theta-g1),-1,j+1,right)):
            f_sparse=f[:,3::4,None]
            ctrl=f_sparse*ward[:,:,index,:3]+(6*sign*h)*f_sparse*(1-f_sparse)*ward[:,:,index,3:]
            # 128 sweeps per training block. Ridge is fixed before the held-out fit.
            x=ctrl[train].reshape(-1,8,3).mean(axis=1)
            y=f[train].reshape(-1,32).mean(axis=1)
            x-=x.mean(axis=0); y-=y.mean()
            scale=np.sqrt(np.mean(x*x,axis=0)); xn=x/scale
            coeff=np.linalg.solve(xn.T@xn+0.01*len(y)*np.eye(3),xn.T@y)/scale
            ordinary=f[test].mean(axis=1)
            improved=ordinary-ctrl[test].mean(axis=1)@coeff
            output.append(np.stack((ordinary,improved),axis=1))
    a,b=np.asarray(left),np.asarray(right)
    def estimate(keep):
        am=a[:,keep,:].mean(axis=1);bm=b[:,keep,:].mean(axis=1)
        if not (np.all(am>0) and np.all(bm>0)):
            raise ValueError("nonpositive empirical bridge mean")
        return sum(roots)+np.log(am/bm).sum(axis=0)
    val=estimate(np.arange(len(test)))
    loo=np.array([estimate(np.arange(len(test))!=i) for i in range(len(test))])
    sd=loo.std(axis=0,ddof=1)*(len(test)-1)/np.sqrt(len(test))
    return {"plain":float(val[0]),"plain_se":float(sd[0]),"ward":float(val[1]),"ward_se":float(sd[1])}


def budget(m):
    from scalar.mixed_paired_fractional_scale import Interval, advance, purity
    start=Interval(1)/84
    upper=advance(start.high,m-1)
    return float((purity(Interval(upper)).ln()-purity(start).ln()).low)


def analyze():
    anchor=branch(2,0)
    quant=float(student.ppf(.975,REPLICATES-1))
    logp=anchor["free_energy"];se=anchor["se"]
    result={"settings":"see design.md","anchor":dict(beta=coupling(2),logp=logp,p=math.exp(logp),
            working_interval=[math.exp(logp-quant*se),math.exp(logp+quant*se)],branch=anchor),"increments":{}}
    for m in (3,4,5,6):
        s,l=branch(m,1),branch(m,2)
        def difference(key):
            return 2*s[key]-l[key]
        value=difference("free_energy");error=math.hypot(2*s["se"],l["se"])
        def diagnostic_control(method):
            sa,la=s["confirm_bridge"],l["confirm_bridge"]
            return [2*sa[method]-la[method],math.hypot(2*sa[method+"_se"],la[method+"_se"])]
        factor=96*m**4
        end_slope=factor*(s["plaquette_mean"][-1]-l["plaquette_mean"][-1])
        end_error=factor*math.hypot(s["plaquette_ladder_se"][-1],l["plaquette_ladder_se"][-1])
        result["increments"][m]=dict(beta=[coupling(m-1),coupling(m)],J=value,se=error,
            working_interval=[value-quant*error,value+quant*error],budget_at_u=budget(m),
            split_diagnostics={k:difference(k) for k in
                ("cold","hot","short_burn","long_burn","first_half","second_half","skip_window","trapezoid")},
            end_slope=[end_slope,end_error],confirmation_plain=diagnostic_control("plain"),
            confirmation_ward=diagnostic_control("ward"),short=s,long=l)
    return result


if __name__ == "__main__":
    result=analyze()
    (DATA/"analysis.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("anchor",result["anchor"]["p"],result["anchor"]["working_interval"])
    for m,row in result["increments"].items():
        print(m,*[row[k] for k in ("J","se","budget_at_u","end_slope","confirmation_ward")])
