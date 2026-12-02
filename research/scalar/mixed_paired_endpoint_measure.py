"""Out-of-training-chain validation for ordinary Wilson endpoint responses and purity witnesses."""
import argparse
import json
from itertools import combinations

import numpy as np
from scipy.optimize import minimize
from scipy.stats import t as student

from mixed_paired_endpoint_measure_run import DESIGN, OUT, read, training


FEATURES = ["raw mean", "smeared mean", "raw difference squared", "smeared difference squared",
            "aligned local scalar", "winding dot", "winding squared", "absolute winding dot",
            "mean relative sign", "relative sign pairs", "relative sign triple"]


def vector(a):
    x, y = a[..., 10:13], a[..., 13:16]
    signs = np.where(x*y >= 0, 1., -1.)
    z = np.stack([(a[..., 5]+a[..., 6])/2, (a[..., 7]+a[..., 8])/2,
                  (a[..., 5]-a[..., 6])**2, (a[..., 7]-a[..., 8])**2, a[..., 9],
                  (x*y).mean(-1), ((x*x+y*y)/2).mean(-1), np.abs(x*y).mean(-1),
                  signs.mean(-1), (signs*np.roll(signs,1,axis=-1)).mean(-1),
                  signs.prod(-1)], axis=-1)
    return z


def fit_model(short, long):
    u = vector(short).reshape(-1, len(FEATURES))
    v = vector(long).reshape(-1, len(FEATURES))
    mu, sd = u.mean(0), u.std(0)
    X = (u-mu)/sd
    cov = X.T @ X / len(X)
    ridge = cov + .25*np.eye(len(mu))
    F = short[..., 4].ravel()
    bf = np.linalg.solve(ridge, X.T @ (F-F.mean())/len(X))
    bg = np.linalg.solve(ridge, (v.mean(0)-mu)/sd)
    return dict(center=mu, scale=sd, f0=F.mean(), bf=bf, bg=bg)


def predictions(a, model):
    X = (vector(a)-model["center"])/model["scale"]
    f = np.clip(model["f0"]+X@model["bf"], -1, 1)
    g = np.clip(X@model["bg"], -1, 2)
    return f, g


def chain_moments(a, model):
    f, g = predictions(a, model)
    F = a[..., 4]
    mean = lambda x: x.mean((1, 2))
    out = dict(F=mean(F), F1=mean(a[..., 3]), f=mean(f), g=mean(g),
               g2=mean(g*g), f2=mean(f*f), gfres=mean(g*(F-f)), fF=mean(f*F))
    if a.shape[2]==2:
        assert np.allclose(f[..., 0], f[..., 1], rtol=0, atol=1e-13)
        assert np.allclose(g[..., 0], g[..., 1], rtol=0, atol=1e-11)
        res = F-f
        out["reflect"] = (F[..., 0]*F[..., 1]).mean(1)
        out["res_refl"] = (res[..., 0]*res[..., 1]).mean(1)
    return out


def independent_product(x, y):
    n = len(x)
    return (x.sum()*y.sum()-x@y)/(n*(n-1))


def pressure(short, long, m):
    s = {k:v.mean() for k,v in short.items()}
    l = {k:v.mean() for k,v in long.items()}
    c = short
    bg = 2*(l["g"]-s["g"])-s["g2"]+independent_product(c["g"], c["g"])
    scale = 96*m**4
    res = c["F"]-c["f"]
    cov = s["gfres"]-independent_product(c["g"], res)
    proj = scale*(s["f"]-l["f"]-cov)
    total = scale*(s["F"]-l["F"])
    remaining = s["res_refl"]-independent_product(res, res)
    original = s["reflect"]-independent_product(c["F"], c["F"])
    # The same difference computed without a noisy reflected product.
    gain = 2*(s["fF"]-independent_product(c["f"],c["F"]))-s["f2"]+independent_product(c["f"],c["f"])
    assert abs(original-remaining-gain)<3e-13
    return dict(D=total, D_first=scale*(s["F1"]-l["F1"]), explained=proj, unresolved=total-proj,
                difference_in_f=scale*(s["f"]-l["f"]), g_correction=-scale*cov,
                B_g=bg, covered_variance=m**8*gain, residual_variance=m**8*remaining,
                original_variance=m**8*original, short_F=s["F"], long_F=l["F"])


def subset(d, mask):
    return {k:v[mask] for k,v in d.items()}


def error_bars(point, deletions):
    out = {}
    for key, v in point.items():
        components=[]
        for delete in deletions:
            n=len(delete)
            y=np.array([x[key] for x in delete])
            components.append((n,(n-1)/n*((y-y.mean())**2).sum()))
        var=sum(x[1] for x in components)
        denom=sum(x[1]**2/(x[0]-1) for x in components)
        df=var**2/denom if denom>0 else min(x[0]-1 for x in components)
        se=var**.5
        width=student.ppf(.975,df)*se
        out[key]=dict(value=float(v),se=float(se),df=float(df),working95=[float(v-width),float(v+width)])
    return out


def pressure_jack(short,long,m):
    p=pressure(short,long,m)
    ns,nl=len(short["F"]),len(long["F"])
    ds=[pressure(subset(short,np.arange(ns)!=i),long,m) for i in range(ns)]
    dl=[pressure(short,subset(long,np.arange(nl)!=i),m) for i in range(nl)]
    return error_bars(p,[ds,dl])


FLIPS = [[np.array(combo) for combo in combinations(range(3),k)] for k in (1,2,3)]
SIGNS = np.array([[(i>>j)&1 for j in range(3)] for i in range(8)])
WEIGHTS = np.array([1,3,3,1])


def sign_table(a):
    # The first arc suffices on the short circle. Independent cubic rotations of each copy.
    prod=a[:,:,0,10:13]*a[:,:,0,13:16]
    k=(prod<0).sum(-1)
    counts=np.stack([(k==n).mean(1) for n in range(4)],axis=1)
    return counts[:,SIGNS.sum(1)]/WEIGHTS[SIGNS.sum(1)]


def twist_basis(prod, idx, hist, unit):
    flipped = sum(1<<int(i) for i in idx)
    r=((prod<0)*np.array([1,2,4])).sum(-1)
    numer=prod[...,idx]/unit
    # All three entries reverse sign under the selected center action.
    return np.stack([.5*np.log(hist[r]/hist[r^flipped]), numer.mean(-1),
                     np.tanh(numer).mean(-1)],axis=-1)


def fit_twists(a):
    hist=sign_table(a).mean(0)
    total=a.shape[0]*a.shape[1]
    hist=(total*hist+.5)/(total+4)
    prod=a[:,:,0,10:13]*a[:,:,0,13:16]
    unit=np.sqrt((prod*prod).mean())
    models=[]
    for orbit in FLIPS:
        U=np.concatenate([twist_basis(prod,idx,hist,unit).reshape(-1,3) for idx in orbit])
        def loss(c):
            # Smooth, bounded, odd witness. Training risk alone selects its three coefficients.
            phi=4*np.tanh((U@c)/4)
            factor=np.exp(-phi)
            diff=-factor*(1-(phi/4)**2)
            prior=c-np.array([1.,0.,0.])
            return factor.mean()+.005*(prior@prior), (diff@U)/len(U)+.01*prior
        opt=minimize(loss, np.array([1.,0.,0.]),jac=True,method="BFGS",options={"gtol":1e-8})
        if np.linalg.norm(opt.jac)>1e-5:
            raise RuntimeError(f"center witness fit {opt.message}")
        models.append(opt.x)
    return hist,unit,models


def twist_moments(a, fit):
    hist,unit,models=fit
    prod=a[:,:,0,10:13]*a[:,:,0,13:16]
    out={"sign_probs":sign_table(a)}
    for k,orbit in enumerate(FLIPS):
        values=[np.exp(-4*np.tanh((twist_basis(prod,idx,hist,unit)@models[k])/4)).mean(1) for idx in orbit]
        out["a"+str(k+1)]=np.mean(values,axis=0)
    return out


def upper_purity(d, fit):
    hist=fit[0]
    def sign_weights(flipped):
        return np.sqrt(hist[np.arange(8)^flipped]/hist)
    sign=d["sign_probs"]
    upper_sign=1.
    for g in range(1,8):
        obs=sign @ sign_weights(g)
        upper_sign+=independent_product(obs,obs)
    upper=(1+sum(b*independent_product(d["a"+str(k)],d["a"+str(k)]) for k,b in ((1,3),(2,3),(3,1))))/8
    q0=(1+sum(b*d["a"+str(k)].mean() for k,b in ((1,3),(2,3),(3,1))))/8
    return dict(upper_winding=upper, upper_sign=upper_sign/8, neutral_weight_upper=q0,
                **{f"affinity_upper_{k}":d["a"+str(k)].mean() for k in [1,2,3]})


def twist_jack(a, fit):
    d=twist_moments(a,fit)
    n=a.shape[0]
    return error_bars(upper_purity(d,fit),[[upper_purity(subset(d,np.arange(n)!=i),fit) for i in range(n)]])


def analyze(tag):
    m,_,_,n,_,_,_=DESIGN[tag]
    short=np.stack([read(tag,1,i) for i in range(n)])
    long=np.stack([read(tag,2,i) for i in range(n)])
    train=np.array([training(i) for i in range(n)])
    fit=fit_model(short[train],long[train])
    twist=fit_twists(short[train])
    def audit(s,l):
        return pressure_jack(chain_moments(s,fit),chain_moments(l,fit),m)
    s,l=short[~train],long[~train]
    result=dict(training=np.flatnonzero(train).tolist(), validation=np.flatnonzero(~train).tolist(),
                features=FEATURES, fit={k:np.asarray(v).tolist() for k,v in fit.items()},
                twist_fit=dict(hist=twist[0].tolist(),scale=twist[1],weights=np.array(twist[2]).tolist()),
                main=audit(s,l), twist=twist_jack(s,twist))
    ids=np.flatnonzero(~train)
    for label,sel in [("hot_starts",ids%2==1),("cold_starts",ids%2==0),
                      ("long_burn",ids%4>=2),("short_burn",ids%4<2)]:
        if sel.sum()>=3:
            result[label]=dict(pressure=audit(s[sel],l[sel]),twist=twist_jack(s[sel],twist))
    for label,sl in [("early",slice(None,s.shape[1]//2)),("late",slice(s.shape[1]//2,None))]:
        result[label]=dict(pressure=audit(s[:,sl],l[:,sl]),twist=twist_jack(s[:,sl],twist))
    (OUT/f"{tag}_results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for group,key in [("main","D"),("main","explained"),("main","B_g"),("main","residual_variance"),("twist","upper_winding")]:
        row=result[group][key]
        print(f"{tag} {key} {row['value']:.7g} +- {row['se']:.4g}",flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("targets",choices=DESIGN,nargs="+")
    for target in ap.parse_args().targets:
        analyze(target)
