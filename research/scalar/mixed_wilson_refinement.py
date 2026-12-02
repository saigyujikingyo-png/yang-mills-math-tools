"""All-window free-energy cross-check and a calibrated, independent coarse/fine contrast."""
import argparse
import json
import math

import numpy as np
from scipy.special import softmax
from scipy.stats import t as student

from scalar.mixed_wilson_measure import DATA, bar, estimate, influence_se, load_chain
from scalar.mixed_scale_calibration import endpoint_adjustment


def score_hessian(scores, lambdas, free, weights=None):
    k = len(lambdas)
    sum_p = np.zeros(k)
    sum_pp = np.zeros((k,k))
    for start in range(0,len(scores),8192):
        segment = slice(start,start+8192)
        p = softmax(scores[segment,None]*lambdas-free,axis=1)
        wp = p if weights is None else p*weights[segment,None]
        sum_p += wp.sum(axis=0)
        sum_pp += p.T@wp
    total = len(scores) if weights is None else weights.sum()
    residual = sum_p[1:]/total-1/k
    hessian = (np.diag(sum_p)-sum_pp)[1:,1:]/total
    return residual, hessian


def multistate(score):
    """Equal-count biased sampling, fitted to every observed score without binning."""
    k = score.shape[-1]
    d = score.ravel()
    levels = np.arange(k)/(k-1)
    free = np.zeros(k)
    # A histogram initializes Newton. Its approximate values never enter the final score.
    cell = np.rint((d-d.min())/.2).astype(int)
    n = np.bincount(cell)
    used = n>0
    centers = np.bincount(cell,weights=d)[used]/n[used]
    # Integrating the mean score is only a starting guess for the exact likelihood equations.
    means = score.reshape(-1,k).mean(axis=0)
    free[1:] = np.cumsum((means[1:]+means[:-1])/(2*(k-1)))
    for values, counts in ((centers,n[used]),(d,None)):
        for _ in range(12):
            residual, hessian = score_hessian(values,levels,free,counts)
            delta = np.linalg.solve(hessian,residual)
            free[1:] += delta
            if np.max(np.abs(delta))<1e-10:
                break
        else:
            raise ArithmeticError("all-window equations did not converge")
    response = np.linalg.solve(hessian,np.eye(k-1)[-1])
    influence = np.empty_like(d)
    for start in range(0,len(d),8192):
        segment = slice(start,start+8192)
        p = softmax(d[segment,None]*levels-free,axis=1)
        influence[segment]=(p[:,1:]-1/k)@response
    return free[-1], influence.reshape(score.shape).mean(axis=-1), float(abs(residual).max())


def all_windows(args):
    fits = []
    halves = []
    for branch in range(2):
        chains = [load_chain(p) for lot in args.batches
                  for p in sorted((DATA/lot).glob(f"path{branch}-chain*.txt.gz"))]
        values = np.stack([c["score"] for c in chains])
        stride = int(chains[0]["meta"]["stride"])
        adj, _, i_adj = bar(values)
        f, infl, residual = multistate(values)
        split = values.shape[1]//2
        if not split:
            raise ValueError("at least two saved sweeps per chain are needed for a paired half check")
        halves.append((bar(values[:,:split]),bar(values[:,-split:]),stride))
        fits.append(dict(value=f,se=influence_se(infl,stride),adjacent=adj,
                         paired_se_difference=influence_se(infl-i_adj,stride),residual=residual,
                         n_chains=len(chains)))
    a,b = fits
    central = estimate([a["value"],b["value"]])
    _, _, x, xy, mixed = central
    err = math.hypot((xy-2*x)*a["se"],xy*b["se"])
    early,late = (estimate([branch[j][0] for branch in halves]) for j in (0,1))
    g_early,g_late = ([v[3]-2*v[2],v[3]] for v in (early,late))
    errors_halves = [influence_se(g_late[i]*second[2]-g_early[i]*first[2],stride)
                     for i,(first,second,stride) in enumerate(halves)]
    out = dict(batches=args.batches,paths=fits,values=central.tolist(),se_D=err,
               adjacent_late_minus_early_D=float(late[-1]-early[-1]),
               paired_se_adjacent_late_minus_early_D=float(np.linalg.norm(errors_halves)),
               t95_D=list(mixed+student.ppf(.975,min(z["n_chains"] for z in fits)-1)*err*np.array([-1,1])))
    print(json.dumps(out,indent=2))
    if args.save:
        (DATA/args.save).write_text(json.dumps(out,indent=2)+"\n")


def matched(args):
    coarse,fine = [json.loads((DATA/name).read_text()) for name in (args.coarse,args.fine)]
    ca,fa = (v["paths"][0] for v in (coarse,fine))
    if (fa["L"],fa["T"],fa.get("shift",1)) != tuple(2*z for z in (ca["L"],ca["T"],ca.get("shift",1))):
        raise ValueError("space, time and translation must all double")
    if (ca["beta"],fa["beta"])!=(2.299188,2.510363):
        raise ValueError("expected central values of the Nt=4,8 thermal calibration")
    seeds=[{c["seed"] for p in v["paths"] for c in p["per_chain"]} for v in (coarse,fine)]
    if seeds[0]&seeds[1]:
        raise ValueError("independent coarse and fine streams required")
    values=[v["result"] for v in (coarse,fine)]
    df=min(len(p["per_chain"]) for v in (coarse,fine) for p in v["paths"])-1
    delta=values[1]["values"][-1]-values[0]["values"][-1]
    err=math.hypot(values[0]["se"][-1],values[1]["se"][-1])
    faces=6*fa["T"]*fa["L"]**3
    slopes=[faces*(p["plaquettes"][1]-p["plaquettes"][0]) for p in fine["paths"]]
    _,_,rx,rxy,_=values[1]["values"]
    ddbeta=(rxy-2*rx)*slopes[0]+rxy*slopes[1]
    endpoint_checks=[]
    for branch in range(2):
        chains=[load_chain(p) for lot in fine["batches"] for p in sorted((DATA/lot).glob(f"path{branch}-chain*.txt.gz"))]
        scores=np.stack([c["score"] for c in chains])
        plaq=np.stack([c["plaquette"] for c in chains])
        stride=int(chains[0]["meta"]["stride"])
        _,_,base_influence=bar(scores)
        endpoint_checks.append((base_influence,plaq,stride))
    corrections={}
    for dbeta in (-.000071,.000071):
        changes=[endpoint_adjustment(plaq,faces,dbeta) for _,plaq,_ in endpoint_checks]
        adjusted=estimate([p["log_ratio"]+change[0] for p,change in zip(fine["paths"],changes)])
        new_grad=[adjusted[3]-2*adjusted[2],adjusted[3]]
        base_grad=[rxy-2*rx,rxy]
        err_change=[]
        for j,(base_influence,_,stride) in enumerate(endpoint_checks):
            diff_influence=(new_grad[j]-base_grad[j])*base_influence + new_grad[j]*changes[j][1]
            err_change.append(influence_se(diff_influence,stride))
        corrections[str(dbeta)]=dict(change_D=float(adjusted[-1]-values[1]["values"][-1]),
                                     paired_se=float(np.linalg.norm(err_change)),
                                     min_relative_ess=float(min(min(change[3]) for change in changes)))
    out=dict(coarse=args.coarse,fine=args.fine,tc_times_spatial_period=ca["L"]/4,
             tc_times_shift=ca.get("shift",1)/4,tc_times_time_period=ca["T"]/4,
             D_fine_minus_coarse=delta,se_D_difference=err,
             t95_difference=list(delta+student.ppf(.975,df)*err*np.array([-1,1])),df=df,
             fine_dD_dbeta=float(ddbeta),fine_local_D_from_beta=float(abs(ddbeta)*.000071),
             coarse_local_D_from_beta=values[0].get("local_D_uncertainty_from_beta"),fine_beta_endpoints=corrections)
    print(json.dumps(out,indent=2))
    if args.save:
        (DATA/args.save).write_text(json.dumps(out,indent=2)+"\n")


def sector_bound(args):
    short,long = [json.loads((DATA/name).read_text()) for name in (args.short,args.long)]
    geo=[v["paths"][0] for v in (short,long)]
    if (geo[0]["L"],geo[0]["beta"],geo[0].get("shift",1)) != (
            geo[1]["L"],geo[1]["beta"],geo[1].get("shift",1)) or geo[0]["T"]>=geo[1]["T"]:
        raise ValueError("same spatial dynamics and ordered thermal periods required")
    factor={2:2.,3:1.5}[geo[0]["L"]//math.gcd(geo[0]["L"],geo[0].get("shift",1))]
    df=[min(len(p["per_chain"]) for p in v["paths"])-1 for v in (short,long)]
    u0,u1=[v["result"]["D_over_p_xy_zero"] for v in (short,long)]
    s0,s1=[v["result"]["se_D_over_p_xy_zero"] for v in (short,long)]
    # Use three one-sided intervals together before taking the smaller long-time upper.
    crit0,crit1=[student.ppf(1-.05/3,d) for d in df]
    low_short=u0-crit0*s0
    low_axis=math.exp(geo[1]["log_ratio"]-crit1*geo[1]["se_working"])
    upper_p=(1-low_axis)/factor
    upper_direct=u1+crit1*s1
    out=dict(short=args.short,long=args.long,individual_one_sided_coverage=1-.05/3,
             low_short=low_short,low_axis=low_axis,upper_p=upper_p,upper_direct=upper_direct)
    if 0<=upper_p<.5 and low_short>0 and upper_direct>0:
        upper_physical=factor**2*upper_p/(1-upper_p)
        upper_ratio=min(upper_direct,upper_physical)/low_short
        out.update(upper_U_from_axis=upper_physical,upper_ratio=upper_ratio,
                   max_low_fraction_at_DeltaP_E_one=min(1.,math.e*upper_ratio),
                   mean_DeltaP_E_lower=max(0.,-math.log(upper_ratio)))
    print(json.dumps(out,indent=2))
    if args.save:
        (DATA/args.save).write_text(json.dumps(out,indent=2)+"\n")


def main():
    parser=argparse.ArgumentParser()
    sub=parser.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("all-windows")
    a.add_argument("batches",nargs="+")
    a.add_argument("--save")
    m=sub.add_parser("match")
    m.add_argument("coarse")
    m.add_argument("fine")
    m.add_argument("--save")
    b=sub.add_parser("sector-bound")
    b.add_argument("short")
    b.add_argument("long")
    b.add_argument("--save")
    sub.add_parser("check")
    args=parser.parse_args()
    if args.mode=="all-windows":
        all_windows(args)
    elif args.mode=="match":
        matched(args)
    elif args.mode=="sector-bound":
        sector_bound(args)
    else:
        # Exact tilted atom weights of 1,2,4 against an atom of constant weight 1.
        s=np.zeros((2,30,3))
        for j,n in enumerate((15,20,24)):
            s[:,:n,j]=math.log(4)
        f,infl,resid=multistate(s)
        assert abs(f-math.log(2.5))<1e-12 and abs(infl.mean())<1e-12 and resid<1e-12
        print("all-window ratio and score equations passed")


if __name__=="__main__":
    main()
