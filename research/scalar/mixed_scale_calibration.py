"""Adjust both Wilson seam endpoints to a nearby calibration coupling.

The original Bennett scores and both endpoint plaquette sums are measured on
the same tempering ladder. Their influence functions and delete-one estimates
are combined before estimating any error.
"""

import json
from math import log

import numpy as np
from scipy.special import logsumexp

from .mixed_wilson_measure import DATA, bar, estimate, influence_se, load_chain, related


def endpoint_adjustment(plaquette, faces, delta):
    logw = delta*faces*plaquette
    sample_axes = tuple(range(plaquette.ndim-1))
    logs = logsumexp(logw,axis=sample_axes)-log(plaquette.size//2)
    weight = np.exp(logw-logs)
    shift = logs[1]-logs[0]
    influence = weight[...,1]-weight[...,0]
    mean = (weight*plaquette).mean(axis=sample_axes)
    fraction = 1/np.mean(weight**2,axis=sample_axes)
    return shift, influence, mean, fraction


def calibrated_path(chains, target):
    score = np.stack([c["score"] for c in chains])
    plaquette = np.stack([c["plaquette"] for c in chains])
    r, n, _ = score.shape
    meta = chains[0]["meta"]
    side, times, stride = (int(meta[key]) for key in ("L","T","stride"))
    source = float(meta["beta"])
    faces = 6*side**3*times
    delta = target-source
    seeds = [int(c["meta"]["seed"]) for c in chains]
    if len(set(seeds)) != r:
        raise ValueError("Repeated chain seed")
    if any(any(c["meta"][k]!=meta[k] for k in ("L","T","K","beta","stride","measured","branch"))
           for c in chains):
        raise ValueError("Incompatible ensembles")

    def fit(scores, plaques, skip=1):
        original, _, original_influence = bar(scores,skip)
        adjustment, addition, _, _ = endpoint_adjustment(plaques,faces,delta)
        return original+adjustment, original_influence+addition

    base, _, original_influence = bar(score)
    change, addition, averages, fraction = endpoint_adjustment(plaquette,faces,delta)
    value = base+change
    influence = original_influence+addition
    indices = np.arange(r)
    deletes = np.array([fit(score[indices!=i],plaquette[indices!=i])[0] for i in indices])
    jack = np.sqrt((r-1)*np.mean((deletes-deletes.mean())**2))
    block_errors = {}
    for sweeps in (512,1024,2048):
        length = sweeps//stride
        number = n//length
        if number >= 3:
            blocks = influence[:,:number*length].reshape(-1,length).mean(axis=1)
            block_errors[str(sweeps)] = blocks.std(ddof=1)/np.sqrt(blocks.size)
    batches = np.array([c["batch"] for c in chains])
    hot = np.array([int(c["meta"]["hot"]) for c in chains])
    start = {name:fit(score[hot==flag],plaquette[hot==flag])
             for name, flag in (("hot",1),("cold",0)) if np.any(hot==flag)}
    entries = [dict(seed=seed,batch=str(batches[i]),
                    start="hot" if hot[i] else "cold",
                    log_ratio=float(fit(score[i],plaquette[i])[0]))
               for i,seed in enumerate(seeds)]
    weights = np.exp(delta*faces*plaquette-logsumexp(delta*faces*plaquette,axis=(0,1))
                     +log(r*n))
    errors = [influence_se(weights[...,i]*(plaquette[...,i]-averages[i]),stride)
              for i in (0,1)]
    answer = dict(L=side,T=times,beta=target,shift=1,source_beta=source,faces=faces,
                  log_ratio=value,source_log_ratio=base,change=change,
                  se_change=influence_se(addition,stride),endpoint_weight_ess_fraction=list(fraction),
                  derivative_log_ratio=faces*(averages[1]-averages[0]),
                  se_full_chain=jack,se_working=max(jack,*block_errors.values()),
                  se_by_block_sweeps=block_errors,plaquettes=list(averages),
                  se_plaquettes=errors,per_chain=entries,
                  hot_cold={key:v[0] for key,v in start.items()},
                  se_hot_cold={key:influence_se(v[1],stride) for key,v in start.items()},
                  batches={name:fit(score[batches==name],plaquette[batches==name])[0]
                           for name in dict.fromkeys(batches)},
                  temporal_half=[fit(score[:,s],plaquette[:,s])[0]
                                 for s in (slice(None,n//2),slice(n//2,None))],
                  skip_one_ratio=fit(score,plaquette,2)[0])
    return answer, original_influence, influence, stride


def calibration_summary(times, target=2.299188, beta_uncertainty=.000061):
    names = {2:("t2",),3:("primary","replicate")}[times]
    collected = []
    for branch in (0,1):
        chains = []
        for name in names:
            for path in sorted((DATA/name).glob(f"path{branch}-chain*.txt.gz")):
                chain = load_chain(path)
                chain["batch"] = name
                chains.append(chain)
        collected.append(calibrated_path(chains,target))
    paths = [part[0] for part in collected]
    old = estimate([x["source_log_ratio"] for x in paths])
    output = related(*paths,len(paths[0]["per_chain"]))
    new = output["values"]
    grad_old = [old[3]-2*old[2],old[3]]
    grad_new = [new[3]-2*new[2],new[3]]
    paired = [influence_se(grad_new[i]*part[2]-grad_old[i]*part[1],part[3])
              for i,part in enumerate(collected)]
    slope = sum(g*p["derivative_log_ratio"] for g,p in zip(grad_new,paths))
    output.update(source_D=old[4],paired_change_D=new[4]-old[4],
                  paired_linearized_se_change_D=float(np.linalg.norm(paired)),
                  dD_dBeta=slope,calibration_beta_uncertainty=beta_uncertainty,
                  local_D_uncertainty_from_beta=abs(slope)*beta_uncertainty)
    record = dict(batches=list(names),paths=paths,result=output)
    (DATA/f"calibrated-t{times}.json").write_text(json.dumps(record,indent=2)+"\n")
    print(f"3^3 x {times}, beta={target}: D={new[4]:.8f} ± {output['se'][-1]:.8f}, "
          f"paired shift={new[4]-old[4]:+.8f} ± {np.linalg.norm(paired):.8f}, "
          f"calibration contribution={abs(slope)*beta_uncertainty:.8f}, "
          f"min endpoint weight fraction={min(min(p['endpoint_weight_ess_fraction']) for p in paths):.8f}")


def self_check():
    # At beta=log 2 the endpoint spectra {0,1} and {0,2} have probabilities
    # (1,2)/3 and (1,4)/5. Their partition functions are 3 and 5.
    plaquette = np.column_stack([np.repeat([0.,1.],[5,10]),np.repeat([0.,2.],[3,12])])
    for delta in (-.16,0.,.08):
        change, addition, _, fraction = endpoint_adjustment(plaquette,1,delta)
        beta = np.log(2.)+delta
        actual = np.log((1+np.exp(2*beta))/(1+np.exp(beta)))
        np.testing.assert_allclose(np.log(5/3)+change,actual,atol=1e-14)
        assert abs(np.mean(addition)) < 1e-14 and np.all(fraction <= 1+1e-14)


if __name__ == "__main__":
    self_check()
    for temporal_size in (2,3):
        calibration_summary(temporal_size)
