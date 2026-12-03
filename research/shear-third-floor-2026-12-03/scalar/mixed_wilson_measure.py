"""Generate or analyse the two independently tempered periodic Wilson seam paths."""
import argparse
import concurrent.futures
import gzip
import json
import math
import pathlib
import subprocess
import time

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.stats import t as student


ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "mixed_wilson_measure_data"


def run_batch(args):
    directory = DATA / args.batch
    directory.mkdir(parents=True, exist_ok=True)
    jobs = [(branch, i) for i in range(args.chains) for branch in range(2)]

    def one(job):
        branch, i = job
        target = directory / f"path{branch}-chain{i:02d}.txt.gz"
        if target.exists():
            raise FileExistsError(target)
        seed = args.seed + 104729 * i + 10000019 * branch
        cmd = [args.binary, args.L, args.T, args.beta, branch, args.windows,
               args.warm, args.measured, args.stride, seed, i % 2]
        if args.shift != 1:
            cmd.append(args.shift)
        start = time.monotonic()
        proc = subprocess.run(list(map(str, cmd)), capture_output=True, check=True)
        # mtime 0 makes the archive reproducible when the native RNG implementation matches.
        target.write_bytes(gzip.compress(proc.stdout, compresslevel=6, mtime=0))
        print(f"{target.name} {time.monotonic()-start:.1f}s", flush=True)

    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(one, jobs))


def load_chain(path):
    with gzip.open(path, "rt") as stream:
        tokens = stream.readline().split()[1:]
        meta = dict(zip(tokens[::2], tokens[1::2]))
        meta.setdefault("shift","1")  # all archives preceding two-step paths used one step
        stream.readline()
        a = np.loadtxt(stream)
    with gzip.open(path, "rt") as stream:
        last = stream.read().splitlines()[-1].split()[2:]
    swaps = np.array([[int(i) for i in x.split("/")] for x in last])
    k = int(meta["K"])
    return dict(meta=meta, score=a[:, 1:k+1], plaquette=a[:, k+1:k+3],
                labels=a[:, k+3:k+5].astype(int), swaps=swaps)


def bar(score, step=1):
    k = score.shape[-1]
    levels = list(range(0, k, step))
    if levels[-1] != k-1:
        levels.append(k-1)
    total = 0.
    overlaps = []
    influence = np.zeros(score.shape[:-1])
    for lower, upper in zip(levels[:-1], levels[1:]):
        dl = (upper-lower)/(k-1)
        g0, g1 = score[..., lower]*dl, score[..., upper]*dl
        f = brentq(lambda v: expit(g0-v).mean()-expit(v-g1).mean(),
                   min(g0.min(), g1.min())-40, max(g0.max(), g1.max())+40, xtol=3e-13)
        a, b = expit(g0-f), expit(f-g1)
        influence += (a-b)/((a*(1-a)).mean()+(b*(1-b)).mean())
        total += f
        overlaps.append(a.mean())
    return total, np.array(overlaps), influence


def estimate(logs):
    a, b = logs
    x = np.exp(a)
    xy = np.exp(a+b)
    return np.array([a, b, x, xy, 1-2*x+xy])


def round_trips(labels, k):
    # Only visits on recorded sweeps are available, giving a lower count.
    last = np.full(k, -1)
    changes = np.zeros(k, dtype=int)
    for row in labels:
        for endpoint, label in enumerate(row):
            if last[label] != -1 and last[label] != endpoint:
                changes[label] += 1
            last[label] = endpoint
    return changes//2


def influence_se(infl, stride):
    r,n = infl.shape
    whole = infl.mean(axis=1).std(ddof=1)/math.sqrt(r) if r>1 else 0.
    options = [whole]
    for width in (512,1024,2048):
        length = max(1,width//stride)
        number = n//length
        if number>=3:
            blocks = infl[:,:number*length].reshape(-1,length).mean(axis=1)
            options.append(blocks.std(ddof=1)/math.sqrt(len(blocks)))
    return max(options)


def path_summary(chains):
    score = np.stack([c["score"] for c in chains])
    plaq = np.stack([c["plaquette"] for c in chains])
    r, n, k = score.shape
    f, overlap, infl = bar(score)
    stride = int(chains[0]["meta"]["stride"])
    flags = np.array([int(c["meta"]["hot"]) for c in chains])
    chain_f = np.array([bar(s)[0] for s in score])
    skip_f, _, skip_infl = bar(score, 2)
    direct_f, direct_overlap, _ = bar(score,k-1)
    loo = np.array([bar(np.delete(score, j, axis=0))[0] for j in range(r)])
    jk_se = np.sqrt((r-1) * ((loo-loo.mean())**2).mean())
    blocked = {}
    for length in (8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096):
        number = n // length
        if number < 3:
            continue
        blocks = infl[:, :number*length].reshape(-1, length).mean(axis=-1)
        blocked[length*stride] = float(blocks.std(ddof=1)/math.sqrt(len(blocks)))
    # Conservative working SE across full-chain jackknife and three preselected blocks.
    compare = [v for length, v in blocked.items() if length in (512,1024,2048)]
    working_se = max([jk_se]+compare)
    rough_independent = infl.std(ddof=1) / math.sqrt(r*n)
    common = np.sum([c["swaps"] for c in chains], axis=0)
    trips = np.stack([round_trips(c["labels"],k) for c in chains])
    lots = {label: np.array([c["batch"]==label for c in chains]) for label in dict.fromkeys(c["batch"] for c in chains)}
    starts = {name:bar(score[flags==flag]) for name,flag in (("cold",0),("hot",1)) if np.any(flags==flag)}
    halves = [bar(score[:,:n//2]),bar(score[:,n//2:])]
    entries = [dict(seed=int(c["meta"]["seed"]),start=("hot" if int(c["meta"]["hot"]) else "cold"),
                    batch=c["batch"],log_ratio=float(x),plaquettes=list(c["plaquette"].mean(axis=0)),
                    recorded_round_trips=int(rt.sum())) for c, x, rt in zip(chains,chain_f,trips)]
    l, shift = (int(chains[0]["meta"][key]) for key in ("L","shift"))
    return dict(L=l, T=int(chains[0]["meta"]["T"]), shift=shift, shift_order=l//math.gcd(l,shift),
                beta=float(chains[0]["meta"]["beta"]), log_ratio=f,
                se_full_chain=float(jk_se),se_working=float(working_se),
                se_by_block_sweeps=blocked,stat_inefficiency_in_saved_rows=float((working_se/rough_independent)**2),
                adjacent_overlap=list(overlap),skip_one_ratio=skip_f,
                direct_endpoint_overlap=float(direct_overlap[0]),direct_endpoint_log_ratio=float(direct_f),
                paired_primary_skip_log_se=float(influence_se(infl-skip_infl, stride)),
                mean_swap_acceptance=list(common[:,0]/common[:,1]),
                min_trips_per_label=int(trips.min()),max_trips_per_label=int(trips.max()),
                plaquettes=list(plaq.mean(axis=(0,1))),se_plaquettes=list(plaq.mean(axis=1).std(ddof=1,axis=0)/np.sqrt(r)),
                hot_cold={name:v[0] for name,v in starts.items()},
                se_hot_cold={name:float(influence_se(v[2],stride)) for name,v in starts.items()},
                temporal_half=[v[0] for v in halves],
                batches={name:bar(score[mask])[0] for name,mask in lots.items()}, per_chain=entries)


def related(a, b, count):
    values = estimate([a["log_ratio"], b["log_ratio"]])
    _, _, x, xy, d = values
    gradient = np.array([[1,0],[0,1],[x,0],[xy,xy],[-2*x+xy,xy]])
    se = np.array([a["se_working"],b["se_working"]])
    covariance = (gradient*se**2)@gradient.T
    errors = np.sqrt(np.diag(covariance))
    tcrit = student.ppf(.975, count-1)
    connected = xy-x*x
    connected_se = np.linalg.norm(np.array([xy-2*x*x,xy])*se)
    projection = {}
    order = a.get("shift_order",a["L"])
    if order in (2,3):
        factor = 2. if order==2 else 1.5
        prob = d/factor**2
        q00 = 1-2*(1-x)/factor+prob
        grad_q00 = np.array([2*x/factor,0.])+gradient[-1]/factor**2
        grad_scaled = gradient[-1]/q00 - d*grad_q00/q00**2
        scaled_error = float(np.linalg.norm(grad_scaled*se))
        projection = dict(p_xy_nonzero=float(prob),se_p_xy_nonzero=float(errors[-1]/factor**2),
                          t95_p_xy_nonzero=list(prob+tcrit*np.array([-errors[-1],errors[-1]])/factor**2),
                          p_x_nonzero=float((1-x)/factor),se_p_x_nonzero=float(errors[2]/factor),
                          p_xy_zero=float(q00),se_p_xy_zero=float(np.linalg.norm(grad_q00*se)),
                          D_over_p_xy_zero=float(d/q00),se_D_over_p_xy_zero=scaled_error,
                          t95_D_over_p_xy_zero=list(d/q00+tcrit*scaled_error*np.array([-1,1])))
        projection["momentum_projection"] = "A zero component means exp(i*shift*p_i)=1 for the measured translation."
    d_starts, d_starts_se = {}, {}
    for key in a["hot_cold"]:
        _,_,xg,xyg,dg = estimate([a["hot_cold"][key],b["hot_cold"][key]])
        d_starts[key] = dg
        d_starts_se[key] = float(np.hypot((xyg-2*xg)*a["se_hot_cold"][key],xyg*b["se_hot_cold"][key]))
    return dict(order=["log_Zaxis_Z0","log_Zdiag_Zaxis","R_axis","R_diag","D"],
                values=list(values),se=list(errors),covariance=covariance.tolist(),
                t95=[list(v+tcrit*np.array([-e,e])) for v,e in zip(values,errors)],
                full_chain_se_D=float(np.linalg.norm(gradient[-1]*[a["se_full_chain"],b["se_full_chain"]])),
                connected_mixed=float(connected),se_connected_mixed=float(connected_se),
                t95_connected_mixed=list(connected+tcrit*np.array([-connected_se,connected_se])),
                axis_endpoint_plaquette_discrepancy=a["plaquettes"][1]-b["plaquettes"][0],
                se_axis_endpoint_plaquette_discrepancy=float(np.hypot(a["se_plaquettes"][1],b["se_plaquettes"][0])),
                D_hot_cold=d_starts, D_start_se=d_starts_se,
                D_temporal_halves=[estimate([x,y])[-1] for x,y in zip(a["temporal_half"],b["temporal_half"])],
                D_per_batch={s:estimate([a["batches"][s],b["batches"][s]])[-1] for s in a["batches"]},
                D_skip_one=float(estimate([a["skip_one_ratio"],b["skip_one_ratio"]])[-1]),**projection)


def contrast(args):
    values = [json.loads((DATA/name).read_text()) for name in args.summaries]
    geometries = [(v["paths"][0]["L"],v["paths"][0]["T"],v["paths"][0]["beta"]) for v in values]
    (l0,t0,b0),(l1,t1,b1) = geometries
    shifts = [v["paths"][0].get("shift",1) for v in values]
    if l0!=l1 or b0!=b1 or t0==t1 or shifts[0]!=shifts[1]:
        raise ValueError("same space, shift and bare coupling, distinct temporal sizes required")
    seeds = [[x["seed"] for p in v["paths"] for x in p["per_chain"]] for v in values]
    if set(seeds[0]) & set(seeds[1]):
        raise ValueError("independent temporal samples required")
    v0,v1 = (v["result"] for v in values)
    diff = v0["values"][-1]-v1["values"][-1]
    error = np.hypot(v0["se"][-1],v1["se"][-1])
    df = min(len(p["per_chain"]) for v in values for p in v["paths"])-1
    out = dict(first_T=t0,second_T=t1,D_difference=diff,se=float(error),degrees=df,
               t95=list(diff+student.ppf(.975,df)*error*np.array([-1,1])),shift=shifts[0])
    order = l0//math.gcd(l0,shifts[0])
    if order in (2,3):
        scale = .25 if order==2 else 4/9
        out["P_joint_difference"] = diff*scale
        out["se_P_joint_difference"] = float(error*scale)
        if t0 < t1:
            u0,u1 = (v["D_over_p_xy_zero"] for v in (v0,v1))
            lwr,upp = v0["t95_D_over_p_xy_zero"][0],v1["t95_D_over_p_xy_zero"][1]
            s0,s1 = (v["se_D_over_p_xy_zero"] for v in (v0,v1))
            k = t1-t0
            out.update(k_steps=k,threshold_aE=1.,threshold_k_aE=1.)
            if u0>0 and u1>0:
                ratio = u1/u0
                ratio_se = np.hypot(s1/u0,u1*s0/u0**2)
                out.update(sector_step_ratio=ratio,se_sector_step_ratio=float(ratio_se),
                           m_lower_one_point_upper=math.exp(k)*ratio,
                           mean_aE_point_lower=-math.log(ratio)/k,
                           m_k_aE_one_point_upper=math.exp(1)*ratio)
            if u0>0:
                out.update(raw_sector_ratio=u1/u0,se_raw_sector_ratio=float(np.hypot(s1/u0,u1*s0/u0**2)))
            if lwr>0 and upp>0:
                bound = upp/lwr
                out.update(bonferroni_upper_sector_ratio=bound,
                           m_lower_one_working_upper=math.exp(k)*bound,
                           mean_aE_working_lower=-math.log(bound)/k,
                           m_k_aE_one_working_upper=math.exp(1)*bound)
    print(json.dumps(out,indent=2))
    if args.save:
        (DATA/args.save).write_text(json.dumps(out,indent=2)+"\n")


def analyse(args):
    paths = []
    for branch in range(2):
        chains = []
        for name in args.batch:
            for file in sorted((DATA/name).glob(f"path{branch}-chain*.txt.gz")):
                chain = load_chain(file)
                chain["batch"] = name
                chains.append(chain)
        assert len(chains) >= 2
        paths.append(chains)
    flat = paths[0]+paths[1]
    assert len({c["meta"]["seed"] for c in flat}) == len(flat)
    assert len(paths[0]) == len(paths[1])
    assert len({tuple(c["meta"][name] for name in ("L","T","beta","K","measured","stride","shift")) for c in flat}) == 1
    assert len({c["score"].shape for c in flat}) == 1
    assert all(c["score"].shape[0] == int(c["meta"]["measured"])//int(c["meta"]["stride"]) for c in flat)
    summary = [path_summary(chains) for chains in paths]
    combined = related(*summary, len(paths[0]))
    output = dict(batches=args.batch,paths=summary,result=combined)
    if args.save:
        (DATA/args.save).write_text(json.dumps(output,indent=2)+"\n")
    print(json.dumps(combined,indent=2))
    for i, s in enumerate(summary):
        print("path",i,"full-chain and block SE",s["se_full_chain"],s["se_by_block_sweeps"],
              "swap range", min(s["mean_swap_acceptance"]),max(s["mean_swap_acceptance"]),
              "overlap",min(s["adjacent_overlap"]),max(s["adjacent_overlap"]),
              "trips/label",s["min_trips_per_label"],s["max_trips_per_label"])


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)
    r = sub.add_parser("run")
    r.add_argument("batch")
    r.add_argument("--binary", default="/tmp/ym-mixed-measure")
    for key, default in [("L",3),("T",3),("windows",9),("warm",256),("measured",1200),
                         ("stride",2),("chains",4),("workers",8),("seed",6418081),("shift",1)]:
        r.add_argument("--"+key,type=int,default=default)
    r.add_argument("--beta",type=float,default=2.3)
    a = sub.add_parser("analyse")
    a.add_argument("batch",nargs="+")
    a.add_argument("--save",help="output JSON name under the raw data directory")
    sub.add_parser("check")
    c = sub.add_parser("contrast")
    c.add_argument("summaries",nargs=2,help="summary JSON names under the data directory")
    c.add_argument("--save")
    args = parser.parse_args()
    if args.mode == "run":
        run_batch(args)
    elif args.mode == "check":
        # A two-atom exponential family, with exact rational occupancy for all windows.
        g = np.zeros((30,3))
        for j, weights in enumerate((15,20,24)):
            g[:weights,j] = math.log(4)
        for step in (1,2):
            assert abs(bar(g,step)[0]-math.log(5/2)) < 1e-12
            assert abs(bar(np.zeros_like(g),step)[0]) < 1e-12
        print("Bennett sign, alternate windows and Haar-zero scores passed")
    elif args.mode == "contrast":
        contrast(args)
    else:
        analyse(args)


if __name__ == "__main__":
    main()
