"""Run and analyse the 4+8 versus 6+6 ordinary Wilson curvature measurement."""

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
from scipy.special import expit, logsumexp
from scipy.stats import t as student

if __package__:
    from .mixed_wilson_measure import bar, load_chain, round_trips
else:
    from mixed_wilson_measure import bar, load_chain, round_trips


DATA = pathlib.Path(__file__).resolve().parent / "mixed_center_curvature_data"


def exact_sign_check():
    """Enumerate all 2^12 states of a temporal Ising analogue of the two pairings."""
    encoded=np.arange(1<<12)[:,None]
    spins=2*((encoded>>np.arange(12))&1)-1
    old=np.array([1,2,3,0,5,6,7,8,9,10,11,4])
    joined=np.array([1,8,3,4,5,6,7,2,9,10,11,0])
    for coupling in (0.,0.57,0.91):
        first=coupling*(spins*spins[:,old]).sum(axis=1)
        last=coupling*(spins*spins[:,joined]).sum(axis=1)
        score=last-first
        fraction=1/8
        forward=0.
        for j in range(8):
            a=first+j*fraction*score
            b=a+fraction*score
            pa=np.exp(a-logsumexp(a))
            pb=np.exp(b-logsumexp(b))
            root=brentq(lambda f:pa@expit(fraction*score-f)-pb@expit(f-fraction*score),-20.,20.)
            np.testing.assert_allclose(root,logsumexp(b)-logsumexp(a),atol=1e-13)
            forward+=root
        q=np.tanh(coupling)
        analytic=np.log1p(q**4)+np.log1p(q**8)-2*np.log1p(q**6)
        np.testing.assert_allclose(-forward,analytic,atol=2e-13)
    print(f"Exact 4096-state BAR orientation and closed circle trace checks passed, c0(0.91)={analytic:.9f}")


def run(args):
    directory = DATA / args.batch
    directory.mkdir(parents=True, exist_ok=True)

    def sample(index):
        target = directory / f"chain{index:02d}.txt.gz"
        if target.exists():
            raise FileExistsError(target)
        seed = args.seed + index*104729
        command = [args.binary, args.L, args.beta, args.windows, args.warm, args.measured,
                   args.stride, seed, index % 2, args.over]
        if args.threads:
            command.append(args.threads)
        start = time.monotonic()
        result = subprocess.run(list(map(str, command)), check=True, capture_output=True)
        target.write_bytes(gzip.compress(result.stdout, compresslevel=6, mtime=0))
        print(f"{target.name}: {time.monotonic()-start:.2f} s", flush=True)

    with concurrent.futures.ThreadPoolExecutor(args.workers) as executor:
        list(executor.map(sample, range(args.chains)))


def analyze(args):
    paths = [file for batch in args.batches for file in sorted((DATA / batch).glob("chain*.txt.gz"))]
    if len(paths) < 2:
        raise ValueError("At least two independent ladders are needed")
    chains = [load_chain(p) for p in paths]
    keys = ["L", "beta", "K", "measured", "stride", "over"]
    if len({tuple(c["meta"][k] for k in keys) for c in chains}) != 1:
        raise ValueError("Ladder parameters must agree")
    if len({c["meta"]["seed"] for c in chains}) != len(chains):
        raise ValueError("Duplicate chain seeds")
    score = np.stack([c["score"] for c in chains])
    flags = np.array([int(c["meta"]["hot"]) for c in chains])
    count, rows, windows = score.shape
    stride = int(chains[0]["meta"]["stride"])
    # The sampler goes from 4+8 to 6+6. The requested c0 has the opposite sign.
    fwd, overlap, influence = bar(score)
    skip, overlap_skip, skip_infl = bar(score,step=2)
    loo = -np.array([bar(np.delete(score,i,axis=0))[0] for i in range(count)])
    jk = math.sqrt((count-1) * np.mean((loo-loo.mean())**2))
    block_se = {}
    for sweeps in (16,32,64,128,256,512,1024,2048):
        size = max(1,sweeps//stride)
        m = rows//size
        if m >= 3:
            means = influence[:,:m*size].reshape(count*m,size).mean(axis=-1)
            block_se[sweeps] = float(means.std(ddof=1)/math.sqrt(len(means)))
    working = max([jk]+list(block_se.values()))
    ind = np.sum([c["swaps"] for c in chains],axis=0)
    swap_rate = np.divide(ind[:,0],ind[:,1],out=np.zeros(windows-1),where=ind[:,1]>0)
    trips = np.stack([round_trips(c["labels"],windows) for c in chains])
    all_sweep=[]
    for path in paths:
        with gzip.open(path,"rt") as file:
            counts=next((line.split()[2:] for line in file if line.startswith("# all_sweep_end_crossings")),None)
        if counts is not None:
            all_sweep.append([int(value) for value in counts])
    per_chain = [-bar(s)[0] for s in score]
    halves = [-bar(part)[0] for part in (score[:,:rows//2],score[:,rows//2:])]
    ladder_halves=np.array([[-bar(part)[0] for part in (s[:rows//2],s[rows//2:])] for s in score])
    differences = ladder_halves[:,0]-ladder_halves[:,1]
    skip_difference_se = float((influence-skip_infl).mean(1).std(ddof=1)/math.sqrt(count))
    names=np.array([path.parent.name for path in paths])
    batch_values={name:float(-bar(score[names==name])[0]) for name in dict.fromkeys(names)}
    simpson={}
    for spacing in (1,2):
        means=score.mean(axis=(0,1))[::spacing]
        if (len(means)-1)*spacing==windows-1 and len(means)%2==1:
            value=means[0]+means[-1]+4*means[1:-1:2].sum()+2*means[2:-1:2].sum()
            simpson[str(spacing)]=float(-value/(3*(len(means)-1)))
    level = float(student.ppf(.975,count-1))
    parameters={k:chains[0]["meta"][k] for k in keys}
    parameters["warmup_sweeps"]=sorted({int(c["meta"]["warm"]) for c in chains})
    parameters["threads_per_ladder"]=sorted({int(c["meta"].get("threads","1")) for c in chains})
    parameters["random_streams"]=sorted({"one_per_window" if "threads" in c["meta"] else "single" for c in chains})
    data = {
        "target":"log(Z4 Z8 / Z6^2)", "parameters":parameters,
        "raw_files":[str(p.relative_to(DATA)) for p in paths], "included_seeds":[int(c["meta"]["seed"]) for c in chains],
        "c0":float(-fwd), "se_leave_one_ladder_out":float(jk), "se_by_block_sweeps":block_se,
        "se_working":float(working), "degrees_of_freedom":count-1,
        "t95_working":[float(-fwd-level*working),float(-fwd+level*working)],
        "one_sided95_upper":float(-fwd+student.ppf(.95,count-1)*working),
        "per_ladder":list(map(float,per_chain)), "cold":float(-bar(score[flags==0])[0]) if (flags==0).any() else None,
        "hot":float(-bar(score[flags==1])[0]) if (flags==1).any() else None, "temporal_halves":list(map(float,halves)),
        "per_ladder_temporal_halves":ladder_halves.tolist(),
        "temporal_quarters":[float(-bar(part)[0]) for part in np.array_split(score,4,axis=1)],
        "paired_temporal_half_difference_se":float(differences.std(ddof=1)/math.sqrt(count)),
        "batch_estimates":batch_values, "simpson_checks":simpson,
        "skip_one":float(-skip), "adjacent_BAR_overlap":overlap.tolist(),
        "paired_adjacent_skip_influence_se":skip_difference_se,
        "skip_BAR_overlap":overlap_skip.tolist(), "swap_rates":swap_rate.tolist(),
        "round_trips_each_ladder":trips.sum(axis=1).tolist(),
        "all_sweep_crossings_per_label":all_sweep,
        "all_sweep_round_trips_each_ladder":[sum(v//2 for v in counts) for counts in all_sweep],
        "endpoint_plaquettes":np.stack([c["plaquette"] for c in chains]).mean(axis=(0,1)).tolist(),
        "score_window_means":score.mean(axis=(0,1)).tolist(), "score_window_sd":score.reshape(-1,windows).std(0).tolist(),
        "half_window_means":[part.mean(axis=(0,1)).tolist() for part in (score[:,:rows//2],score[:,rows//2:])],
    }
    if args.output:
        (DATA/args.output).write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps({k:data[k] for k in ("c0","se_working","t95_working","per_ladder","cold","hot","temporal_halves","skip_one","round_trips_each_ladder","endpoint_plaquettes")},indent=2))
    print(f"minimum adjacent BAR overlap={overlap.min():.4f}, minimum swap rate={swap_rate.min():.4f}")


def reference(args):
    curve=json.loads((DATA/args.summary).read_text())
    primary=json.loads((DATA.parent/"mixed_wilson_measure_data"/"refine-t4.json").read_text())
    later=json.loads((DATA.parent/"mixed_wilson_measure_data"/"refine-t6.json").read_text())
    variances=[curve["se_working"]**2]
    dfs=[curve["degrees_of_freedom"]]
    value=curve["c0"]
    component_upper=curve["c0"]+student.ppf(.99,dfs[0])*curve["se_working"]
    seeds=set(curve["included_seeds"])
    fractions=[]
    for document,coefficient in ((primary,1),(later,-2)):
        paths=document["paths"]
        for path in paths:
            local={v["seed"] for v in path["per_chain"]}
            if local&seeds:
                raise ValueError("Expected independent Wilson measurements")
            seeds |= local
        increments=np.array(document["result"]["values"][:2])
        errors=np.array([max([p["se_working"],*p["se_by_block_sweeps"].values()]) for p in paths])
        local_df=np.array([len(p["per_chain"])-1 for p in paths])
        dfs.extend(local_df.tolist())

        def fraction(inc):
            return (1+2*np.exp(inc[0])+np.exp(inc.sum()))/4

        f=fraction(increments)
        fractions.append(float(f))
        value+=coefficient*np.log(f)
        gradient=coefficient*np.array([1-1/(4*f),np.exp(increments.sum())/(4*f)])
        variances.extend(((gradient*errors)**2).tolist())
        directed=increments+np.sign(coefficient)*student.ppf(.99,local_df)*errors
        component_upper+=coefficient*np.log(np.clip(fraction(directed),.25,1))
    se=np.sqrt(sum(variances))
    out={"F4_F6":fractions,"cW_upper_function_point":float(value),
         "delta_se":float(se),"degrees_min":min(dfs),
         "one_sided95_delta_working":float(value+student.ppf(.95,min(dfs))*se),
         "bonferroni_working_upper":float(component_upper),"uses_curvature":args.summary}
    if args.output:
        (DATA/args.output).write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))


def compare(args):
    first,second=[json.loads((DATA/name).read_text()) for name in (args.first,args.second)]
    if set(first["included_seeds"]) & set(second["included_seeds"]):
        raise ValueError("Independent batch comparison requires disjoint seeds")
    for parameter in ("L","beta","K","over"):
        if first["parameters"][parameter] != second["parameters"][parameter]:
            raise ValueError("Incompatible field or window geometry")
    a,b=first["se_working"]**2,second["se_working"]**2
    se=math.sqrt(a+b)
    df=(a+b)**2/(a*a/first["degrees_of_freedom"]+b*b/second["degrees_of_freedom"])
    diff=second["c0"]-first["c0"]
    hw=student.ppf(.975,df)*se
    result={"first":args.first,"second":args.second,"difference_second_minus_first":diff,
            "se_independent":se,"welch_df":df,"difference_in_se":diff/se,"t95_difference":[diff-hw,diff+hw],
            "two_sided_working_p":float(2*student.sf(abs(diff/se),df))}
    if args.output:
        (DATA/args.output).write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(required=True)
    check=commands.add_parser("check")
    check.set_defaults(handler=lambda _:exact_sign_check())
    sample=commands.add_parser("run")
    sample.add_argument("batch")
    sample.add_argument("--binary",required=True)
    sample.add_argument("--L",type=int,default=6)
    sample.add_argument("--beta",type=float,default=2.510363)
    sample.add_argument("--windows",type=int,default=33)
    sample.add_argument("--warm",type=int,required=True)
    sample.add_argument("--measured",type=int,required=True)
    sample.add_argument("--stride",type=int,default=2)
    sample.add_argument("--seed",type=int,required=True)
    sample.add_argument("--chains",type=int,required=True)
    sample.add_argument("--workers",type=int,default=4)
    sample.add_argument("--over",type=int,default=0)
    sample.add_argument("--threads",type=int,help="optional independent per-window streams and OpenMP threads per ladder")
    sample.set_defaults(handler=run)
    analysis=commands.add_parser("analyze")
    analysis.add_argument("batches",nargs="+")
    analysis.add_argument("--output")
    analysis.set_defaults(handler=analyze)
    extra=commands.add_parser("reference")
    extra.add_argument("summary")
    extra.add_argument("--output")
    extra.set_defaults(handler=reference)
    contrast=commands.add_parser("compare")
    contrast.add_argument("first")
    contrast.add_argument("second")
    contrast.add_argument("--output")
    contrast.set_defaults(handler=compare)
    args=parser.parse_args()
    args.handler(args)


if __name__=="__main__":
    main()
