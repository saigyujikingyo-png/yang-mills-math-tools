"""Quenched vertex-gauge integrals for two preselected physical Wilson configurations."""

import argparse
import concurrent.futures
import gzip
import itertools
import json
import math
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.stats import t as student

from .mixed_wilson_measure import bar

DATA=Path(__file__).with_name("mixed_slice_exchange_data")
OUTER_SEEDS=(93837702,419857001)


def sample(args):
    destination=DATA/args.name
    destination.mkdir(parents=True,exist_ok=True)
    jobs=[(i,branch,chain) for i in range(len(OUTER_SEEDS)) for branch in range(2)
          for chain in range(args.chains)]

    def run_one(job):
        i,branch,chain=job
        target=destination/f"field{i}-path{branch}-chain{chain}.txt.gz"
        if target.exists():
            raise FileExistsError(target)
        seed=args.seed+100003*i+10007*branch+1009*chain
        command=[args.binary,6,6,2.510363,OUTER_SEEDS[i],branch,args.windows,args.warm,
                 args.measure,args.stride,seed,4096]
        started=time.monotonic()
        process=subprocess.run(list(map(str,command)),capture_output=True,check=True)
        with target.open("xb") as file:
            file.write(gzip.compress(process.stdout,compresslevel=5,mtime=0))
        print(f"{target.name} {time.monotonic()-started:.2f}s",flush=True)

    with concurrent.futures.ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(run_one,jobs))


def read_one(path):
    with gzip.open(path,"rt") as file:
        header=file.readline().split()[1:]
        meta=dict(zip(header[::2],header[1::2]))
        score=np.loadtxt(file,ndmin=2)[:,1:]
    with gzip.open(path,"rt") as file:
        swaps=file.read().splitlines()[-1].split()[2:]
    swaps=np.array([list(map(int,item.split("/"))) for item in swaps])
    return meta,score,swaps


def branch_info(paths):
    series=[read_one(path) for path in paths]
    meta=[s[0] for s in series]
    score=np.stack([s[1] for s in series])
    chains,n,_=score.shape
    assert chains>=2 and len({m["seed"] for m in meta})==chains
    for key in ("outer","outerwarm","branch","beta","Jraw","warm","count","stride","windows","plaquette"):
        assert len({m[key] for m in meta})==1
    stride=int(meta[0]["stride"])
    value,overlap,influence=bar(score)
    individual=np.array([bar(chain)[0] for chain in score])
    omit=np.array([bar(np.delete(score,j,axis=0))[0] for j in range(chains)])
    chain_se=np.sqrt((chains-1)*((omit-omit.mean())**2).mean())
    blocked={}
    for sweeps in (64,128,256,512,1024,2048):
        width=max(1,sweeps//stride)
        count=n//width
        if count>=3:
            means=influence[:,:count*width].reshape(-1,width).mean(axis=-1)
            blocked[sweeps]=means.std(ddof=1)/np.sqrt(len(means))
    flags=np.array([int(m["seed"])%2 for m in meta])
    swaps=sum(s[2] for s in series)
    return dict(log_ratio=float(value),se=float(max([chain_se,*blocked.values()])),
                se_chain=float(chain_se),se_by_block={str(k):float(v) for k,v in blocked.items()},
                degrees=chains-1,raw=float(meta[0]["Jraw"]),plaquette=float(meta[0]["plaquette"]),
                individual=individual.tolist(),skip_ratio=float(bar(score,2)[0]),
                halves=[float(bar(score[:,:n//2])[0]),float(bar(score[:,n//2:])[0])],
                cold_hot=[float(bar(score[flags==a])[0]) for a in (0,1)],
                overlap=[float(overlap.min()),float(overlap.max())],
                min_swap=float((swaps[:,0]/swaps[:,1]).min()))


def log_weight(j):
    """Natural log of sech(j)^2, finite even for very large physical actions."""
    return math.log(4)-2*abs(j)-2*np.log1p(np.exp(-2*abs(j)))


def check_exchange():
    """Enumerate the full two-arm distribution, with and without intermediate cuts."""
    sites = np.array(list(itertools.product(range(3), repeat=2)))
    dx, dy = np.cos(2*np.pi*(sites[:, None]-sites[None, :])/3).transpose(2, 0, 1)
    transfer = np.exp(1.3*dx + 0.95*dy + 0.25*dx*dy)
    transfer /= transfer[0].sum()
    corners = [0, 1, 3, 4]
    signs = np.array([1., -1., -1., 1.])
    early = transfer[corners].mean(axis=0)
    early_mean = (signs @ transfer[corners])/(4*early)
    bins = (sites[:, 0] == sites[:, 1]).astype(int) + (sites[:, 0] == 0)
    readout_difference = bins[:, None, None, None] - bins[None, :, None, None]
    mean_difference = early_mean[:, None, None, None] - early_mean[None, :, None, None]

    for total, later in [(8, 3), (7, 2), (4, 2)]:
        block = np.linalg.matrix_power(transfer, later-1)
        middle = np.linalg.matrix_power(transfer, total-2*later)
        later_kernel = np.linalg.matrix_power(transfer, later)[corners]
        later_sum = later_kernel.mean(axis=0)
        later_mean = (signs @ later_kernel)/(4*later_sum)
        left = early[:, None]*block
        weight = left[:, None, :, None]*left[None, :, None, :]*middle
        normalization = weight.sum()
        weight /= normalization
        straight = block[:, None, :, None]*block[None, :, None, :]
        crossed = block[:, None, None, :]*block[None, :, :, None]
        swap_weight = 4*straight*crossed/(straight+crossed)**2

        def expect(function):
            return np.sum(weight*function)

        v_early = expect(early_mean[:, None, None, None]**2)
        v_later = expect(later_mean[None, None, :, None]**2)
        endpoint = np.linalg.matrix_power(transfer, total)[np.ix_(corners, corners)]
        u = signs @ endpoint @ signs / endpoint.sum()
        np.testing.assert_allclose(expect(mean_difference**2)/2, v_early-u, atol=1e-14)
        residual = mean_difference - (later_mean[:, None] - later_mean[None, :])
        loss = v_early-v_later
        np.testing.assert_allclose(expect(residual**2)/2, loss, atol=1e-14)
        exact_swap = expect(swap_weight*mean_difference**2)/2
        witness = expect(swap_weight*mean_difference*readout_difference)**2 / (
            2*expect(swap_weight*readout_difference**2))
        assert 0 < witness <= exact_swap+1e-14 and exact_swap <= loss+1e-14

        # Coarsen to the measured feature. Its two swapped product laws share min(P,P^swap).
        bin_laws = np.stack([left[bins == k].sum(axis=0)/later_sum for k in range(3)])
        features = bin_laws[bins]
        direct = features[:, None, :, None]*features[None, :, None, :]
        reverse = features[:, None, None, :]*features[None, :, :, None]
        centered = np.minimum(1., reverse/direct)*readout_difference
        np.testing.assert_allclose((weight*centered).sum(axis=(0, 1)), 0, atol=1e-14)
        feature_witness = expect(mean_difference*centered)**2/(2*expect(centered**2))
        assert 0 < feature_witness <= loss+1e-14
        if total == 2*later:
            np.testing.assert_allclose([exact_swap, u], [loss, v_later], atol=1e-14)

        if later == 3:
            fine = 0.
            for i, j in itertools.product(range(len(sites)), repeat=2):
                first = transfer[:, i, None]*transfer[None, :, j]
                swapped_first = transfer[:, j, None]*transfer[None, :, i]
                last = transfer[i, :, None]*transfer[j, None, :]
                swapped_last = transfer[j, :, None]*transfer[i, None, :]
                first_bias = (first-swapped_first)/(first+swapped_first)
                last_bias = (last-swapped_last)/(last+swapped_last)
                retained = first_bias[:, :, None, None]**2*last_bias**2
                pair = early[:, None]*early[None, :]*first
                probability = pair[:, :, None, None]*last*middle/normalization
                fine += np.sum(probability*(1-retained)*mean_difference**2)/2
            assert 0 < fine < exact_swap
            print(f"Retained intermediate unordered slices: {fine:.9f}; integrated: {exact_swap:.9f}")
        print(f"N={total}, b=1, c={later}: loss={loss:.9f}, orientation={exact_swap:.9f}, "
              f"readout={witness:.9f}, conditional feature={feature_witness:.9f}")

    for couplings in [[-0.84, 1.5, 0.2], [2.1, -1.3, 2.7, 0.0], [-3.7]]:
        states = np.array([(*s, 1) for s in itertools.product((-1, 1), repeat=len(couplings))])
        weights = np.exp((states[:, :-1]*states[:, 1:]) @ couplings)
        mean = np.average(states[:, 0], weights=weights)
        np.testing.assert_allclose(1-mean**2, 1-np.prod(np.tanh(couplings)**2), atol=1e-14)
    print("Signed Ising couplings, odd and even circles, paired feature and center checks passed.")


def analyse(args):
    out={}
    for i,seed in enumerate(OUTER_SEEDS):
        parts=[branch_info(sorted((DATA/args.name).glob(f"field{i}-path{branch}-chain*.txt.gz")))
               for branch in (0,1)]
        a,b=parts
        assert a["raw"]==b["raw"]
        j=-(a["log_ratio"]+b["log_ratio"])/2
        error=math.hypot(a["se"],b["se"])/2
        radius=error*student.ppf(.975,min(a["degrees"],b["degrees"]))
        log_interval=[log_weight(abs(j)+radius),log_weight(max(0,abs(j)-radius))]
        out[str(seed)]=dict(paths=parts,J=float(j),se=error,working95=[j-radius,j+radius],
                            Jraw=a["raw"],log10_weight=log_weight(j)/math.log(10),
                            log10_weight95=(np.array(log_interval)/math.log(10)).tolist(),
                            log10_raw=log_weight(a["raw"])/math.log(10),
                            skip_J=-(a["skip_ratio"]+b["skip_ratio"])/2)
        print(seed,json.dumps({k:v for k,v in out[str(seed)].items() if k!="paths"}))
        print("adjacent overlaps",[p["overlap"] for p in parts],"individual estimates",
              [p["individual"] for p in parts],"temporal halves",[p["halves"] for p in parts])
    if args.save:
        (DATA/args.save).write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    actions=parser.add_subparsers(dest="action",required=True)
    actions.add_parser("check")
    run=actions.add_parser("sample")
    run.add_argument("name")
    run.add_argument("--binary",required=True)
    for option,default in (("windows",17),("warm",192),("measure",512),("stride",2),
                           ("chains",2),("workers",4),("seed",82247110)):
        run.add_argument("--"+option,type=int,default=default)
    estimate=actions.add_parser("analyse")
    estimate.add_argument("name")
    estimate.add_argument("--save")
    args=parser.parse_args()
    if args.action=="check":
        check_exchange()
    elif args.action=="sample":
        sample(args)
    else:
        analyse(args)
