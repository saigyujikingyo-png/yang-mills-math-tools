"""Run independent fixed-boundary SU(2) chains and summarize central responses."""

import argparse
import csv
import io
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import t as student


ROOT = Path(__file__).resolve().parent
OUTPUTS = ("scalar", "e1", "e2", "e3", "magnetic")
PARAMETERS = ("L", "T", "beta", "phi", "rep", "seed", "start", "burn", "batch")


def run_chain(program, job, burn, blocks, batch):
    l, t, beta, phi, rep, seed, start = job
    args = (l, t, beta, phi, seed, start, burn, blocks, batch)
    result = subprocess.run([str(program), *map(str, args)], capture_output=True,
                            text=True, check=True)
    rows = list(csv.DictReader(io.StringIO(result.stdout)))
    if len(rows) != blocks:
        raise RuntimeError(f"Incomplete chain for {job}")
    for row in rows:
        row.update(zip(PARAMETERS, (*job, burn, batch)))
    return rows


def save(path, rows):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def split_rhat(blocks):
    """Diagnostic over first and last halves of independent chains' batch means."""
    half = blocks.shape[1] // 2
    halves = np.concatenate((blocks[:, :half], blocks[:, -half:]), axis=0)
    within = np.var(halves, axis=1, ddof=1).mean()
    between = half * np.var(halves.mean(axis=1), ddof=1)
    return np.sqrt(((half-1)*within + between)/(half*within))


def summarize(rows):
    results = []
    cases = sorted({(int(r["L"]),int(r["T"]),float(r["beta"])) for r in rows})
    for l, t, beta in cases:
        group = [r for r in rows if (int(r["L"]),int(r["T"]),float(r["beta"]))==(l,t,beta)]
        phis = sorted({float(r["phi"]) for r in group})
        if len(phis)!=2 or phis[0]!=0:
            raise ValueError("Expected an untwisted and a twisted boundary")
        for field in ("scalar", "e1", "electric_anisotropy", "magnetic"):
            arrays = []
            for phi in phis:
                chains = {}
                for r in group:
                    if float(r["phi"]) != phi:
                        continue
                    val = (float(r["e1"]) - .5*(float(r["e2"])+float(r["e3"]))
                           if field=="electric_anisotropy" else float(r[field]))
                    chains.setdefault(int(r["rep"]), []).append((int(r["block"]), val))
                arrays.append(np.array([[v for _,v in sorted(chains[k])] for k in sorted(chains)]))
            base, twisted = arrays
            # Each pair has independent random streams. Use independent replicate
            # differences as sampling units; sweeps within one chain can correlate.
            effects = twisted.mean(axis=1) - base.mean(axis=1)
            n = len(effects)
            error = np.std(effects,ddof=1)/np.sqrt(n)
            margin = student.ppf(.975,n-1)*error
            estimate = float(effects.mean())
            results.append(dict(L=l,T=t,beta=beta,phi=phis[1],field=field,n_pairs=n,
                                baseline=base.mean(),twisted=twisted.mean(),difference=estimate,
                                se=error,ci95_lo=estimate-margin,ci95_hi=estimate+margin,
                                split_rhat_base=split_rhat(base),split_rhat_twist=split_rhat(twisted),
                                hot_minus_cold_effect=effects[1::2].mean()-effects[::2].mean()))
    return results


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program",type=Path)
    parser.add_argument("--out",type=Path,default=ROOT)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--seed-series",type=int,default=20261128)
    parser.add_argument("--L",type=int,default=4)
    parser.add_argument("--times",type=int,nargs="+",default=[6,10])
    parser.add_argument("--betas",type=float,nargs="+",default=[2.6,12.])
    parser.add_argument("--phi",type=float,default=2.)
    parser.add_argument("--replicates",type=int,default=6)
    parser.add_argument("--burn",type=int,default=768)
    parser.add_argument("--blocks",type=int,default=24)
    parser.add_argument("--batch",type=int,default=48)
    args=parser.parse_args()
    if (args.replicates<4 or args.replicates%2 or args.blocks<6 or args.batch<1 or args.workers<1 or
        not 0<args.phi<np.pi):
        parser.error("Use at least four even replicates, six blocks and 0<phi<pi.")
    jobs=[]
    for beta in args.betas:
        for time in args.times:
            for rep in range(args.replicates):
                for ix, phi in enumerate((0.,args.phi)):
                    seed=int(np.random.SeedSequence([args.seed_series,args.L,time,
                             int(round(beta*10000)),int(round(args.phi*10000)),rep,ix]
                             ).generate_state(1,dtype=np.uint64)[0])
                    jobs.append((args.L,time,beta,phi,rep,seed,("cold","hot")[rep%2]))
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        batches=list(pool.map(lambda j: run_chain(args.program.resolve(),j,args.burn,
                                                   args.blocks,args.batch),jobs))
    rows=[row for batch in batches for row in batch]
    args.out.mkdir(parents=True,exist_ok=True)
    save(args.out/"chains.csv",rows)
    summary=summarize(rows)
    save(args.out/"responses.csv",summary)
    for r in summary:
        if r["field"]=="scalar":
            print("L={L} T={T} beta={beta:g}: delta={difference:.7f} "
                  "CI=[{ci95_lo:.7f},{ci95_hi:.7f}] Rhat=({split_rhat_base:.3f},"
                  "{split_rhat_twist:.3f})".format(**r))
