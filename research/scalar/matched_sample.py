"""SU(2) Wilson measurements in units of the deconfinement temperature."""

import argparse
import csv
import io
import subprocess
from concurrent.futures import ThreadPoolExecutor
from itertools import chain as flatten
from pathlib import Path

import numpy as np

from slabs.sample import save


# Infinite-spatial-volume estimates in Berg & Clarke, Tables I and II.
# (Wilson beta, their quoted one-standard-error uncertainty.)
CRITICAL = {4:(2.299188,.000061),6:(2.426366,.000052),8:(2.510363,.000071),
            10:(2.57826,.00014),12:(2.63625,.00035)}
ROOT = Path(__file__).resolve().parent/"matched"
PAIRS = ("pp","pw","pz","ww","wz","zz")


def run_chain(program, nt, aspect, time_blocks, rep, series, seed_key, burn,
              blocks, batch, stride, inner, center, mode="matched"):
    b=nt//2
    L,T=aspect*b,time_blocks*b
    beta,_=CRITICAL[nt]
    seed=int(np.random.SeedSequence([seed_key,series,nt,L,T,rep]).generate_state(1,dtype=np.uint64)[0])
    start=("cold","hot")[rep%2]
    args=["--"+mode,L,T,b,beta,seed,start,burn,blocks,batch,stride,inner]
    if mode in ("matched","filter"):
        args.extend(center)
    result=subprocess.run([str(program),*map(str,args)],capture_output=True,text=True,check=True)
    rows=list(csv.DictReader(io.StringIO(result.stdout)))
    if len(rows)!=blocks:
        raise RuntimeError(f"Partial chain for Nt={nt}, replicate {rep}")
    for row in rows:
        row.update(nt=nt,L=L,T=T,b=b,beta=beta,start=start,rep=rep,seed=seed,burn=burn,
                   batch=batch,stride=stride,inner=inner)
        if mode in ("matched","filter"):
            row.update(center_p=center[0],center_w=center[1],center_z=center[2])
    return rows


def chain_means(rows, fields):
    """One joint vector for each independent Markov chain at a single geometry."""
    ordered={}
    for row in rows:
        key=int(row["rep"])
        ordered.setdefault(key,[]).append([float(row[s]) for s in fields])
    return np.array([np.mean(ordered[key],axis=0) for key in sorted(ordered)])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program",type=Path)
    parser.add_argument("--out",type=Path)
    modes=parser.add_mutually_exclusive_group()
    parser.set_defaults(mode="matched")
    modes.add_argument("--momentum",dest="mode",action="store_const",const="momentum",
                       help="Measure two Wilson densities at nonzero momentum.")
    modes.add_argument("--ward-pair",dest="mode",action="store_const",const="ward-pair",
                       help="Also measure zero-momentum differences on the same configurations.")
    modes.add_argument("--balanced-ward",dest="mode",action="store_const",const="balanced-ward",
                       help="Balance zero-momentum endpoints at every separation.")
    modes.add_argument("--filter",dest="mode",action="store_const",const="filter",
                       help="Reflect two independent time halves to bound the norm of a time-filtered square.")
    parser.add_argument("--nt",type=int,nargs="+",default=[4,6,8],choices=sorted(CRITICAL))
    parser.add_argument("--aspect",type=int,default=3,help="Spatial side in physical block units.")
    parser.add_argument("--time-blocks",type=int,default=8)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--replicates",type=int,default=8)
    parser.add_argument("--burn",type=int,default=1024)
    parser.add_argument("--blocks",type=int,default=24)
    parser.add_argument("--batch",type=int,default=48)
    parser.add_argument("--stride",type=int,default=4)
    parser.add_argument("--inner",type=int,default=12)
    parser.add_argument("--seed",type=int,default=28112618)
    args=parser.parse_args()
    if (args.aspect<3 or args.time_blocks<8 or args.time_blocks%2 or args.workers<1 or
        args.replicates<4 or args.replicates%2 or args.burn<0 or args.blocks<6 or
        args.stride<1 or args.batch<1 or args.batch%args.stride or args.inner<0 or
        (args.mode=="filter" and args.inner==0)):
        parser.error("Use even time extent in block units, independent hot/cold replicates, and valid batches.")
    if args.out is None:
        folders={"matched":ROOT,"momentum":ROOT.parent/"momentum",
                 "ward-pair":ROOT.parent/"ward-pair","balanced-ward":ROOT.parent/"ward-pair"/"balanced",
                 "filter":ROOT.parent/"bridges"/"filter"}
        args.out=folders[args.mode]
    args.out.mkdir(parents=True,exist_ok=True)
    program=args.program.resolve()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        # Disjoint pilot seeds keep the centering constants independent of the measurements.
        def pilot(key):
            nt,rep=key
            return run_chain(program,nt,args.aspect,args.time_blocks,rep,0,args.seed,
                             256,4,24,4,0,(0.,0.,0.))
        pilot_jobs=[(nt,rep) for nt in args.nt for rep in range(2)] if args.mode=="matched" else []
        pilots=list(flatten.from_iterable(pool.map(pilot,pilot_jobs)))
        for nt in args.nt:
            center=None
            if args.mode=="matched":
                seed_rows=[r for r in pilots if r["nt"]==nt]
                save(args.out/f"nt{nt}-pilot.csv",seed_rows)
                center=chain_means(seed_rows,("p","w","z")).mean(axis=0)
                print(f"Nt={nt} pilot centers {center}",flush=True)
            if args.mode=="filter":
                with (ROOT/f"nt{nt}-pilot.csv").open() as stream:
                    center=chain_means(csv.DictReader(stream),("p","w","z")).mean(axis=0)
            def sample(rep):
                series={"matched":1,"momentum":2,"ward-pair":3,"balanced-ward":3,"filter":4}[args.mode]
                return run_chain(program,nt,args.aspect,args.time_blocks,rep,series,args.seed,
                                 args.burn,args.blocks,args.batch,args.stride,args.inner,center,args.mode)
            rows=list(flatten.from_iterable(pool.map(sample,range(args.replicates))))
            save(args.out/f"nt{nt}.csv",rows)
            print(f"Nt={nt} saved {len(rows)} batches",flush=True)


if __name__=="__main__":
    main()
