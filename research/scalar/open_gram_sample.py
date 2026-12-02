"""Sample independent Wilson slabs with equal Dirichlet ends at matched scales."""

import argparse
import csv
import io
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from scalar.matched_sample import CRITICAL
from slabs.sample import save


ROOT = Path(__file__).resolve().parent / "open-gram"


def run_chain(args, program, job):
    nt, buffer, lag, rep = job
    b = nt // 2
    seed = int(np.random.SeedSequence([args.seed, nt, buffer, lag, rep]).generate_state(1, dtype=np.uint64)[0])
    start = "hot" if rep % 2 else "cold"
    inner = args.inner if lag else 0
    settings = dict(nt=nt, L=args.aspect * b, b=b, buffer=buffer, lag=lag, rep=rep, seed=seed,
                    beta=CRITICAL[nt][0], start=start, burn=args.burn, batch=args.batch,
                    stride=args.stride, inner=inner, blocks=args.blocks)
    arguments = [settings["L"], b, buffer*b, lag*b, settings["beta"], seed, start, args.burn,
                 args.blocks, args.batch, args.stride, inner]
    action = "--open-midpoint" if args.midpoint else "--open-gram"
    if args.score:
        action="--open-witness"
        arguments.extend(args.score)
        settings.update({f"score_{i}":v for i,v in enumerate(args.score)})
    result = subprocess.run([str(program), action, *map(str, arguments)],
                            capture_output=True, text=True, check=True)
    rows = list(csv.DictReader(io.StringIO(result.stdout)))
    if [int(row["block"]) for row in rows] != list(range(args.blocks)):
        raise RuntimeError(f"Incomplete open-slab sample for {job}")
    if args.midpoint:
        settings["side_estimator"]="inner" if inner else "joint_raw"
    for row in rows:
        row.update(settings)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", type=Path)
    parser.add_argument("--nt", type=int, nargs="+", choices=sorted(CRITICAL), default=[4, 6, 8])
    parser.add_argument("--lags", type=int, nargs="+", default=[0, 1, 2, 4])
    parser.add_argument("--buffer", type=int, default=1)
    parser.add_argument("--aspect", type=int, default=3)
    parser.add_argument("--buffer-check", action="store_true", help="Also double the buffer on the coarsest lattice.")
    parser.add_argument("--midpoint", action="store_true", help="Measure both true marginal Gram matrices and their cross terms.")
    parser.add_argument("--score", type=float, nargs=6, help="Three reference means and three coefficients for a marginal-density witness.")
    parser.add_argument("--replicates", type=int, default=12)
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--burn", type=int, default=768)
    parser.add_argument("--blocks", type=int, default=20)
    parser.add_argument("--batch", type=int, default=32)
    parser.add_argument("--stride", type=int, default=4)
    parser.add_argument("--inner", type=int, default=20)
    parser.add_argument("--seed", type=int, default=28112646)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if (args.replicates < 4 or args.replicates % 2 or args.workers < 1 or args.burn < 0
            or args.blocks < 2 or args.batch < 1 or args.stride < 1 or args.batch % args.stride
            or args.inner < 0 or args.aspect < 3 or args.buffer < 1 or min(args.lags) < 0):
        parser.error("Select valid slab sizes, even replicate counts, and complete measurement blocks.")
    if args.midpoint and any(lag == 0 or (nt//2 * lag) % 2 for nt in args.nt for lag in args.lags):
        parser.error("Select positive, even gaps in lattice units for midpoint measurements.")
    if args.score and (args.midpoint or not all(np.isfinite(args.score))):
        parser.error("Select a separate score run with finite inputs.")
    if args.out is None:
        args.out=ROOT/"score-check" if args.score else ROOT/"marginals" if args.midpoint else ROOT
    geometries = {(nt, args.buffer, lag) for nt in args.nt for lag in args.lags}
    if args.buffer_check:
        geometries.update((min(args.nt), 2*args.buffer, lag) for lag in args.lags)
    args.out.mkdir(parents=True, exist_ok=True)
    program = args.program.resolve()
    # Each finished geometry is durable; future exceptions leave earlier tables intact.
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for nt, buf, lag in sorted(geometries):
            jobs = [(nt, buf, lag, rep) for rep in range(args.replicates)]
            futures = [pool.submit(run_chain, args, program, job) for job in jobs]
            rows = []
            for work in as_completed(futures):
                rows.extend(work.result())
            rows.sort(key=lambda row: (row["rep"], int(row["block"])))
            output = args.out / f"nt{nt}-buffer{buf}-lag{lag}.csv"
            save(output, rows)
            print(f"{output.name}: {len(rows)} batches", flush=True)


if __name__ == "__main__":
    main()
