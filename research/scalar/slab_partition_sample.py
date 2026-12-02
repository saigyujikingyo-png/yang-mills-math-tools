"""Generate independent hot/cold Wilson energy histories at a grid of couplings."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import time

import numpy as np


def sample_chain(chain, args, betas):
    path = args.output / f"{args.tag}-{chain:02d}.npz"
    if path.exists():
        raise FileExistsError(path)
    hot = bool(chain % 2)
    actions = np.empty((len(args.lengths), len(betas), args.samples))
    seeds = np.empty(actions.shape[:2], dtype=np.uint64)
    start = time.monotonic()
    for si, steps in enumerate(args.lengths):
        for k, beta in enumerate(betas):
            key = [args.seed, chain, steps, k, args.intervals]
            seed = np.random.SeedSequence(key).generate_state(1, dtype=np.uint64)[0]
            seeds[si, k] = seed
            result = subprocess.run(
                [args.binary, str(args.size), str(steps), repr(float(beta)), str(int(hot)),
                 str(seed), str(args.warmup), str(args.samples)],
                capture_output=True, check=True)
            data = np.frombuffer(result.stdout, dtype=np.float64)
            if data.shape != (args.samples,) or not np.all(np.isfinite(data)):
                raise RuntimeError(f"Invalid binary output from length {steps}, window {k}")
            actions[si, k] = data
        print(f"chain {chain}, length {steps}, {time.monotonic()-start:.1f}s", flush=True)
    temp = path.with_suffix(".part.npz")
    np.savez_compressed(temp, action=actions, beta=betas, seeds=seeds, hot=hot, chain=chain,
                        length=args.lengths, size=args.size, warmup=args.warmup)
    temp.replace(path)


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("binary", type=Path)
    args.add_argument("--output", type=Path, default=Path(__file__).with_name("slab-partition"))
    args.add_argument("--tag", default="primary")
    args.add_argument("--size", default=6, type=int)
    args.add_argument("--lengths", nargs="+", default=[4, 6, 8], type=int)
    args.add_argument("--beta", default=2.299188, type=float)
    args.add_argument("--intervals", default=96, type=int)
    args.add_argument("--warmup", default=96, type=int)
    args.add_argument("--samples", default=384, type=int)
    args.add_argument("--chains", default=8, type=int)
    args.add_argument("--jobs", default=8, type=int)
    args.add_argument("--seed", default=202611287, type=int)
    args = args.parse_args()
    if min(args.intervals, args.samples, args.jobs, args.chains) < 1 or args.warmup < 0:
        raise ValueError("Invalid sampling schedule")
    args.binary = args.binary.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    betas = np.linspace(0, args.beta, args.intervals + 1)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(sample_chain, c, args, betas) for c in range(args.chains)]
        for future in futures:
            future.result()


if __name__ == "__main__":
    main()
