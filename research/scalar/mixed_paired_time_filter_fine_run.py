"""Run the fixed twelve-chain replay, one process per chain."""

import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def run(executable, directory, chain):
    warm = 384 if chain < 6 else 768
    path = directory/f"chain{chain:02}.txt"
    partial = path.with_suffix(".partial")
    if path.exists():
        raise FileExistsError(path)
    with partial.open("w") as out:
        subprocess.run([str(executable),str(chain),str(warm),"96","16","2.510363"],
                       stdout=out,check=True)
    with partial.open() as data:
        if sum(1 for l in data if not l.startswith("#")) != 96*5:
            raise RuntimeError(f"incomplete output in {partial}")
    partial.replace(path)
    print(f"completed chain {chain:02}", flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable",type=Path)
    parser.add_argument("--directory",type=Path,default=Path(__file__).with_name("mixed_paired_time_filter_fine_data"))
    parser.add_argument("--workers",type=int,default=12)
    args=parser.parse_args()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(lambda c:run(args.executable,args.directory,c), range(12)))
