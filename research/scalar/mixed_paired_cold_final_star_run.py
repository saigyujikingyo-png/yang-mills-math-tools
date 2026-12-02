"""Run the preregistered ordinary open Wilson arcs and preserve each chain."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import os
from pathlib import Path
import subprocess
import time


DIR = Path(os.environ.get("YM_COLD_FINAL_STAR_DIR",
                          Path(__file__).with_name("mixed_paired_cold_final_star_data")))


def chain_path(chain):
    return DIR/f"arc_{chain:02d}.csv.gz"


def run(binary, workers):
    DIR.mkdir(parents=True, exist_ok=True)
    def execute(chain):
        destination = chain_path(chain)
        if destination.exists():
            raise FileExistsError(destination)
        raw = subprocess.check_output([binary, str(chain)])
        if len(raw.splitlines()) != 193:
            raise ValueError("incomplete open arc")
        temporary = destination.with_suffix(".partial")
        temporary.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
        temporary.replace(destination)
        return chain
    order = [j for i in range(12) for j in (i,i+12)]
    start = time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(execute,c) for c in order]
        for i,future in enumerate(as_completed(jobs), 1):
            print(f"{i}/24 chain={future.result()} elapsed={time.monotonic()-start:.1f}s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary")
    parser.add_argument("--workers", type=int, default=6, choices=range(1,7))
    options = parser.parse_args()
    run(options.binary, options.workers)
