"""Generate four consecutive coupling increments and one absolute sewing anchor."""
import argparse
import gzip
import math
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

DATA = Path(__file__).resolve().parent / "mixed_paired_pressure_ladder_data"
SLOPE = 11 / (3 * math.pi**2)
REPLICATES = 12


def coupling(m):
    return 2.299188 + SLOPE * math.log(m / 6)


def settings(m, time_factor, i):
    seed = 6311291107031 + 1000003 * m + time_factor * 30011 + i * 151007
    if m == 2:
        if time_factor != 0:
            raise ValueError("the anchor has two sewn circles")
        return [29, 2048 if i < 6 else 4096, 6144, 4, seed, i % 2, 4, 2, coupling(2)]
    return [2*m, m*time_factor, coupling(m-1), coupling(m), 2*m-1,
            1024 if i < 6 else 2048, 4096, 4, seed, i % 2]


def path(m, time_factor, i):
    key = "sewn2" if m == 2 else f"m{m}-t{time_factor*m}"
    return DATA / key / f"ladder{i:02d}.txt.gz"


def generate(ladder, sewn, workers):
    def run(job):
        m, factor, i = job
        dst = path(*job)
        if not dst.exists():
            start = time.monotonic()
            binary = sewn if m == 2 else ladder
            run = subprocess.run([binary, *map(str, settings(*job))], capture_output=True, check=True)
            if (b"# swaps" if m == 2 else b"# action_drift") not in run.stdout:
                raise ValueError(f"incomplete ladder {job}")
            dst.parent.mkdir(parents=True, exist_ok=True)
            tmp = dst.with_suffix(".partial")
            tmp.write_bytes(gzip.compress(run.stdout, compresslevel=6, mtime=0))
            tmp.replace(dst)
            return f"{job} {time.monotonic()-start:.0f}s"
        return f"{job} saved"

    # Interleave small and large boxes, while starting the longest jobs early.
    shapes = [(6, 2), (4, 2), (2, 0), (6, 1), (5, 2), (3, 2), (5, 1), (4, 1), (3, 1)]
    order = [0, 7, 2, 9, 4, 11, 6, 1, 8, 3, 10, 5]
    jobs = [(m, f, i) for i in order for m, f in shapes]
    with ThreadPoolExecutor(workers) as pool:
        futures = [pool.submit(run, job) for job in jobs]
        for n, future in enumerate(as_completed(futures), 1):
            print(f"{n}/{len(jobs)} {future.result()}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ladder", default="/tmp/ym-physical-ward-ladder")
    p.add_argument("--sewn", default="/tmp/ym-matched-sewn-20261129")
    p.add_argument("--workers", type=int, default=20)
    args = p.parse_args()
    generate(args.ladder, args.sewn, args.workers)
