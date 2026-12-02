"""Run the preregistered positive six-twist Wilson ladders on the 6^3 spatial box."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from pathlib import Path
import subprocess


DATA = Path(__file__).resolve().with_name("mixed_paired_flux_temper_data")
BIN = "/tmp/ym-flux-temper-20261129"
FIELDS = "L T beta K warm measured stride seed hot".split()
COLUMNS = "sweep code u01 u02 u03 u23 u13 u12 rb_f rb_eta walker0 walker1".split()


def settings(time, index):
    return (6, time, 2.299188, 21, 2048 if index < 8 else 4096, 12288, 4,
            7123985001031 + 1536023*time + 246011*index, index % 2)


def path(time, index):
    return DATA/f"n{time}"/f"ladder{index:02d}.txt.gz"


def validate(raw, config):
    lines = raw.splitlines()
    meta = lines[0].decode().split()[1:]
    values = dict(zip(meta[::2], meta[1::2]))
    if (any(float(values[key]) != value for key, value in zip(FIELDS, config))
            or values.get("six_twists") != "1" or lines[1].decode().split()[2:] != COLUMNS):
        raise ValueError("Six-twist production setup or output header differs from the design")
    rows = lines[2:-2]
    if (len(rows) != config[5]//config[6] or any(len(row.split()) != 12 for row in rows)
            or not lines[-2].startswith(b"# swaps ") or not lines[-1].startswith(b"# roundtrips ")):
        raise ValueError("Incomplete single-circle production output")


def run(binary, workers):
    if not 1 <= workers <= 8:
        raise ValueError("The study has at most eight simultaneous ladders")
    def one(job):
        config = settings(*job)
        out = path(*job)
        if out.exists():
            validate(gzip.decompress(out.read_bytes()), config)
            return job
        raw = subprocess.check_output([binary, *map(str, config)])
        validate(raw, config)
        out.parent.mkdir(exist_ok=True, parents=True)
        partial = out.with_suffix(".partial")
        partial.write_bytes(gzip.compress(raw, compresslevel=5, mtime=0))
        partial.replace(out)
        return job
    # Start both geometries and warm-up batches early; the final fixed sample is unchanged.
    order = [v for j in range(8) for v in (j+8, j)]
    jobs = [(time, index) for index in order for time in (6, 3)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        work = [pool.submit(one, job) for job in jobs]
        for count, future in enumerate(as_completed(work), 1):
            time, index = future.result()
            print(f"{count:2d}/32 complete: T={time}, ladder={index}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", default=BIN)
    parser.add_argument("--workers", type=int, default=8)
    options = parser.parse_args()
    run(options.binary, options.workers)
