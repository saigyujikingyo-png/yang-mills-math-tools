"""Run the twelve predeclared Wilson chains, preserving complete independent files."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from pathlib import Path
import shutil
import subprocess
import time


HERE = Path(__file__).resolve().parent
DATA = HERE / "radial_shell_pointset_probe_data"


def run_chain(binary, chain):
    name = DATA / f"chain{chain:02d}.csv.gz"
    if name.exists():
        with gzip.open(name, "rt") as handle:
            if sum(1 for _ in handle) != 1 + 96*3*8*3:
                raise ValueError(f"incomplete existing chain {chain}")
        return
    started = time.monotonic()
    temporary = name.with_suffix(".part")
    warm = DATA / f"warm{chain:02d}.csv"
    with warm.open("wb") as diagnostic, temporary.open("wb") as archive:
        with subprocess.Popen([str(binary), "run", str(chain)], stdout=subprocess.PIPE, stderr=diagnostic) as proc:
            with gzip.GzipFile(filename="", fileobj=archive, mode="wb", compresslevel=5, mtime=0) as output:
                shutil.copyfileobj(proc.stdout, output)
            if proc.wait():
                raise RuntimeError(f"sampler exited with status {proc.returncode} on chain {chain}")
    temporary.replace(name)
    print(f"chain {chain:02d} complete in {time.monotonic()-started:.1f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    args = parser.parse_args()
    binary = args.binary.resolve()
    check = subprocess.check_output([str(binary), "check"], text=True)
    (DATA / "check.txt").write_text(check)
    print(check, end="", flush=True)
    with ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(lambda chain: run_chain(binary, chain), range(12)))
