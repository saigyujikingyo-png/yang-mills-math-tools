"""Rebuild independent slab measurements from the pinned Wilson heatbath."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
PLAN = "25559a23c632a145cbbf7e55de652444f2c113c1a8cc1bc6a58315845dd10b81"
ENGINE = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
SPLITS = [(u,lag-u) for lag in range(2,7) for u in range(lag//2+1)]


def design():
    data = (HERE/"design.json").read_bytes()
    assert sha256(data).hexdigest() == PLAN
    return json.loads(data)


def compile_sampler(work):
    archive = HERE.parent/"signed47"/"wilson-inputs.zip"
    assert sha256(archive.read_bytes()).hexdigest() == ENGINE
    with ZipFile(archive) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp","slabs/heatbath.cpp","field.hpp"):
            f = work/name
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_bytes(z.read(name))
    exe = work/"observe"
    subprocess.run(["g++","-O3","-std=c++17","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(work),str(HERE/"observe.cpp"),"-o",str(exe)],check=True)
    subprocess.run([exe,"--fixture"],check=True)
    return exe


def run(args, work):
    plan = design()
    exe = compile_sampler(work)
    if args.fixture:
        print("Wilson pins, wraparound, independent plaquette walk, cyclic shear and gauge checks passed.")
        return
    cohort = plan[args.cohort]
    if args.cohort == "confirmation":
        assert (HERE/"coefficients.json").is_file(), "pilot coefficients must be frozen first"
    n, frames = cohort["chains"], cohort["frames"]
    chains = list(range(n)) if args.chain is None else args.chain
    assert all(0 <= i < n for i in chains) and len(set(chains)) == len(chains)
    if args.generate:
        assert args.chain is None
    def sample(i):
        data = subprocess.check_output([str(exe),str(i),str(frames),str(cohort["outer_seed"]),
                                        str(cohort["inner_seed"])])
        array = np.frombuffer(data,"<f8").reshape(frames,2+len(SPLITS))
        assert np.isfinite(array).all() and np.all(array[:,:2] == array[:,:2].astype(np.uint32))
        print(f"{args.cohort} chain {i:02d}",flush=True)
        return array
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows = np.stack(list(pool.map(sample, chains)))
    ids, values = rows[:,:,:2].astype(np.uint32), rows[:,:,2:]
    archive = HERE/(args.cohort+".npz")
    if args.generate:
        with archive.open("xb") as out:
            np.savez_compressed(out, ids=ids, values=values)
    else:
        with np.load(archive,allow_pickle=False) as z:
            np.testing.assert_array_equal(ids,z["ids"][chains])
            np.testing.assert_array_equal(values,z["values"][chains])
    print("Row digest",sha256(rows.tobytes()).hexdigest())


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cohort",choices=("pilot","confirmation"),nargs="?",default="pilot")
    cli.add_argument("--jobs",type=int,choices=range(1,25),default=8)
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--fixture",action="store_true")
    cli.add_argument("--chain",type=int,nargs="+")
    with tempfile.TemporaryDirectory(prefix="sewn-shear-") as folder:
        run(cli.parse_args(),Path(folder))
