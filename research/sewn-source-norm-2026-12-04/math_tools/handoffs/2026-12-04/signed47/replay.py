"""Cold replay from the frozen Wilson heatbath and disjoint root/fork seeds."""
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
PLAN = "7d6ff49c4bb14a0d00b6c213e4666981e4df621dc0611f23f23d9cbb8c8fd214"
ENGINE = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
PRIOR = "a6f7b8e4bfba4013e6c3fde4a2c690cea7b28db090934f835e7a8f43c443ea26"


def configuration():
    plan = HERE / "design.json"
    assert sha256(plan.read_bytes()).hexdigest() == PLAN
    return json.loads(plan.read_text())["sampling"]


def audit_prior(path, save=False):
    assert sha256(path.read_bytes()).hexdigest() == PRIOR
    with np.load(path, allow_pickle=False) as z:
        a = z["frames"]
        assert a.shape == (32, 96, 100)
        prior = np.concatenate([a[:, :, 62:64], a[:, :, 72:75]], axis=-1)
    target = HERE / "legacy-h.npz"
    if save:
        with target.open("xb") as stream:
            np.savez_compressed(stream, frames=prior)
    else:
        with np.load(target, allow_pickle=False) as z:
            np.testing.assert_array_equal(prior, z["frames"])


def compile_sampler(work):
    archive = HERE / "wilson-inputs.zip"
    assert sha256(archive.read_bytes()).hexdigest() == ENGINE
    with ZipFile(archive) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            dest = work / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(z.read(name))
    exe = work / "observe"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                    "-I", str(work), str(HERE / "observe.cpp"), "-o", exe], check=True)
    subprocess.run([exe, "--fixture"], check=True)
    return exe


def run(args):
    cfg = configuration()
    if args.prior:
        audit_prior(args.prior, args.save_prior)
        return
    with tempfile.TemporaryDirectory(prefix="signed47-") as folder:
        work = Path(folder)
        exe = compile_sampler(work)
        if args.fixture:
            print("Fixed-cut geometry, staple integration and pin fixtures passed.")
            return
        specs = [cfg[k] for k in ("frames", "warmup", "stride", "outer_seed", "inner_seed")]
        chains = range(cfg["chains"]) if args.chain is None else [args.chain]
        def one(ch):
            stream = subprocess.check_output([exe, str(ch), *map(str, specs)])
            count = 2 + cfg["centers"] * 29
            data = np.frombuffer(stream, dtype="<f8").reshape(cfg["frames"], count)
            assert np.all(np.isfinite(data))
            print(f"Replayed chain {ch:02d}", flush=True)
            return data
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            data = np.stack(list(pool.map(one, chains)))
        ids = data[:, :, :2].astype(np.uint32)
        assert np.array_equal(ids, data[:, :, :2])
        cuts = data[:, :, 2:].reshape(len(chains), cfg["frames"], cfg["centers"], 29)
        archive = HERE / "frames.npz"
        if args.generate:
            assert args.chain is None
            with archive.open("xb") as stream:
                np.savez_compressed(stream, ids=ids, cuts=cuts)
        else:
            with np.load(archive, allow_pickle=False) as z:
                np.testing.assert_array_equal(z["ids"][list(chains)], ids)
                np.testing.assert_array_equal(z["cuts"][list(chains)], cuts)
        print("Raw cut SHA-256", sha256(cuts.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    flags = argparse.ArgumentParser(description=__doc__)
    flags.add_argument("--jobs", type=int, choices=range(1, 25), default=8)
    flags.add_argument("--chain", type=int, choices=range(16))
    flags.add_argument("--generate", action="store_true")
    flags.add_argument("--fixture", action="store_true")
    flags.add_argument("--prior", type=Path)
    flags.add_argument("--save-prior", action="store_true")
    run(flags.parse_args())
