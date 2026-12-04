"""Compile the pinned Wilson reader and produce or replay the preregistered six-cube chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
UP = HERE.parent / "denom48"
DESIGN = json.loads((HERE / "design.json").read_text())
HASHES = {
    "observe.cpp": "350eb552b90914faea57512acef7808f0c4710dd780c68e5c1a4fd4f926aba1c",
    "local_tile.hpp": "a34834f2128da75766876607d7207949f28a50c6e921ac6d06332b5483fecd70",
    "wilson-inputs.zip": "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339",
}


def build(work):
    for name, digest in HASHES.items():
        assert sha256((UP / name).read_bytes()).hexdigest() == digest, name
    with ZipFile(UP / "wilson-inputs.zip") as archive:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            target = work / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(archive.read(name))
    source = (UP / "observe.cpp").read_text().split("Methods slab(")[0]
    for a, b in [("constexpr int L=4, V=64", "constexpr int L=6, V=L*L*L"),
                 ("sums[3-a-b]=sum/8;", "sums[3-a-b]=sum/std::sqrt(double(V));")]:
        assert source.count(a) == 1
        source = source.replace(a, b)
    (work / "six_engine.hpp").write_text(source + "}\n")
    (work / "local_tile.hpp").write_bytes((UP / "local_tile.hpp").read_bytes())
    exe = work / "six"
    subprocess.run(["g++", "-O3", "-std=c++17", "-ffp-contract=off", "-march=x86-64-v3",
                    "-I", str(work), str(HERE / "six.cpp"), "-o", str(exe)], check=True)
    subprocess.run([str(exe), "--fixture"], check=True)
    return exe


def chain(exe, mode, number):
    c = DESIGN["temporal" if mode == "time" else "spatial"]
    args = [number, c["frames"], c["warmup"], c["stride"], c.get("epochs", 1),
            c.get("midpoint_draws", 1), c["outer_seed"], c.get("inner_seed", 0)]
    raw = subprocess.check_output([str(exe), mode, *map(str, args)])
    geometry = (48, 30) if mode == "time" else (2, 6, 6)
    rows = np.frombuffer(raw, dtype="<f8").reshape(c["frames"], 2 + int(np.prod(geometry)))
    return rows[:, :2].astype("<u4"), rows[:, 2:].reshape(-1, *geometry)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["space", "time", "fixture"])
    parser.add_argument("--produce", action="store_true")
    parser.add_argument("--jobs", type=int, choices=range(1, 33), default=2)
    parser.add_argument("--chains", type=int, nargs="+")
    parser.add_argument("--scratch", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="six-strip-build-") as tmp:
        exe = build(Path(tmp))
        if args.mode == "fixture":
            print("Six-cube plaquettes, winding, gauge, two fixed walls and forward-arm fixtures passed.")
            return
        config = DESIGN["temporal" if args.mode == "time" else "spatial"]
        ids = list(range(config["chains"])) if args.chains is None else args.chains
        target = HERE / (args.mode + ".npz")
        if args.produce and (args.chains is not None or target.exists()):
            parser.error("production must create a new, complete cohort")
        if len(set(ids)) != len(ids) or any(i not in range(config["chains"]) for i in ids):
            parser.error("invalid chain list")
        key = "blocks" if args.mode == "time" else "gram"
        scratch = args.scratch
        ref = None if args.produce else np.load(target, allow_pickle=False)
        if scratch:
            scratch.mkdir(parents=True, exist_ok=True)
        def run(i):
            # Only use resume files tied to the precise source, design and cohort.
            version = sha256((HERE / "six.cpp").read_bytes() + (HERE / "sample.py").read_bytes()
                             + (HERE / "design.json").read_bytes()).hexdigest()[:16]
            save = scratch / f"{args.mode}-{version}-{i}.npz" if scratch else None
            if args.produce and save and save.exists():
                with np.load(save, allow_pickle=False) as cached:
                    return cached["ids"], cached[key]
            idx, val = chain(exe, args.mode, i)
            if args.produce and save:
                partial = save.with_suffix(".partial")
                with partial.open("wb") as out:
                    np.savez(out, ids=idx, **{key: val})
                partial.replace(save)
            return idx, val
        result = {}
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(run, i): i for i in ids}
            for done, future in enumerate(as_completed(futures), 1):
                i = futures[future]
                ix, a = future.result()
                if ref is None:
                    result[i] = ix, a
                else:
                    np.testing.assert_array_equal(ix, ref["ids"][i])
                    np.testing.assert_array_equal(a, ref[key][i])
                print(f"{args.mode} {done}/{len(ids)} complete", flush=True)
        if args.produce:
            ix, vals = (np.stack([result[i][j] for i in ids]) for j in range(2))
            with target.open("xb") as out:
                np.savez_compressed(out, ids=ix, **{key: vals})
        else:
            ref.close()


if __name__ == "__main__":
    main()
