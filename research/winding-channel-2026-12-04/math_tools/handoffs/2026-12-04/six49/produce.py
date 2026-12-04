"""Cold generation, conditional readout and bitwise replay of the frozen six-cube cohort."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE / "design.json").read_text())["cohort"]
WILSON_PIN = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
DENOM_PIN = "350eb552b90914faea57512acef7808f0c4710dd780c68e5c1a4fd4f926aba1c"
TILE_PIN = "a34834f2128da75766876607d7207949f28a50c6e921ac6d06332b5483fecd70"


def compile_work(work, stage):
    assert sha256((HERE / "design.json").read_bytes()).hexdigest() == "dd4bb284c729bd2e4977683036a1514e491c06f11a1ac9dfd1e9b07087f9d613"
    with ZipFile(HERE / "inputs.zip") as upstream:
        archive, denom, tile = [upstream.read(n) for n in ("wilson-inputs.zip", "observe.cpp", "local_tile.hpp")]
    assert [sha256(x).hexdigest() for x in (archive, denom, tile)] == [WILSON_PIN, DENOM_PIN, TILE_PIN]
    with ZipFile(BytesIO(archive)) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            path = work / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(z.read(name))
    header = denom.decode().split("void sweep(")[0] + "}\n"
    for old, new in [("L=4, V=64", "L=6, V=216"), ("modes=12", "modes=21"),
                     ("sum/8;", "sum/std::sqrt(double(V));")]:
        assert header.count(old) == 1
        header = header.replace(old, new)
    (work / "magnetic.hpp").write_text(header)
    (work / "local_tile.hpp").write_bytes(tile)
    for name in stage:
        subprocess.run(["g++", "-std=c++17", "-O3", "-march=x86-64-v3", "-ffp-contract=off",
                        "-I", str(work), str(HERE / (name + ".cpp")), "-o", str(work / name)], check=True)
    if "observe" in stage:
        subprocess.run([str(work / "observe"), "--fixture"], check=True)


def compress_confirm(frames):
    n, m = frames.shape[:2]
    high = 2+288*3*6*3
    plane = frames[..., 2:high].reshape(n,m,288,3,6,3)
    old, raw, q = np.moveaxis(plane, -1, 0)
    far, mirror = np.roll(q, -1, axis=-1), np.roll(q, 2, axis=-1)
    rows = np.stack([x.mean(axis=(-2,-1)) for x in (far*mirror,raw*raw,old*old,
                    .5*old*(far+mirror),np.roll(raw,-1,axis=-1)*np.roll(raw,2,axis=-1))],axis=-1)
    cut = high+96*3
    return dict(ids=frames[..., :2].astype("<u4"), spatial=rows,
                walls=frames[..., high:cut].reshape(n,m,96,3),
                interior=frames[..., cut:].reshape(n,m,96,2,3,3))


def run(args):
    cfg = CFG
    if args.confirm:
        document = (HERE / "confirmation.json").read_bytes()
        assert sha256(document).hexdigest() == "8ac1be85fef48b8bb383d97a1f9ddb0be16d5cfcc52714a81dafc1ae88975b3c"
        cfg = json.loads(document)["cohort"]
    work = args.scratch
    work.mkdir(exist_ok=True, parents=True)
    stages = ["parents", "observe"] if args.stage == "all" else [args.stage]
    compile_work(work, stages)
    if args.fixture:
        return
    chains = range(cfg["chains"]) if args.chain is None else [args.chain]
    if any(ch<0 or ch>=cfg["chains"] for ch in chains): raise ValueError("chain outside cohort")
    for stage in stages:
        def job(ch):
            parent = work / f"parent-{ch:02d}.bin"
            if stage == "parents":
                cmd = [work / stage, ch, cfg["frames"], cfg["warm"], cfg["stride"],
                       cfg["outer_seed"], parent]
                subprocess.run(list(map(str, cmd)), check=True)
                return
            cmd = [work / stage, ch, cfg["frames"], cfg["inner_draws"], cfg["inner_seed"], parent]
            with (work / f"read-{ch:02d}.bin").open("wb") as out:
                subprocess.run(list(map(str, cmd)), check=True, stdout=out)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            todo = {pool.submit(job, ch): ch for ch in chains}
            for i, future in enumerate(as_completed(todo), 1):
                future.result()
                print(f"{stage} {i}/{len(todo)}", flush=True)
    if "observe" not in stages:
        return
    frames = np.stack([np.fromfile(work / f"read-{ch:02d}.bin", dtype="<f8").reshape(cfg["frames"], -1)
                       for ch in chains])
    archive = HERE / ("confirmation.npz" if args.confirm else "frames.npz")
    data = compress_confirm(frames) if args.confirm else dict(frames=frames)
    if args.save:
        if args.chain is not None:
            raise ValueError("write the complete confirmation cohort")
        with archive.open("xb") as out:
            np.savez_compressed(out, **data)
    else:
        with np.load(archive, allow_pickle=False) as saved:
            for key in data: np.testing.assert_array_equal(data[key], saved[key][list(chains)])
    print(frames.shape, sha256(frames.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--stage", choices=("all", "parents", "observe"), default="all")
    parser.add_argument("--jobs", type=int, choices=range(1, 17), default=4)
    parser.add_argument("--chain", type=int)
    parser.add_argument("--confirm", action="store_true")
    parser.add_argument("--fixture", action="store_true")
    parser.add_argument("--save", action="store_true")
    run(parser.parse_args())
