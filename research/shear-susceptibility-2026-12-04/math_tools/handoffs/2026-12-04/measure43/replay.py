"""Replay original periodic Wilson fields and read all frozen Fourier moments."""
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
DESIGN_HASH = "f560afcded42b10666709be3d1a4a509908f850ca02125400783d804b1383dcc"
LONG_HASH = "52a1be752148df09e953ef3118bb2d7b6adc671c8f44b25911f668efd9819c11"
ENGINE_HASH = "2e1eede81c26ec07a576ba61ebf153def70039d0308ad93596366cef82b3ffb1"


def verified_file(path, digest):
    body = path.read_bytes()
    if sha256(body).hexdigest() != digest:
        raise ValueError(f"hash mismatch for {path.name}")
    return body


def build(work, source):
    with ZipFile(BytesIO(verified_file(HERE/"engine.zip", ENGINE_HASH))) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            dest = work/name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(z.read(name))
        arm = z.read("arms.cpp")
    # Use the original shared-plaquette joint integral, with its own hard cutoffs.
    first = arm.index(b"Products coeff(")
    last = arm.index(b"Three read(", first)
    decl = b"constexpr int deg=16, depth=32;\nusing Products=std::array<double,deg+2>;\n"
    (work/"four-links.hpp").write_bytes(decl + arm[first:last])
    if source.name == "diameter.cpp":
        observer = (HERE/"observe.cpp").read_bytes()
        library,sep,_ = observer.partition(b"\nint main(int argc, char** argv)")
        if not sep:
            raise ValueError("could not locate the frozen Fourier reader entry point")
        (work/"wave-reader.hpp").write_bytes(library)
    executable = work/source.stem
    subprocess.run(["g++", "-std=c++17", "-O3", "-fno-tree-vectorize", "-ffp-contract=off",
                    "-I", str(work), str(source), "-o", str(executable)], check=True)
    subprocess.run([str(executable), "--check"], check=True)
    return executable


def run(args):
    prefix = "long-" if args.long else ""
    cfg = json.loads(verified_file(HERE/(prefix+"design.json"), LONG_HASH if args.long else DESIGN_HASH))
    work = args.directory.resolve()
    work.mkdir(exist_ok=False)
    exe = build(work, HERE/("diameter.cpp" if args.space else "observe.cpp"))
    if args.mode == "geometry":
        return
    geoms = [tuple(geometry) for geometry in cfg["geometries"]]
    chains = range(cfg["chains"]) if args.mode != "sample" else (0, cfg["chains"]-1)
    tasks = [(l,n,chain) for chain in chains for l,n in geoms]
    def job(task):
        l,n,chain = task
        nframes = cfg.get("short_frames",cfg["frames"]) if n == 4 else cfg["frames"]
        cmd = [l,n,chain,nframes,cfg["warmup"],cfg["stride"],cfg["inner_draws"],
               cfg["outer_seed"],cfg["inner_seed"]]
        buffer = subprocess.check_output([str(exe), *map(str,cmd)])
        width = 5 if args.space else 5*(1+l//2)+4
        arr = np.frombuffer(buffer,dtype="<f8").reshape(nframes,width)
        if not np.isfinite(arr).all():
            raise ValueError(f"nonfinite output for {task}")
        np.save(work/f"{l}-{n}-{chain}.npy",arr,allow_pickle=False)
        return arr
    filename = prefix+("diameter.npz" if args.space else "frames.npz")
    if args.mode != "produce":
        with np.load(HERE/filename,allow_pickle=False) as z:
            previous = {key:z[key] for key in z.files}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        jobs = {pool.submit(job, task):task for task in tasks}
        result = {}
        for count, finished in enumerate(as_completed(jobs), 1):
            l,n,chain=jobs[finished]
            arr=finished.result()
            if args.mode != "produce" and arr.tobytes()!=previous[f"L{l}_N{n}"][chain].tobytes():
                raise ValueError(f"raw-bit replay mismatch for {l},{n},{chain}")
            result[l,n,chain]=arr
            if count%10==0 or count==len(tasks):
                print(f"{count}/{len(tasks)} full outer chains",flush=True)
    if args.mode == "produce":
        arrays = {f"L{l}_N{n}":np.stack([result[l,n,c] for c in chains]) for l,n in geoms}
        np.savez_compressed(work/filename, **arrays)
    print("verified original geometry and recorded outer-chain frames", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path,help="new temporary output directory")
    parser.add_argument("--mode", choices=["geometry","sample","full","produce"], default="sample")
    parser.add_argument("--space",action="store_true",help="contract opposite spatial planes directly")
    parser.add_argument("--long",action="store_true",help="use the independent, longer warmup cohort")
    parser.add_argument("--jobs",type=int,choices=range(1,25),default=4)
    run(parser.parse_args())
