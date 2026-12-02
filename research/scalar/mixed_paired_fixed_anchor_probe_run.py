"""Build the unmodified fixed-arm kernel and run the preregistered roots and temperatures."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time


HERE = Path(__file__).resolve().parent
DATA = HERE / "mixed_paired_fixed_anchor_probe_data"
BINARY = Path("/tmp/ym-fixed-anchor-force")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(data):
    parent = HERE / "mixed_paired_reflected_seams.cpp"
    source = parent.read_bytes()
    delimiter = b"\nint main(int argc,char** argv){"
    assert source.count(delimiter) == 1
    body = HERE / "mixed_paired_fixed_anchor_probe.cpp"
    with tempfile.TemporaryDirectory(prefix="ym-fixed-force-") as tmp:
        (Path(tmp) / "ym_reflected_seams_core.hpp").write_bytes(source.split(delimiter)[0] + b"\n")
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-I", tmp, "-I", HERE,
                        body, "-o", BINARY], check=True)
    check = subprocess.check_output([BINARY, "check"], text=True).strip()
    sources = [parent, HERE / "mixed_paired_internal_response.cpp", HERE.parent / "slabs/heatbath.cpp",
               body, data / "design.md", Path(__file__).resolve()]
    meta = dict(check=check, sources={p.name: sha(p) for p in sources})
    manifest = data / "run.json"
    if manifest.exists():
        assert json.loads(manifest.read_text()) == meta
    else:
        manifest.write_text(json.dumps(meta, indent=2) + "\n")
    print(check, flush=True)


def root_path(data, i):
    return data / f"root{i:02d}.f64"


def node_path(data, i, j):
    return data / f"root{i:02d}_s{j}.csv.gz"


def run_root(data, i):
    path = root_path(data, i)
    if path.exists():
        assert path.stat().st_size == 12 * 12**3 * 4 * 8
        return
    partial = path.with_suffix(".part")
    subprocess.run([BINARY, "root", str(i), partial], check=True)
    assert partial.stat().st_size == 12 * 12**3 * 4 * 8
    partial.replace(path)


def run_node(data, i, j):
    path = node_path(data, i, j)
    if path.exists():
        assert len(gzip.decompress(path.read_bytes()).splitlines()) == 641
        return
    out = subprocess.check_output([BINARY, "node", str(i), str(j), root_path(data, i)])
    assert len(out.splitlines()) == 641 and out.startswith(b"root,stratum,stream,swap,step,s,")
    temp = path.with_suffix(".part")
    temp.write_bytes(gzip.compress(out, compresslevel=5, mtime=0))
    temp.replace(path)


def produce(data, workers):
    start = time.monotonic()
    build(data)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        roots = {pool.submit(run_root, data, i): i for i in range(24)}
        nodes = {}
        for count, job in enumerate(as_completed(roots), 1):
            job.result()
            i = roots[job]
            for j in range(4):
                nodes[pool.submit(run_node, data, i, j)] = (i, j)
            if count % 4 == 0:
                print(f"{count}/24 roots {time.monotonic()-start:.1f}s", flush=True)
        for count, job in enumerate(as_completed(nodes), 1):
            job.result()
            if count % 8 == 0:
                print(f"{count}/96 temperatures {time.monotonic()-start:.1f}s", flush=True)
    files = [root_path(data, i) for i in range(24)]
    files.extend(node_path(data, i, j) for i in range(24) for j in range(4))
    (data / "data_sha256.json").write_text(json.dumps({p.name:sha(p) for p in files}, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["build", "run"])
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--workers", type=int, choices=range(1, 17), default=10)
    args = parser.parse_args()
    if args.mode == "build":
        build(args.data)
    else:
        produce(args.data, args.workers)
