"""Replay the frozen original fields and the new true-endpoint bridge branches."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path
import json
import subprocess
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "measure44"
CFG = json.loads((HERE / "design.json").read_text())
PINS = {"observe.cpp":"87a2a2276462b88137b5181e644ad71f7af648e2ccd88546dbf29d68ee15f200",
        "local_tile.hpp":"a34834f2128da75766876607d7207949f28a50c6e921ac6d06332b5483fecd70",
        "wilson-inputs.zip":"fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"}

def build(work):
    for file, pin in PINS.items():
        assert sha256((SRC / file).read_bytes()).hexdigest() == pin
    with ZipFile(SRC / "wilson-inputs.zip") as archive:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            dest = work / name
            dest.parent.mkdir(exist_ok=True, parents=True)
            dest.write_bytes(archive.read(name))
    code = (SRC / "observe.cpp").read_text()
    for anchor in ("int L=4,", "columns=100;", "Row frame(", "    return row;"):
        assert code.count(anchor) == 1
    code = code.replace("int L=4,", "int L=SIDE,").replace("columns=100;", "columns=119;")
    code = code.replace("Row frame(", '#include "bridge.inc"\n\nRow frame(')
    code = code.replace("    return row;", "    endpoint_rows(box,parent,offset,seed,avg,row);\n    return row;")
    cpp = work / "reader.cpp"
    cpp.write_text(code)
    for side in (4,6):
        exe = work / f"read-{side}"
        subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-fno-tree-vectorize",
                        f"-DSIDE={side}", "-I", str(work), "-I", str(SRC), "-I", str(HERE),
                        str(cpp), "-o", str(exe)], check=True)
        subprocess.run([exe, "--geometry"], check=True)

def audit(data):
    four, six = data
    # Responses also admit the upstream ordering of the four signed terms.
    np.testing.assert_allclose(data[:,:,:,100:108], data[:,:,:,0:8], atol=2e-14, rtol=0)
    np.testing.assert_allclose(data[:,:,:,113], data[:,:,:,59], atol=2e-14, rtol=0)
    with np.load(HERE / "anchors.npz", allow_pickle=False) as anchors:
        np.testing.assert_array_equal(four[:,:,:100], anchors["four"])
        np.testing.assert_array_equal(six[:,:,62:64], anchors["six_ids"])
    assert np.isfinite(data).all() and data.shape == (2,8,12,119)

def run(args):
    work = args.directory.resolve()
    work.mkdir(parents=True, exist_ok=False)
    build(work)
    rows = {}
    def chain(cfg, i):
        vals = [i, cfg["frames"], cfg["warmup"], cfg["stride"], cfg["draws"], cfg["outer"], cfg["inner"]]
        out = subprocess.check_output([work / f"read-{cfg['L']}", *map(str, vals)])
        return np.frombuffer(out, dtype="<f8").reshape(cfg["frames"],119)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = {pool.submit(chain, cfg, i):(cfg["L"],i)
                 for i in range(8) for cfg in [CFG["four"], CFG["six"]]}
        for future in as_completed(tasks):
            key = tasks[future]
            rows[key] = future.result()
            np.save(work / ("chain-%d-%d.npy" % key), rows[key], allow_pickle=False)
            print(f"replayed L={key[0]} chain={key[1]}", flush=True)
    data = np.array([[rows[L,i] for i in range(8)] for L in (4,6)])
    audit(data)
    if args.save:
        with args.save.open("xb") as out:
            np.savez_compressed(out, frames=data)
    else:
        with np.load(HERE / "frames.npz", allow_pickle=False) as arch:
            np.testing.assert_array_equal(data, arch["frames"])
    print("all archived frames", sha256(data.tobytes()).hexdigest(), flush=True)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--jobs", type=int, default=6, choices=range(1,17))
    p.add_argument("--save", type=Path)
    run(p.parse_args())
