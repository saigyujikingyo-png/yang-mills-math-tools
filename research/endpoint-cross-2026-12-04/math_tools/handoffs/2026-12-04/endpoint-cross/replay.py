"""Rebuild the original Wilson heat-bath and replay preassigned external chains."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import numpy as np

HERE = Path(__file__).resolve().parent
DESIGN_HASH = "3420bb98c4b8e7bfd598e21779383e59c5dd8be0d68321d8618afbd419632699"

def run(directory, mode, jobs):
    raw = (HERE / "design.json").read_bytes()
    assert sha256(raw).hexdigest() == DESIGN_HASH
    design = json.loads(raw)
    cfg = design["sampling"]
    engine = HERE.parent / "strip45/wilson-inputs.zip"
    assert sha256(engine.read_bytes()).hexdigest() == design["engine_sha256"]
    with ZipFile(engine) as archive:
        for name in ("field.hpp", "slabs/heatbath.cpp", "scalar/mixed_paired_free_arc_boundary.cpp"):
            dest = directory / name
            dest.parent.mkdir(exist_ok=True, parents=True)
            dest.write_bytes(archive.read(name))
    exe = directory / "endpoint"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(directory),str(HERE/"observe.cpp"),"-o",str(exe)],check=True)
    subprocess.run([str(exe),"--audit"],check=True)
    chain_ids = range(cfg["chains"]) if mode != "sample" else [0, cfg["chains"]-1]
    def one(key):
        l,q,ch = key
        output = subprocess.check_output([str(exe), *map(str, (l,q,ch,cfg["warm_sweeps"],cfg["stride"],cfg["frames"],cfg["seed"]))])
        rows = np.frombuffer(output,dtype="<f8").reshape(cfg["frames"],23)
        assert np.isfinite(rows).all()
        return key,rows
    results = {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(one,(l,q,ch)) for ch in chain_ids for l in (4,6) for q in (4,16)]
        for task in as_completed(futures):
            key, rows = task.result()
            results[key] = rows
            if len(results)%8 == 0:
                print("chains",len(results),"/",len(futures),flush=True)
    blocks = {f"L{l}q{q}":np.array([results[l,q,ch] for ch in chain_ids])
              for l in (4,6) for q in (4,16)}
    if mode=="generate":
        output=directory/"frames.npz"
        np.savez_compressed(output,**blocks)
        print(output,flush=True)
    else:
        with np.load(HERE/"frames.npz",allow_pickle=False) as original:
            for name, rows in blocks.items():
                np.testing.assert_array_equal(rows,original[name][list(chain_ids)])
        print(sum(len(b)*len(b[0]) for b in blocks.values()),"original frames reproduced")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("sample","all","generate"))
    parser.add_argument("--out",type=Path)
    parser.add_argument("--jobs",type=int,choices=range(1,13),default=4)
    args=parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True,exist_ok=False)
        run(args.out.resolve(),args.mode,args.jobs)
    elif args.mode=="generate":
        parser.error("generation requires a fresh --out directory")
    else:
        with TemporaryDirectory() as td:
            run(Path(td),args.mode,args.jobs)

