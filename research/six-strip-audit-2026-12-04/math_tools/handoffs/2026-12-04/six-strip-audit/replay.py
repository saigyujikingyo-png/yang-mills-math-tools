"""Generate or replay the frozen six-cube Wilson rows on an independent CPU stream."""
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
UP = HERE.parent / "denom48"
SPEC = json.loads((HERE / "design.json").read_bytes())["cohort"]

def build(work):
    src = (UP / "observe.cpp").read_text()
    for old, new in (("L=4, V=64", "L=6, V=L*L*L"),
                     ("=sum/8;", "=sum/std::sqrt(double(V));"),
                     ("*p[0]/8;", "*p[0]/std::sqrt(double(V));")):
        if src.count(old) != 1:
            raise ValueError("upstream six-cube adaptation no longer matches")
        src = src.replace(old, new)
    src = src.split("void historical_fixture()", 1)[0] + "}\n"
    (work / "six_denominator.inc").write_text(src)
    (work / "local_tile.hpp").write_bytes((UP / "local_tile.hpp").read_bytes())
    bundle = UP / "wilson-inputs.zip"
    if sha256(bundle.read_bytes()).hexdigest() != "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339":
        raise ValueError("wrong Wilson field engine")
    with ZipFile(bundle) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp","slabs/heatbath.cpp","field.hpp"):
            p=work/name
            p.parent.mkdir(parents=True,exist_ok=True)
            p.write_bytes(z.read(name))
    exe=work/"read-six"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-march=x86-64-v3","-I",str(work),
                    str(HERE/"observe.cpp"),"-o",str(exe)],check=True)
    subprocess.run([exe,"--fixture"],check=True)
    return exe

def one(exe,ch):
    c=SPEC
    args=[ch,c["frames"],c["warm"],c["stride"],c["epochs"],c["middle_draws"],c["outer_seed"],c["inner_seed"]]
    raw=np.frombuffer(subprocess.check_output([exe,*map(str,args)]),dtype="<f8")
    data=raw.reshape(c["frames"],2+48*(15+36))
    rows=data[:,2:].reshape(c["frames"],48,51)
    return (data[:,:2].astype("<u4"),rows[:,:,:15].reshape(c["frames"],48,5,3),
            rows[:,:,15:].reshape(c["frames"],48,3,2,6))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate",action="store_true")
    p.add_argument("--jobs",type=int,choices=range(1,25),default=6)
    p.add_argument("--chain",type=int,choices=range(24))
    args=p.parse_args()
    dataset=HERE/"frames.npz"
    if args.generate and (dataset.exists() or args.chain is not None):
        p.error("generation uses all 24 chains and a new archive")
    chosen=range(SPEC["chains"]) if args.chain is None else [args.chain]
    with TemporaryDirectory(prefix="wilson-six-strip-") as td:
        exe=build(Path(td))
        print("Six-cube plaquette gauge, old walls, direct loops and reflection fixtures passed",flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            tasks={pool.submit(one,exe,ch):ch for ch in chosen}
            rows={}
            for task in as_completed(tasks):
                rows[tasks[task]]=task.result()
                print(f"Completed {len(rows)}/{len(chosen)} chains",flush=True)
    keys=("ids","arms","planes")
    if args.generate:
        with dataset.open("xb") as out:
            np.savez_compressed(out,**{k:np.stack([rows[ch][j] for ch in chosen]) for j,k in enumerate(keys)})
    else:
        with np.load(dataset,allow_pickle=False) as z:
            for ch in chosen:
                for j,k in enumerate(keys):
                    np.testing.assert_array_equal(z[k][ch],rows[ch][j])
        print("All selected parent identifiers and raw rows reproduced bitwise")

if __name__=="__main__":
    main()
