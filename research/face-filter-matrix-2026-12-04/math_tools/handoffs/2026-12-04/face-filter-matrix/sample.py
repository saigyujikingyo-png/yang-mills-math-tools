"""Replay untouched outer chains with independent temporal arms and an old-pinned fork."""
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
CONFIG = json.loads((HERE / "design.json").read_text())
ENGINE = "fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"

def build(work, side):
    engine = HERE / "engine.zip"
    assert sha256(engine.read_bytes()).hexdigest() == ENGINE
    with ZipFile(engine) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp", "slabs/heatbath.cpp", "field.hpp"):
            target = work / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(z.read(name))
    exe = work / ("m" + str(side))
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-march=x86-64-v3",
                    "-DBOX_SIDE=" + str(side), "-I" + str(work), str(HERE/"measure.cpp"), "-o", str(exe)],check=True)
    subprocess.run([str(exe), "--fixture"], check=True)
    return exe

def run(exe, side, cohort, ch):
    d=CONFIG[cohort]
    args=[ch,d["frames"],CONFIG["warm"],CONFIG["stride"],d["outer"],d["inner"],d["fork"]]
    raw=np.frombuffer(subprocess.check_output([str(exe), *map(str,args)]),dtype="<f8")
    rows=raw.reshape(d["frames"],2+8*(53*side+8))
    cuts=rows[:,2:].reshape(-1,8,53*side+8)
    return dict(ids=rows[:,:2].astype("<u4"), central=cuts[:,:,:4*side].reshape(-1,8,side,4),
                old=cuts[:,:,4*side:5*side], arms=cuts[:,:,5*side:53*side].reshape(-1,8,2,2,3,side,4),
                forks=cuts[:,:,53*side:].reshape(-1,8,2,4))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=8, choices=range(1,25))
    p.add_argument("--cohort",choices=("train","confirm"),default="confirm")
    p.add_argument("--chain",type=int)
    p.add_argument("--produce",action="store_true")
    p.add_argument("--fixture",action="store_true")
    p.add_argument("--work",type=Path)
    args=p.parse_args()
    c=args.cohort
    if args.produce and args.chain is not None:p.error("produce the whole cohort")
    if args.produce and c=="confirm" and not (HERE/"weights.json").is_file():p.error("frozen training file required")
    if args.work:args.work.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(prefix="wilson-face-filter-") as temp:
        work=args.work or Path(temp)
        exes={side:build(work,side) for side in CONFIG["side"]}
        if args.fixture:return
        chains=[args.chain] if args.chain is not None else list(range(CONFIG[c]["chains"]))
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            tasks={pool.submit(run,exes[side],side,c,ch):(side,ch) for ch in chains for side in CONFIG["side"]}
            results={}
            for i,task in enumerate(as_completed(tasks),1):
                results[tasks[task]]=task.result()
                print(f"{c}: {i}/{len(tasks)}",flush=True)
        for side in CONFIG["side"]:
            file=HERE/f"{c}-{side}.npz"
            if args.produce:
                with file.open("xb") as out:
                    np.savez_compressed(out,**{k:np.stack([results[side,ch][k] for ch in chains]) for k in results[side,chains[0]]})
            else:
                with np.load(file,allow_pickle=False) as ref:
                    for ch in chains:
                        for key,val in results[side,ch].items():
                            np.testing.assert_array_equal(ref[key][ch],val)
if __name__=="__main__":main()
