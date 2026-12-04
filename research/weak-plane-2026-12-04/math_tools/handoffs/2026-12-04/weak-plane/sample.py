"""Rebuild the two fixed batches into a fresh directory and check original chain anchors."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
UP = HERE.parent / "prefix34-measure"
sys.path.insert(0, str(UP))
from produce import build, DESIGN

NAMES = ["M1", "M2", "Q1", "Q2", "D11", "D12", "D22"]
NAMES += [p+s for p in ("W", "Hcolor", "H2", "H6", "Hmirror") for s in ("MM", "MQ", "QQ")]
NAMES += ["rawM1", "rawM2", "rawQ1", "rawQ2", "singleQ2", "rawD11"]
BATCH = {"replay": (12,16,DESIGN["fresh_outer_seed_base"],DESIGN["branch_seed_base"]),
         "new": (24,48,775491064083217,441390923167837)}

def digest(a):
    return sha256(np.asarray(a, dtype="<f8").tobytes()).hexdigest()

def verify_replay(replay):
    with np.load(UP/"plane-frames.npz",allow_pickle=False) as arc:
        old = arc["fresh"] if "fresh" in arc else arc["plane"]
    columns = ((0,1),(4,2),(7,0),(10,3),(13,14),(22,4),(27,5))
    return [float(np.max(np.abs(replay[...,i]-old[...,j]))) for i,j in columns]

def run(folder,jobs):
    folder.mkdir(exist_ok=False)
    exe=build(folder,HERE/"measure.cpp")
    keys=[(stage,l,i) for stage,(nc,*_) in BATCH.items() for i in range(nc) for l in (6,4)]
    def one(key):
        stage,l,i=key
        _,nf,outseed,inseed=BATCH[stage]
        args=[l,i,nf,320,5,outseed,inseed]
        path=folder/f"{stage}-{l}-{i}.raw"
        with path.open("xb") as out:
            subprocess.run([str(exe),*map(str,args)],stdout=out,check=True)
        vals=np.fromfile(path,dtype="<f8").reshape(nf,len(NAMES))
        if not np.isfinite(vals).all(): raise ValueError(path)
        return key,vals
    with ThreadPoolExecutor(jobs) as pool:
        rows=dict(pool.map(one,keys))
    data={s:np.array([[rows[s,l,i] for i in range(nc)] for l in (4,6)]) for s,(nc,*_) in BATCH.items()}
    diffs=verify_replay(data["replay"])
    assert max(diffs)<3e-13,diffs
    print("upstream framewise maximum errors",diffs,flush=True)
    np.savez_compressed(folder/"weak.npz",**data,columns=NAMES)
    if (HERE/"weak.npz").is_file():
        with np.load(HERE/"weak.npz",allow_pickle=False) as reference:
            for s in data:
                for i in range(2):
                    for j in range(BATCH[s][0]):
                        assert digest(data[s][i,j])==digest(reference[s][i,j]),(s,i,j)
        print("72 of 72 stream hashes match")
    for s,a in data.items():print(s,a.shape,digest(a),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--jobs",type=int,default=6)
    opts=parser.parse_args()
    if opts.jobs<1:parser.error("positive --jobs required")
    run(opts.output.resolve(),opts.jobs)
