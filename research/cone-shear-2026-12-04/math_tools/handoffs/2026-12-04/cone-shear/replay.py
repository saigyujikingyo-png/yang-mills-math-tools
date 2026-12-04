"""Regenerate the matched Wilson clover streams in a new directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import subprocess

import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("wilson_build",HERE.parent/"prefix34-measure"/"produce.py")
builder=importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)
design=json.loads((HERE/"design.json").read_text())


def run(directory, workers, verify):
    directory.mkdir(parents=True,exist_ok=False)
    exe=builder.build(directory.resolve(), HERE/"observe.cpp")
    def sample(task):
        l,n,d,c=task
        args=(l,n,d,c,design["frames"],design["warm"],design["stride"],design["seed"])
        raw=subprocess.check_output([str(exe),*map(str,args)])
        frame=np.frombuffer(raw,dtype="<f8").reshape(design["frames"],2,5,2)
        if not np.isfinite(frame).all():
            raise ValueError(task)
        return frame
    tasks=[(l,n,d,c) for c in range(design["chains"]) for l,n,d,_ in design["boxes"]]
    with ThreadPoolExecutor(workers) as pool:
        frames=dict(zip(tasks,pool.map(sample,tasks)))
    output=directory/"frames.npz"
    np.savez_compressed(output,**{str(l):np.stack([frames[l,n,d,c] for c in range(design["chains"])])
                                      for l,n,d,_ in design["boxes"]})
    if verify and (HERE/"frames.npz").read_bytes()!=output.read_bytes():
        raise ValueError("archive mismatch")
    print("frames",len(tasks)*design["frames"],"sha256",sha256(output.read_bytes()).hexdigest(),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--jobs",type=int,default=6)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    run(args.directory,args.jobs,args.verify)

