"""Rebuild finite-circle spatial covariances using the pinned original Wilson code."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import json
import subprocess
import numpy as np

HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("prefix34",HERE.parent/"prefix34-measure/produce.py")
original=module_from_spec(spec)
spec.loader.exec_module(original)
cfg=json.loads((HERE/"design.json").read_text())

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--jobs",type=int,default=4)
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    exe=original.build(args.output.resolve(),HERE/"observe.cpp")
    def one(job):
        side,i,anchor=job
        n=1 if anchor else cfg["frames"]
        seed=original.DESIGN["fresh_outer_seed_base"] if anchor else cfg["seed"]
        raw=subprocess.check_output([str(exe),*map(str,(side,i,n,cfg["warmup"],cfg["stride"],seed))])
        array=np.frombuffer(raw,dtype="<f8").reshape(n,5,1+side//2)
        if not np.isfinite(array).all():
            raise ArithmeticError(job)
        return array
    jobs=[(side,i,False) for i in range(cfg["chains"]) for side in cfg["sides"]]
    jobs.extend((side,0,True) for side in cfg["sides"])
    with ThreadPoolExecutor(args.jobs) as pool:
        values=dict(zip(jobs,pool.map(one,jobs)))
    record={}
    with np.load(original.HERE/"frames.npz",allow_pickle=False) as ref:
        for j,side in enumerate(cfg["sides"]):
            record["L"+str(side)]=np.array([values[side,i,False] for i in range(cfg["chains"])])
            anchor=values[side,0,True][0,:3,0]
            np.testing.assert_allclose(anchor,ref["fresh"][j,0,0,:3],rtol=0,atol=4.e-13)
            record["anchor"+str(side)]=anchor
    np.savez_compressed(args.output/"frames.npz",**record)
if __name__=="__main__": main()
