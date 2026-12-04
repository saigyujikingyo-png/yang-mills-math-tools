"""Generate new Wilson outer chains using the pinned plaquette integrator."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from importlib.util import spec_from_file_location, module_from_spec
import json
from pathlib import Path
import subprocess
import numpy as np

HERE=Path(__file__).resolve().parent
spec=spec_from_file_location("prefix34",HERE.parent/"prefix34-measure/produce.py")
original=module_from_spec(spec)
spec.loader.exec_module(original)
design=json.loads((HERE/"paired-design.json").read_text())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("--jobs",type=int,default=4)
    args=p.parse_args()
    if args.jobs<1: p.error("worker count must be positive")
    out=args.directory.resolve()
    out.mkdir(exist_ok=False)
    exe=original.build(out,HERE/"paired.cpp")
    def run(job):
        side,i,anchor=job
        n=1 if anchor else design["frames"]
        seed=original.DESIGN["fresh_outer_seed_base"] if anchor else design["seed"]
        data=subprocess.check_output([str(exe),*map(str,(side,i,n,design["warmup"],design["stride"],seed))])
        arr=np.frombuffer(data,dtype="<f8").reshape(n,21)
        assert np.isfinite(arr).all()
        return arr
    jobs=[(s,i,False) for i in range(design["chains"]) for s in design["sides"]]
    jobs.extend((s,0,True) for s in design["sides"])
    with ThreadPoolExecutor(args.jobs) as pool:
        byjob=dict(zip(jobs,pool.map(run,jobs)))
    streams=np.array([[byjob[s,i,False] for i in range(design["chains"])] for s in design["sides"]])
    anchors=np.array([byjob[s,0,True][0] for s in design["sides"]])
    with np.load(original.HERE/"frames.npz",allow_pickle=False) as ref:
        np.testing.assert_allclose(anchors[:,18:],ref["fresh"][:,0,0,:3],rtol=0,atol=1e-13)
    np.savez_compressed(out/"paired.npz",streams=streams,anchors=anchors)
    print(streams.shape,flush=True)

if __name__=="__main__": main()
