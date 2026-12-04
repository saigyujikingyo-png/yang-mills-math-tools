"""Replay the independently seeded odd-channel rows and the prior same-frame anchors."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.util
import json
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "prefix34-measure"
DESIGN = json.loads((HERE / "design.json").read_text())
spec = importlib.util.spec_from_file_location("prefix34_produce", OLD / "produce.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)


def replay(folder, jobs, direct=False):
    run_design = json.loads((HERE/"direct-design.json").read_text()) if direct else DESIGN
    exe = base.build(folder, HERE / ("direct.cpp" if direct else "odd.cpp"))
    jobspec = [(side,chain,False) for chain in range(run_design["chains"]) for side in run_design["L"]]
    jobspec += [(side,0,True) for side in run_design["L"]]
    def run(job):
        side, chain, old = job
        frames = 1 if old else run_design["frames"]
        seed = base.DESIGN["fresh_outer_seed_base"] if old else run_design["seed"]
        args = [side,chain,frames,run_design["warmup"],run_design["stride"],seed]
        output = subprocess.check_output([str(exe),*map(str,args)])
        arr = np.frombuffer(output, dtype="<f8").reshape(frames,13 if direct else 16)
        assert np.isfinite(arr).all()
        print("replayed", side, chain, "anchor" if old else "new", flush=True)
        return arr
    with ThreadPoolExecutor(jobs) as pool:
        rows = dict(zip(jobspec,pool.map(run,jobspec)))
    anchors = np.array([rows[b,0,True][0] for b in run_design["L"]])
    with np.load(OLD/"frames.npz",allow_pickle=False) as ref:
        expected = ref["fresh"][:,0,0,:3]
    np.testing.assert_allclose(anchors[:,[0,11,12] if direct else [0,12,13]],expected,rtol=0,atol=1e-13)
    data = np.array([[rows[b,i,False] for i in range(run_design["chains"])] for b in run_design["L"]])
    path = folder/("direct-frames.npz" if direct else "odd-frames.npz")
    np.savez_compressed(path,data=data,anchors=anchors)
    print(path, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--direct",action="store_true")
    args=parser.parse_args()
    if args.jobs<1:
        parser.error("at least one worker required")
    args.folder.mkdir(exist_ok=False)
    replay(args.folder.resolve(),args.jobs,args.direct)

