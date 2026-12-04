"""Generate or replay the signed whole-chain rows in the publicly frozen design."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

import numpy as np

HERE=Path(__file__).resolve().parent
DESIGN=HERE/"design.json"
ENGINE=HERE.parent/"strip45/wilson-inputs.zip"
PLAN_PIN="7e62d5b59b8e931016da332200e1f93d176110b5e64f7fd33e7dcb2de4659f9f"
ENGINE_PIN="fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339"
FOUR_PIN="1c291fbaee7870b8d56745ce7166390967aee4720c05e9f09b73c966462eaab1"

def prepare_engine(work):
    assert sha256(ENGINE.read_bytes()).hexdigest()==ENGINE_PIN
    with ZipFile(ENGINE) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp","slabs/heatbath.cpp","field.hpp"):
            dest=work/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(z.read(name))

def compile_all(work,step):
    prepare_engine(work)
    for L in (4,6,8):
        exe=work/f"observe-{L}"
        subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                        f"-DSIDE={L}",f"-DTIME_STEP={step}","-I",str(work),str(HERE/"observe.cpp"),"-o",exe],check=True)
        subprocess.run([exe,"--fixture"],check=True)

def run(a):
    assert sha256(DESIGN.read_bytes()).hexdigest()==PLAN_PIN
    design=json.loads(DESIGN.read_text())
    if a.step==4:
        path=HERE/"four-step-design.json"
        assert sha256(path.read_bytes()).hexdigest()==FOUR_PIN
        design=json.loads(path.read_text())
        assert design["inherits"]==PLAN_PIN
    cfg=design["sampling"]
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    compile_all(work,a.step)
    if a.fixture:
        return
    chains=(0,cfg["chains"]-1) if a.sample else range(cfg["chains"])
    rows={}
    def job(L,ch):
        cmds=[ch,cfg["frames"],cfg["warmup"],cfg["stride"],cfg["outer_seed"],cfg["inner_seed"]]
        data=subprocess.check_output([work/f"observe-{L}",*map(str,cmds)])
        arr=np.frombuffer(data,dtype="<f8").reshape(cfg["frames"],28)
        assert np.isfinite(arr).all()
        np.save(work/f"L{L}-chain{ch:02}.npy",arr,allow_pickle=False)
        return arr
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        futures={pool.submit(job,L,ch):(L,ch) for ch in chains for L in design["boxes"]}
        for future in as_completed(futures):
            key=futures[future]
            rows[key]=future.result()
            print("replayed L=%d chain=%02d"%key,flush=True)
    data=np.array([[rows[L,ch] for ch in chains] for L in design["boxes"]])
    fingerprints=data[:,:,:,:2].reshape(-1,2)
    assert len(np.unique(fingerprints,axis=0))==len(fingerprints)
    if a.save:
        assert not a.sample
        with a.save.open("xb") as f:
            np.savez_compressed(f,frames=data)
    else:
        archive="frames.npz" if a.step==1 else "four-step-frames.npz"
        with np.load(HERE/archive,allow_pickle=False) as z:
            np.testing.assert_array_equal(data,z["frames"][:,list(chains)])
    print("three-box frame bytes",sha256(data.tobytes()).hexdigest(),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--step",type=int,choices=(1,4),default=1)
    p.add_argument("--jobs",type=int,default=8,choices=range(1,25))
    p.add_argument("--save",type=Path)
    p.add_argument("--sample",action="store_true")
    p.add_argument("--fixture",action="store_true")
    run(p.parse_args())
