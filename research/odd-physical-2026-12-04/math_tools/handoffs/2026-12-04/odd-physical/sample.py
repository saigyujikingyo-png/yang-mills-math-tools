"""Frozen Wilson mother Gram, shifted odd wave and six same-field trial responses."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import argparse
import subprocess
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"prefix34-measure"))
from produce import build

CASES={"train":(24,24,739361540052127),"test":(48,64,831742512973763)}
NAMES=[f"W{i}{j}" for i in range(6) for j in range(i,6)]+[f"C{i}{j}" for i in range(6) for j in (1,2)]
NAMES+=["D11","D12","D22","U11","U12","U22","anchorC","anchorD"]
digest=lambda a:sha256(np.asarray(a,dtype="<f8").tobytes()).hexdigest()

def run(folder,jobs):
    folder.mkdir(exist_ok=False);exe=build(folder,HERE/"odd.cpp")
    def one(key):
        stage,l,i=key;_,nf,base=CASES[stage]
        out=subprocess.run([str(exe),str(l),str(i),str(nf),str(base)],check=True,stdout=subprocess.PIPE)
        return key,np.frombuffer(out.stdout,"<f8").reshape(nf,len(NAMES))
    keys=[(k,l,i) for k,(nc,*_) in CASES.items() for i in range(nc) for l in (6,4)]
    with ThreadPoolExecutor(jobs) as pool:rows=dict(pool.map(one,keys))
    arrays={k:np.array([[rows[k,l,i] for i in range(nc)] for l in (4,6)]) for k,(nc,*_) in CASES.items()}
    with np.load(HERE.parent/"reflection-innovation/direct-frames.npz",allow_pickle=False) as old:
        ref=next(old[a] for a in old if old[a].shape[:3]==(2,24,24))
        diff=np.max(abs(arrays["train"][...,-2:]-ref[...,11:13]))
        assert diff<1e-12,diff
        print("Two original framewise anchors",diff,flush=True)
    assert all(np.isfinite(a).all() for a in arrays.values())
    np.savez_compressed(folder/"odd-physical.npz",columns=NAMES,**arrays)
    if (HERE/"odd-physical.npz").is_file():
        with np.load(HERE/"odd-physical.npz",allow_pickle=False) as chk:
            for k,a in arrays.items():
                assert all(digest(u)==digest(v) for aa,bb in zip(a,chk[k],strict=True) for u,v in zip(aa,bb,strict=True))
        print("All 144 complete chains match",flush=True)
    for k,a in arrays.items():print(k,a.shape,digest(a))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("output",type=Path);p.add_argument("--jobs",type=int,default=6)
    a=p.parse_args()
    if a.jobs<1:p.error("positive --jobs required")
    run(a.output.resolve(),a.jobs)
