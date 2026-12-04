"""Review the physically scaled rectangle family on two disjoint frozen sets of outer streams."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import numpy as np
from sample import HERE,build,digest

CASES={"train":(24,48,775491064083217),"test":(48,64,907523416099121)}
NAMES=["G1","G2","h1","h2","D11raw","W00","W01","W11","W0h","W1h","Whh","H00","H01","H11","W0k","W1k","Whk","Wkk","H0k","H1k","Hkk"]

def run(output,jobs):
    output.mkdir(exist_ok=False)
    exe=build(output,HERE/"slab.cpp")
    def one(key):
        label,l,i=key;n,nf,seed=CASES[label]
        r=subprocess.run([str(exe),str(l),str(i),str(nf),str(seed)],check=True,stdout=subprocess.PIPE)
        return key,np.frombuffer(r.stdout,"<f8").reshape(nf,len(NAMES))
    keys=[(label,l,i) for label,(n,*_) in CASES.items() for i in range(n) for l in (6,4)]
    with ThreadPoolExecutor(jobs) as ex: rows=dict(ex.map(one,keys))
    arrays={s:np.array([[rows[s,l,i] for i in range(n)] for l in (4,6)]) for s,(n,*_) in CASES.items()}
    for s,(frame_file,array) in zip(CASES,(("weak.npz","new"),("confirm.npz","data")),strict=True):
        with np.load(HERE/frame_file,allow_pickle=False) as src:
            ref=src[array][...,list(src["columns"]).index("rawD11")]
            err=np.max(abs(arrays[s][...,4]-ref));assert err<1e-13,err
        print(s,arrays[s].shape,digest(arrays[s]),err,flush=True)
    np.savez_compressed(output/"slab.npz",**arrays,columns=NAMES)
    if (HERE/"slab.npz").is_file():
        with np.load(HERE/"slab.npz",allow_pickle=False) as archive:
            for s,arr in arrays.items():assert digest(archive[s])==digest(arr),s
        print("All 144 rectangle streams reproduced on the original external chains.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("output",type=Path);p.add_argument("--jobs",type=int,default=6)
    a=p.parse_args()
    if a.jobs<1:p.error("--jobs must be positive")
    run(a.output.resolve(),a.jobs)
