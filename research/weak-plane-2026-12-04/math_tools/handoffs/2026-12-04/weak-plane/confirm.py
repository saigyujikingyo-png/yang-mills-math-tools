"""Independent, fixed-size numerator confirmation. Reuse the upstream transition unmodified."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import numpy as np
from sample import build, digest, HERE, NAMES

def run(folder,jobs):
    folder.mkdir(exist_ok=False)
    exe=build(folder,HERE/"measure.cpp")
    def sample(key):
        l,i=key;p=folder/f"confirm-{l}-{i}.raw"
        with p.open("xb") as out:
            subprocess.run([str(exe),str(l),str(i),"64","320","5","907523416099121","0","outer"],stdout=out,check=True)
        a=np.fromfile(p,"<f8").reshape(64,len(NAMES))
        return key,a
    keys=[(l,i) for i in range(48) for l in (6,4)]
    with ThreadPoolExecutor(jobs) as ex:values=dict(ex.map(sample,keys))
    data=np.asarray([[values[l,i] for i in range(48)] for l in (4,6)])
    assert not data[...,13:19].any() and np.isfinite(data).all()
    kept=[*range(13),*range(19,len(NAMES))]
    data=data[...,kept].copy()
    np.savez_compressed(folder/"confirm.npz",data=data,columns=[NAMES[i] for i in kept])
    if (HERE/"confirm.npz").is_file():
        with np.load(HERE/"confirm.npz",allow_pickle=False) as ref:
            assert all(digest(a)==digest(b) for aa,bb in zip(data,ref["data"],strict=True)
                       for a,b in zip(aa,bb,strict=True))
        print("96 of 96 independent stream hashes match")
    print(data.shape,digest(data),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("output",type=Path);p.add_argument("--jobs",type=int,default=6)
    args=p.parse_args()
    if args.jobs<1:p.error("positive --jobs required")
    run(args.output.resolve(),args.jobs)
