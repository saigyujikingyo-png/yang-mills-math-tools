"""Same-parent, new-inner-randomness diagnostic for the preselected failed winding row."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import subprocess

import numpy as np

from measure import HERE,prepare_engine


def study(file):
    with np.load(file,allow_pickle=False) as z:
        array=z["rows"]
    assert array.shape==(16,16,63)
    with np.load(HERE/"four-step-frames.npz",allow_pickle=False) as z:
        orig=z["frames"][0]
    np.testing.assert_array_equal(array[:,:,:2],orig[:,:,:2])
    np.testing.assert_array_equal(array[:,:,2],orig[:,:,16])
    d=array[:,:,3:].reshape(16,16,6,10)
    pairs=list(combinations(range(10),2))
    xy=np.stack([d[:,:,:,i]*d[:,:,:,j] for i,j in pairs],axis=-1).mean(axis=(1,2))
    pairmeans=xy.mean(axis=0)
    def describe(values):
        return {"mean":float(values.mean()),"chain_se":float(values.std(ddof=1)/4),
                "pair_se":float(values.reshape(8,2).mean(axis=1).std(ddof=1)/np.sqrt(8)),
                "cold":float(values[::2].mean()),"hot":float(values[1::2].mean())}
    return {"array_sha256":sha256(array.tobytes()).hexdigest(),
            "original_pair":describe(xy[:,0]),
            "new_28_pairs":describe(xy[:,[i>=2 for i,j in pairs]].mean(axis=1)),
            "new_nonnegative_second_moment":describe((d[:,:,:,2:].mean(axis=-1)**2).mean(axis=(1,2))),
            "original_lower_rank_of_45":int((pairmeans<=pairmeans[0]).sum()),
            "pair_order":[list(p) for p in pairs],"pair_means":pairmeans.tolist()}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("--jobs",type=int,choices=range(1,17),default=6)
    p.add_argument("--save",type=Path)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    prepare_engine(work)
    exe=work/"independent-arms"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-DSIDE=4","-DTIME_STEP=4","-I",str(work),str(HERE/"rescan.cpp"),"-o",exe],check=True)
    def run(ch):
        raw=subprocess.check_output([exe,str(ch),"548052216704921"])
        return np.frombuffer(raw,dtype="<f8").reshape(16,63)
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        data=np.array(list(pool.map(run,range(16))))
    if a.save:
        with a.save.open("xb") as f: np.savez_compressed(f,rows=data)
        print(study(a.save)["new_28_pairs"])
    else:
        with np.load(HERE/"rescan.npz",allow_pickle=False) as z: np.testing.assert_array_equal(z["rows"],data)
    print("Same-parent diagnostic bytes",sha256(data.tobytes()).hexdigest())
