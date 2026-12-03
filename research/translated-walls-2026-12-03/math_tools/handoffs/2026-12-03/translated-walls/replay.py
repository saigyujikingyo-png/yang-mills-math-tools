"""Rebuild original time strips in temporary storage. Immutable first-frame checks."""
from pathlib import Path
import subprocess, json, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
SRC=ROOT/"scalar"
CFG=json.loads((HERE.parent/"joint-field"/"bridge-design.json").read_text())["validation"]

def extract(jobs=4):
    ans={}
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        text=(SRC/"shear_propagated_inner.cpp").read_text().split("\nint main(")[0]
        decl="constexpr int side=4, volume=64, width=4;"
        assert text.count(decl)==1
        (tmp/"physical-transfer.hpp").write_text(text.replace(decl,
            "constexpr int side=YM_PHYSICAL_SIDE, volume=side*side*side, width=4;"))
        for L in (4,6):
            exe=tmp/f"read{L}"
            subprocess.run(["g++","-O3","-std=c++17","-march=native","-ffp-contract=off",
                "-fno-tree-vectorize",f"-DYM_PHYSICAL_SIDE={L}","-I",str(tmp),"-I",str(SRC),
                str(HERE/"extract.cpp"),"-o",str(exe)],check=True)
            def chain(i):
                dst=tmp/f"{L}-{i}"
                subprocess.run([exe,str(i),str(CFG["outer_seed"]),str(CFG["warmup"]),str(CFG["stride"]),dst],check=True)
                return np.fromfile(dst,dtype="<f8")
            with ThreadPoolExecutor(max_workers=jobs) as pool:
                x=np.array(list(pool.map(chain,range(16))))
            assert x.shape==(16,5+9*16*L**3) and np.isfinite(x).all()
            ans[f"reference{L}"]=x[:,:5]
            ans[f"links{L}"]=x[:,5:].reshape(16,9,L,L,L,4,4)
    return ans

def check(jobs):
    x=extract(jobs)
    with np.load(HERE/"strips.npz",allow_pickle=False) as y:
        for key,val in x.items():assert np.array_equal(val,y[key]),key
    print("32 original streams, first 9-layer strips and 160 time-pair checks exactly replayed")

if __name__=="__main__":check(4)
