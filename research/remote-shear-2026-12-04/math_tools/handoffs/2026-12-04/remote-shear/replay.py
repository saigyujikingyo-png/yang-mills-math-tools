"""Regenerate the frozen three-box original Wilson measurements in a new directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import importlib.util
import json
from pathlib import Path
import subprocess
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("frozen_wilson", HERE.parent/"prefix34-measure/produce.py")
original=importlib.util.module_from_spec(spec)
spec.loader.exec_module(original)
design=json.loads((HERE/"design.json").read_text())
def run(folder,workers):
    folder.mkdir(exist_ok=False)
    source=(HERE.parent/"oblique-shear/observe.cpp").read_text()
    body=source.split("namespace oblique {",1)[1].split("int main(int argc,char** argv)",1)[0]
    (folder/"previous-clover.hpp").write_text("namespace oblique {"+body)
    exe=original.build(folder.resolve(),HERE/"observe.cpp")
    def sample(pair):
        side,chain=pair
        args=(side,design["period"],chain,design["frames"],design["warm"],design["stride"],design["seed"])
        buf=subprocess.check_output([str(exe),*map(str,args)])
        data=np.frombuffer(buf,dtype="<f8").reshape(design["frames"],2,5,3)
        if not np.isfinite(data).all():
            raise ValueError(pair)
        return data
    jobs=[(s,c) for c in range(design["chains"]) for s in design["sides"]]
    with ThreadPoolExecutor(workers) as pool:
        arr=dict(zip(jobs,pool.map(sample,jobs)))
    blocks={str(s):np.asarray([arr[s,c] for c in range(design["chains"])]) for s in design["sides"]}
    np.savez_compressed(folder/"frames.npz",**blocks)
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output",type=Path)
    ap.add_argument("--jobs",type=int,default=4)
    options=ap.parse_args()
    run(options.output,options.jobs)
