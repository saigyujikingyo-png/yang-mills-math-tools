"""Read-only cold verification, or independent regeneration to a temporary directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from rows import HERE, fit


def verify():
    import analyze, confirm, controls, physical, upstream, wall
    outputs = (("rulers",fit),("reference",upstream.extract),("results",analyze.report),
               ("confirmation",confirm.report),("wall-results",wall.report),("physical-results",physical.report),
               ("controls",controls.controls))
    for name,fn in outputs:
        actual=json.loads(json.dumps(fn(),allow_nan=False))
        assert actual==json.loads((HERE/(name+".json")).read_text()), name
    print(f"{len(outputs)} reports and input fingerprints matched.")


def replay(full,workers):
    with TemporaryDirectory() as td:
        td=Path(td)
        binaries={}
        for key in ("paths","confirm","fixture","wall"):
            exe=td/key
            args = [HERE/"wall_build.py",exe] if key=="wall" else [HERE/"build.py",key,exe]
            subprocess.run([sys.executable,"-B",*args],check=True)
            binaries[key]=exe
        subprocess.run([binaries["fixture"]],check=True)
        jobs=[]
        for split in ("train","held","confirm","wall"):
            with np.load(HERE/(split+".npz"),allow_pickle=False) as z:
                fields=z["frames"]; ids=z["ids"]
            for side,arr in zip((4,6),fields):
                for i,expected in zip(ids,arr):
                    if full or i in ids[:1]:
                        key=split if split in ("confirm","wall") else "paths"
                        jobs.append((binaries[key],side,i,expected))
        def run(job):
            exe,side,i,expected=job
            raw=subprocess.check_output([exe,str(side),str(i)])
            tab=np.loadtxt(BytesIO(raw),delimiter=",")
            assert np.all(tab[:,0]==i) and np.array_equal(tab[:,1],np.arange(len(expected)))
            if not np.array_equal(tab[:,2:],expected):
                raise ValueError(f"{exe.name}/{side}/{i} differs, maximum {np.max(abs(tab[:,2:]-expected))}")
            return len(expected)
        with ThreadPoolExecutor(workers) as pool:
            n=sum(pool.map(run,jobs))
        print(f"{len(jobs)} independent chain replays, {n} frames, every archived float matched.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["verify","replay"])
    p.add_argument("--all",action="store_true")
    p.add_argument("--workers",type=int,default=8)
    args=p.parse_args()
    if args.mode=="verify":verify()
    else:replay(args.all,args.workers)
