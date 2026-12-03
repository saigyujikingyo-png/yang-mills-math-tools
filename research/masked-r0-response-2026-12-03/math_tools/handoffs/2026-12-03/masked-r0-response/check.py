"""Verify the release without modifying the archives. Optional seed replay uses temporary files."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

import analyze
import controls
import growing
import one_sided
import pin_bounds
import replay
from replay import HERE, digest


def verify():
    prior=HERE.parent/"z2-color-paths"
    assert digest(prior/"physical-results.json")=="29596afe0bdcdc0b0f3d6e24579a8fa89ae0fba76fb6300a73571a5d4f0de66b"
    assert digest(HERE.parents[3]/"scalar/shear_column_field.py")=="10ddf765fce2eead23b5c1506852bb99194ca9e836a3cd21f27e2c9d36a311f0"
    assert digest(prior/"confirm.npz")=="8e742267693728248afff24fed86afd823ff981e5a0cfa44578570654a278476"
    old_wall=subprocess.check_output([sys.executable,"-B",str(prior/"wall.py")])
    assert json.loads(old_wall)==json.loads((prior/"wall-results.json").read_text())
    assert pin_bounds.table()==replay.TABLE.read_text()
    raw=subprocess.check_output([sys.executable,"-B",str(HERE/"pin_bounds.py"),"certify"])
    assert json.loads(raw)==json.loads((HERE/"pin-certificate.json").read_text())
    for name,fn in [("results",analyze.report),("r1-rulers",growing.train),
                    ("r1-results",growing.report),("one-sided-results",one_sided.report),
                    ("controls",controls.check)]:
        actual=json.loads(json.dumps(fn(),allow_nan=False))
        assert actual==json.loads((HERE/(name+".json")).read_text()),name
    print("Rational Haar table and mask, one-sided coefficients, corrected reference, two experiments and controls verified.")


def regenerate(jobs,full):
    with TemporaryDirectory() as tmp:
        td=Path(tmp)
        for script in ("replay.py","growing.py"):
            subprocess.run([sys.executable,"-B",str(HERE/script),"fixture"],check=True)
        observer=replay.build(td,HERE/"observe.cpp")
        expanded=replay.build(td,HERE/"growing.cpp")
        todo=[]
        for split,name in (("new","chains"),("train","r1-train"),("keep","r1-keep")):
            with np.load(HERE/(name+".npz"),allow_pickle=False) as archive:
                for side,data in zip((4,6),archive["frames"]):
                    for i,expected in enumerate(data):
                        if full or i==(0 if side==4 else len(data)-1):
                            todo.append((split,side,i,expected))
        def run(job):
            split,side,i,expected=job
            if split=="new":
                result=replay.chain(observer,side,i)
            else:
                result=growing.run_case(expanded,split,side,i)
            if not np.array_equal(result,expected):
                raise AssertionError(f"{split}/{side}/{i} differs by up to {np.max(abs(result-expected))}")
            return len(result)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            count=sum(pool.map(run,todo))
        print(f"Matched {len(todo)} original chains, {count} frames, every float.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["verify","replay"])
    p.add_argument("--all",action="store_true")
    p.add_argument("--jobs",type=int,default=8)
    args=p.parse_args()
    if args.mode=="verify":
        verify()
    else:
        regenerate(args.jobs,args.all)
