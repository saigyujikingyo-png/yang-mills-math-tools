"""Rebuild the fixed-volume bounds, including the separate fresh confirmation."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from controls import band_tests, incidence, quadrature, ring_test
from sample import build

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
ENV=dict(os.environ,OPENBLAS_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")

def run(path,*args):
    subprocess.run([sys.executable,"-B",str(path),*map(str,args)],env=ENV,cwd=ROOT,check=True)

def check_lean():
    src=(HERE/"WeakPlane.lean").read_text(); names=re.findall(r"^theorem (\w+)",src,re.M)
    assert len(names)==9
    proc=subprocess.run(["lean","-DwarningAsError=true","--stdin"],
        input=src+"".join("#print axioms WeakPlane."+name+"\n" for name in names),
        cwd=ROOT/"math_tools/lean",env=ENV,text=True,capture_output=True)
    if proc.returncode: raise RuntimeError(proc.stdout+proc.stderr)
    assert "sorryAx" not in proc.stdout and all("WeakPlane."+name in proc.stdout for name in names)
    print(len(names),"Lean scalar lemmas",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("full","raw","lean"):p.add_argument("--"+name,action="store_true")
    p.add_argument("--source",type=Path,help="optional checkout of the pinned October source")
    p.add_argument("--jobs",type=int,default=6)
    args=p.parse_args()
    if args.jobs<1 or not __debug__:p.error("positive worker count and ordinary assertion checks required")
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        h,n=line.split("  ",1);assert sha256((ROOT/n).read_bytes()).hexdigest()==h,n
    print("Finite conditional chains, oriented edges and thermal tests:",ring_test(),incidence(),band_tests(),flush=True)
    run(HERE/"audit.py")
    run(HERE/"confirm_audit.py")
    run(HERE/"slab_audit.py")
    run(HERE/"hit_audit.py")
    run(HERE/"slab_controls.py")
    run(HERE/"tail.py")
    if args.lean:check_lean()
    if args.full:
        with TemporaryDirectory() as td:
            exe=build(Path(td),HERE/"measure.cpp")
            subprocess.run([str(exe),"--check"],check=True,env=ENV)
            n,e=quadrature(exe)
            print(n,"independent conditional quadratures, maximum absolute error",e,flush=True)
        run(HERE.parent/"thermal-prefix/check.py")
    if args.source:run(HERE.parent/"prefix34-physical/verify.py","--source",args.source.resolve())
    if args.raw:
        with TemporaryDirectory() as td:
            for script,folder in (("sample.py","plane"),("confirm.py","confirmation"),("slab_sample.py","wide"),("hit_sample.py","multihit")):
                run(HERE/script,Path(td)/folder,"--jobs",args.jobs)
    print("Weak-plane checks complete.",flush=True)

if __name__=="__main__":main()
