"""Generate the frozen panel or replay complete chains in a temporary directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import time
from zipfile import ZipFile

import numpy as np

HERE=Path(__file__).resolve().parent
UP=HERE.parents[1]/"2026-12-04"/"denom48"
SPEC=json.loads((HERE/"design.json").read_bytes())["cohort"]

def build(work,side):
    work.mkdir()
    text=(UP/"observe.cpp").read_text()
    for old,new in (("L=4, V=64",f"L={side}, V=L*L*L"),("=sum/8;","=sum/std::sqrt(double(V));"),
                    ("*p[0]/8;","*p[0]/std::sqrt(double(V));")):
        if text.count(old)!=1: raise RuntimeError("incompatible Wilson parent implementation")
        text=text.replace(old,new)
    text=text.split("void historical_fixture()",1)[0]+"}\n"
    (work/"denominator.inc").write_text(text)
    (work/"local_tile.hpp").write_bytes((UP/"local_tile.hpp").read_bytes())
    archive=UP/"wilson-inputs.zip"
    if sha256(archive.read_bytes()).hexdigest()!="fa1712db4bab9ae8d60cfb81e9eb2117a58abe9b0cf9c1a337d7d139a3929339":
        raise ValueError("unmatched Wilson sampler")
    with ZipFile(archive) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp","slabs/heatbath.cpp","field.hpp"):
            dest=work/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            dest.write_bytes(z.read(name))
    exe=work/"observe"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-march=x86-64-v3","-I",str(work),
                    str(HERE/"observe.cpp"),"-o",str(exe)],check=True)
    subprocess.run([exe,"--fixture"],check=True)
    return exe

def run_chain(exe,side,ch):
    s=SPEC
    args=[ch,s["frames"],s["warm"],s["stride"],s["inner"],side,s["outer_seed"],s["inner_seed"]]
    buf=np.frombuffer(subprocess.check_output([exe,*map(str,args)]),dtype="<f8")
    walls=s["period"]//s["width"]
    width=9*side+18
    records=buf.reshape(s["frames"],2+walls*width)
    raw=records[:,2:].reshape(s["frames"],walls,width)
    return (records[:,:2].astype("<u4"),raw[:,:,:9*side].reshape(s["frames"],walls,3,side,3),
            raw[:,:,9*side:].reshape(s["frames"],walls,2,3,3))

def main():
    start=time.monotonic()
    for item in (HERE/"freeze.sha256").read_text().splitlines():
        digest,name=item.split("  ",1)
        if sha256((HERE/name).read_bytes()).hexdigest()!=digest: raise ValueError(name)
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--side",type=int,choices=(4,6))
    cli.add_argument("--jobs",type=int,default=14,choices=range(1,25))
    cli.add_argument("--sample",action="store_true",help="rebuild complete chains 0,1,19,20,38,39 on each side")
    args=cli.parse_args()
    if args.sample and args.generate:cli.error("generation requires every chain")
    sides=(args.side,) if args.side else (4,6)
    indices=(0,1,19,20,38,39) if args.sample else range(SPEC["chains"])
    keys=("ids","planes","inner")
    pending={(side,ch) for side in sides for ch in indices}
    files={s:HERE/f"samples{s}.npz" for s in sides}
    if args.generate and any(p.exists() for p in files.values()):cli.error("choose a fresh output")
    with TemporaryDirectory(prefix="wilson-origin-") as td:
        exes={s:build(Path(td)/f"L{s}",s) for s in sides}
        print("Wilson normalized plaquettes, displaced pair, quadratic conditional integrals, gauge and cut checks passed",flush=True)
        rows={}
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            tasks={pool.submit(run_chain,exes[s],s,ch):(s,ch) for s in sorted(sides,reverse=True) for ch in indices}
            for completed,task in enumerate(as_completed(tasks),1):
                s,ch=tasks[task]
                rows[(s,ch)]=task.result()
                if completed%4==0 or completed==len(tasks):print(f"{completed}/{len(tasks)} chains, {time.monotonic()-start:.0f} s",flush=True)
        for side in sides:
            if args.generate:
                with files[side].open("xb") as out:
                    np.savez_compressed(out,**{k:np.stack([rows[side,ch][i] for ch in indices])
                                               for i,k in enumerate(keys)})
            else:
                with np.load(files[side],allow_pickle=False) as frozen:
                    for i,k in enumerate(keys):
                        stored=frozen[k]
                        for ch in indices:
                            np.testing.assert_array_equal(rows[side,ch][i],stored[ch])
    if not args.generate: print("All selected seeds and all recorded planes and arms match bitwise")

if __name__=="__main__":
    main()
