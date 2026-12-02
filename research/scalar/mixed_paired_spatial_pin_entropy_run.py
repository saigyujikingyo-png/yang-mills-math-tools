"""Recreate all 24 ordinary pairs, then keep a stationary library conditional on each X."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time

HERE=Path(__file__).resolve().parent
DATA=HERE/"mixed_paired_spatial_pin_entropy_data"
ORIGINAL=HERE/"mixed_paired_fixed_anchor_probe_data"
EXE=Path("/tmp/ym-spatial-pin-entropy")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build():
    source=HERE/"mixed_paired_reflected_seams.cpp"
    body=source.read_bytes()
    cut=b"\nint main(int argc,char** argv){"
    assert body.count(cut)==1
    cpp=HERE/"mixed_paired_spatial_pin_entropy.cpp"
    with tempfile.TemporaryDirectory(prefix="ym-spatial-pin-") as tmp:
        (Path(tmp)/"ym_reflected_seams_core.hpp").write_bytes(body.split(cut)[0]+b"\n")
        subprocess.run(["g++","-O3","-march=native","-std=c++17","-I",tmp,"-I",HERE,
                        cpp,"-o",EXE],check=True)
    check=subprocess.check_output([EXE,"check"],text=True).strip()
    sources=[source,cpp,Path(__file__),HERE/"mixed_paired_internal_response.cpp",
             HERE.parent/"slabs/heatbath.cpp", DATA/"design.md"]
    return dict(check=check,sources={p.name:sha(p) for p in sources})


def produce(workers):
    start=time.monotonic()
    meta=build()
    print(meta["check"],flush=True)
    manifest=DATA/"run.json"
    if manifest.exists(): assert json.loads(manifest.read_text())==meta
    else: manifest.write_text(json.dumps(meta,indent=2)+"\n")
    def run(i):
        target=DATA/f"root{i:02d}.csv.gz"
        root=ORIGINAL/f"root{i:02d}.f64"
        if not target.exists():
            raw=subprocess.check_output([EXE,str(i),root])
            assert len(raw.splitlines())==3073
            temp=target.with_suffix(".part")
            temp.write_bytes(gzip.compress(raw,mtime=0,compresslevel=5));temp.replace(target)
        return target.name,sha(target),root.name,sha(root)
    out={}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for n,job in enumerate(as_completed([pool.submit(run,i) for i in range(24)]),1):
            file,ch,root,original=job.result()
            out[file]=dict(sha256=ch,original_root=root,original_sha256=original)
            if n%4==0: print(f"{n}/24 roots {time.monotonic()-start:.1f}s",flush=True)
    (DATA/"sha256.json").write_text(json.dumps(dict(sorted(out.items())),indent=2)+"\n")


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--workers",type=int,default=10,choices=range(1,17))
    args=arg.parse_args()
    produce(args.workers)
