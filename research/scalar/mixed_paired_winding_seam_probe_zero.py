"""Quotient-center conditional averaging of the exact zero-coupling curvature."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import time

import numpy as np

try:
    from .mixed_paired_winding_seam_probe import read as old, statistic
    from .mixed_paired_winding_seam_probe_run import DIR, chain_path as parent_path
except ImportError:
    from mixed_paired_winding_seam_probe import read as old, statistic
    from mixed_paired_winding_seam_probe_run import DIR, chain_path as parent_path


def path(n,c):
    return DIR/f"curvature_replay_n{n}_c{c:02d}.csv.gz"


def run(binary,workers):
    DIR.mkdir(parents=True,exist_ok=True)
    def one(job):
        destination=path(*job)
        if destination.exists():
            raise FileExistsError(destination)
        n,c=job
        proc=subprocess.run([binary,str(n),"0",str(c)],capture_output=True,check=True)
        if len(proc.stderr.splitlines())!=192 or len(proc.stdout.splitlines())!=193:
            raise ValueError("incomplete curvature chain")
        with gzip.open(parent_path(n,0,c),"rb") as stream:
            previous=stream.read()
        assert proc.stdout==previous,(n,c,"changed primary trajectory")
        reported=np.loadtxt(io.BytesIO(proc.stdout),delimiter=",",skiprows=1)[:,4:6]
        grouped=np.loadtxt(io.BytesIO(proc.stderr),delimiter=",")[:,3:5]
        assert np.max(abs(reported-grouped))<1e-9
        raw=b"period,chain,record,raw0,raw6,orbit2_0,orbit2_6\n"+proc.stderr
        destination.write_bytes(gzip.compress(raw,compresslevel=5,mtime=0))
        return f"{n}_{c}",hashlib.sha256(previous).hexdigest()
    jobs=[(n,c) for i in range(6) for c in (i,i+6) for n in (12,6)]
    start=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        primary_hashes=dict(pool.map(one,jobs))
    (DIR/"zero_primary_replay_sha256.json").write_text(json.dumps(primary_hashes,indent=2)+"\n")
    print(f"24 zero-coupling replays in {time.monotonic()-start:.1f}s",flush=True)


def read(n,c):
    with gzip.open(path(n,c),"rt") as f:
        a=np.loadtxt(f,delimiter=",",skiprows=1)
    assert a.shape==(192,7)
    assert np.all(a[:,0]==n) and np.all(a[:,1]==c) and np.array_equal(a[:,2],np.arange(192))
    before=old(n,0,c)
    error=np.max(abs(a[:,3:5]-before[:,:2]))
    assert error<1e-9,(n,c,error)
    return a[:,3:],error


def estimate(s,l):
    so=s[:,:,2]
    lo=l[:,:,2]+l[:,:,3]
    sr=s[:,:,0]**2
    lr=(l[:,:,0]+l[:,:,1])**2
    return {"curvature":statistic(so,lo),"short_orbit2":statistic(so,lo,ws=1,wl=0),
            "long_orbit2":statistic(so,lo,ws=0,wl=1),
            "raw_curvature":statistic(sr,lr),"raw_minus_orbit_curvature":statistic(sr-so,lr-lo),
            "long_twice_cross":statistic(so,2*l[:,:,0]*l[:,:,1],ws=0,wl=1)}


def main():
    op=argparse.ArgumentParser()
    op.add_argument("--run")
    op.add_argument("--workers",type=int,default=6,choices=range(1,7))
    args=op.parse_args()
    if args.run:
        run(args.run,args.workers)
    errors=[]; a=[]
    for n in (6,12):
        rows=[]
        for c in range(12):
            data,error=read(n,c)
            rows.append(data);errors.append(error)
        a.append(np.stack(rows))
    s,l=a
    groups={"all":(s,l),"A":(s[:6],l[:6]),"B":(s[6:],l[6:]),
            "cold":(s[::2],l[::2]),"hot":(s[1::2],l[1::2]),
            "first":(s[:,:96],l[:,:96]),"last":(s[:,96:],l[:,96:])}
    result={g:estimate(x,y) for g,(x,y) in groups.items()}
    result["maximum_replayed_S_error"]=float(max(errors))
    (DIR/"zero_curvature.json").write_text(json.dumps(result,indent=2)+"\n")
    here=Path(__file__).parent
    files=[path(n,c) for n in (6,12) for c in range(12)]
    files.extend([Path(__file__),here/"mixed_paired_winding_seam_probe_zero.cpp",
                  here/"mixed_paired_winding_seam_probe_observer.cpp",DIR/"zero_primary_replay_sha256.json",
                  here/"mixed_paired_winding_seam_probe.cpp",here/"mixed_paired_winding_seam_probe.py",
                  DIR/"zero_curvature.json"])
    if (DIR/"zero_curvature_design.md").exists():files.append(DIR/"zero_curvature_design.md")
    (DIR/"zero_sha256.json").write_text(json.dumps(
        {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},indent=2)+"\n")
    for k in groups:print(k,result[k]["curvature"])
    print("all",result["all"])
    print("replay max",max(errors))


if __name__=="__main__":
    main()
