"""Reproduce the two fixed-boundary slab measurements on stored Wilson fields."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "local_word_slab_data"
SOURCE = HERE / "mixed_paired_cover_probe_data"
TASKS = [(chain, draw) for chain in range(8) for draw in (16,48)]
SHAPE = (2,6,8,4,12,11)  # width, time, clone, sweeps, z, y


def name(chain,draw):
    return f"chain{chain}_draw{draw}"


def read_sources():
    chunks=[(SOURCE / (name(chain,draw)+".f32")).read_bytes()
            for i in (0,2,4,6) for draw in (16,48) for chain in (i,i+1)]
    reference = json.loads((HERE/"wilson_exchange_parity_results.json").read_text())
    actual = sha256(b"".join(chunks)).hexdigest()
    assert actual == reference["archive_sha256"]
    return actual


def simulate(workers,reflected=False):
    read_sources()
    DATA.mkdir(exist_ok=True)
    with TemporaryDirectory() as tmp:
        binary=Path(tmp)/"word-slab"
        subprocess.run(["g++","-std=c++17","-O3","-march=native",str(HERE/"local_word_slab.cpp"),
                        "-o",str(binary)],check=True)
        def one(task):
            chain,draw=task
            key=name(chain,draw)
            args=[binary,SOURCE/(key+".f32"),str(chain),str(draw)]
            if reflected:
                args.append("reflected")
            batch=subprocess.run(args,
                                 capture_output=True, check=True)
            means=np.frombuffer(batch.stdout,dtype=np.float64).reshape(SHAPE[1:] if reflected else SHAPE)
            assert np.isfinite(means).all() and np.max(abs(means))<=1
            dest=DATA/(key+("_reflected" if reflected else "")+".npz")
            if dest.exists():
                with np.load(dest) as old:
                    # Native floating-point codegen can change the last digits
                    # after a sweep. Preserve the archived array and its hash.
                    error = float(np.max(np.abs(old["means"] - means)))
                    if error > 1e-11:
                        raise ValueError(f"{key} replay differs by {error:.3g}")
                return f"{key}: maximum absolute replay error {error:.3g}"
            else:
                np.savez_compressed(dest,means=means)
            return key
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for key in pool.map(one,TASKS):
                print(key,flush=True)


def analyze():
    source_sha=read_sources()
    # The side archive's Python modules also support invocation as stand-alone files.
    sys.path.insert(0,str(HERE))
    from wilson_exchange_parity import four_link_moments
    checks = []
    digests = {}
    values = {}
    for chain,draw in TASKS:
        key=name(chain,draw)
        dest=DATA/(key+".npz")
        with np.load(dest) as loaded:
            m=loaded["means"]
        digests[key]=sha256(m.tobytes()).hexdigest()
        original=np.fromfile(SOURCE/(key+".f32"),dtype="<f4").astype(float).reshape(6,12,12,12,4,4)
        original/=np.linalg.norm(original,axis=-1,keepdims=True)
        ref=four_link_moments(original)[0]
        checks.append(float(np.max(abs(ref[None,:,None]-m[:,:,:,0]))))
        values[chain,draw]=m
    assert max(checks)<2e-13
    samples=[]
    copy_count=SHAPE[2]
    for first in (0,2,4,6):
        pair=[]
        for draw in (16,48):
            delta=values[first,draw]-values[first+1,draw]
            cross=(delta.sum(axis=2)**2-(delta**2).sum(axis=2))/(2*copy_count*(copy_count-1))
            pair.append(cross.mean(axis=(1,3,4)))
        samples.append(np.mean(pair,axis=0))
    samples=np.stack(samples)
    result=dict(source_sha256=source_sha,output_sha256=digests,shape=SHAPE,clones=copy_count,
                max_zero_sweep_error=max(checks),widths=[2,3],sweeps=[0,1,4,12],
                four_chain_pairs=samples.tolist(),mean=samples.mean(axis=0).tolist(),
                chain_pair_se=(samples.std(axis=0,ddof=1)/2).tolist())
    print(json.dumps({k:result[k] for k in ("max_zero_sweep_error","mean","chain_pair_se")},indent=2))
    (DATA/"results.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","reflected","analyze"))
    parser.add_argument("--workers",type=int,default=12)
    cli=parser.parse_args()
    if cli.mode!="analyze":
        simulate(cli.workers,cli.mode=="reflected")
    analyze()
