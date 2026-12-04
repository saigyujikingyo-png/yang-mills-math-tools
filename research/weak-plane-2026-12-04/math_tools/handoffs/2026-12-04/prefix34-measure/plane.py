"""Replay the whole-plane extension or recompute its signed costs from the archive."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import time

import numpy as np

from check import close_tree, side_summary, stat
from produce import build, COLUMNS, DAY, DESIGN, HERE

DESIGN_SHA = "309aca1a993c3d1ead743050aac010c3e01708de1a7d5868845b498d3a80e8de"
LOCAL_SHA = "7adfab2bb553fd5d8bb031cf7a17aab7946e7a5fb03f8b8eedaf5b997cab4729"
ANCHORS = ["W", "C", "D", "H2", "H4", "Htube"]
COSTS = ["H1", "H2", "H4", "Htube"]
EXT = COLUMNS + ["local_"+s for s in ANCHORS] + ["space_diagonal_"+s for s in COSTS] + ["global_C_over_rootL"]


def pins():
    for path, digest in ((HERE/"plane-design.json", DESIGN_SHA), (HERE/"frames.npz", LOCAL_SHA)):
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"changed {path}")


def check_anchors(matrix, local):
    if not np.isfinite(matrix).all() or matrix.shape[-1]!=len(EXT):
        raise ValueError("malformed plane array")
    diff = np.abs(matrix[...,18:24]-local[..., [COLUMNS.index(key) for key in ANCHORS]])
    normalization = np.abs(matrix[...,1]-matrix[...,-1])
    if diff.max()>2e-14 or normalization.max()>2e-14:
        raise ValueError(f"changed original fields, branch trajectories, or C normalization: {diff.max()}, {normalization.max()}")
    return float(diff.max()), float(normalization.max())


def produce(folder,jobs):
    pins()
    exe=build(folder,HERE/"plane.cpp")
    local=np.load(HERE/"frames.npz",allow_pickle=False)["fresh"]
    started=time.monotonic()
    sides=DESIGN["sides"]
    keys=[(l,i) for i in range(DESIGN["chains"]) for l in reversed(sides)]
    def run(key):
        l,i=key
        p=folder/f"plane-{l}-{i}.bin"
        args=[l,i,DESIGN["frames"],DESIGN["warmup_sweeps"],DESIGN["stride_sweeps"],
              DESIGN["fresh_outer_seed_base"],DESIGN["branch_seed_base"]]
        with p.open("xb") as out:
            subprocess.run([str(exe),*map(str,args)],stdout=out,check=True)
        a=np.fromfile(p,dtype="<f8").reshape(DESIGN["frames"],len(EXT))
        check_anchors(a,local[sides.index(l),i])
        print(l,i,"elapsed_seconds",round(time.monotonic()-started,1),flush=True)
        return a
    with ThreadPoolExecutor(jobs) as pool:
        rows=dict(zip(keys,pool.map(run,keys)))
    mat=np.array([[rows[l,i] for i in range(DESIGN["chains"])] for l in sides])
    dest=folder/"plane-frames.npz"
    np.savez_compressed(dest,fresh=mat,columns=EXT)
    print(dest,sha256(dest.read_bytes()).hexdigest(),flush=True)


def compute(path):
    pins()
    local=np.load(HERE/"frames.npz",allow_pickle=False)["fresh"]
    with np.load(path,allow_pickle=False) as archive:
        assert tuple(archive["columns"])==tuple(EXT)
        a=archive["fresh"]
    assert a.shape==local.shape[:-1]+(len(EXT),)
    delta,c_delta=check_anchors(a,local)
    old_path=DAY/"corner-team/seed32-evidence-chains.json"
    old_hash=sha256(old_path.read_bytes()).hexdigest()
    if old_hash!="fb092c32a7e22175c2cd03d5298ee9b695f0f4de095e577ec6a08c7f11575ced":
        raise ValueError("changed historical zero-momentum mean table")
    old={q["side"]:q for q in json.loads(old_path.read_text())["runs"] if q["period"]==288}
    sides={}
    for l,y in zip(DESIGN["sides"],a):
        s=side_summary(y[...,:len(COLUMNS)])
        cm=y.mean(1)
        s["full_cost_minus_spatial_diagonal"]={key:stat(cm[:,EXT.index(key)]-cm[:,24+j]) for j,key in enumerate(COSTS)}
        s["spatial_diagonal_only"]={key:stat(cm[:,24+j]) for j,key in enumerate(COSTS)}
        old_rows=np.array([q["conditional"] for q in old[l]["rows"]])
        matched={}
        for key,new,lag in (("global_lag_one",cm[:,1]*np.sqrt(l),1),("global_lag_two",cm[:,2],2)):
            a_new,a_old=stat(new),stat(old_rows[:,lag,0])
            matched[key]={"fresh":a_new,"historical":a_old,
                          "fresh_minus_historical":a_new["mean"]-a_old["mean"],
                          "independent_se":float(np.hypot(a_new["se"],a_old["se"]))}
        s["distinct_historical_outer_chains"]=matched
        sides[str(l)]=s
    return {"plane_design_sha256":DESIGN_SHA,"local_frame_sha256":LOCAL_SHA,
            "plane_frame_sha256":sha256(path.read_bytes()).hexdigest(),
            "historical_global_table_sha256":old_hash,
            "all_frame_6_local_anchor_max_abs":delta,"C_normalization_max_abs":c_delta,
            "sides":sides}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    a=p.add_subparsers(dest="mode",required=True)
    q=a.add_parser("produce");q.add_argument("scratch",type=Path);q.add_argument("--jobs",type=int,default=3)
    q=a.add_parser("check");q.add_argument("--frames",type=Path,default=HERE/"plane-frames.npz")
    q.add_argument("--write",type=Path,help="new JSON destination")
    opt=p.parse_args()
    if opt.mode=="produce":
        if opt.jobs<1:p.error("need at least one worker")
        opt.scratch.mkdir(exist_ok=False)
        produce(opt.scratch.resolve(),opt.jobs)
    else:
        result=compute(opt.frames)
        if opt.write:
            with opt.write.open("x") as out:
                json.dump(result,out,indent=2,allow_nan=False)
                out.write("\n")
        elif not close_tree(result,json.loads((HERE/"plane-results.json").read_text())):
            raise ValueError("recomputed plane summary differs")
        print("six local trajectory anchors and C normalization",result["all_frame_6_local_anchor_max_abs"],result["C_normalization_max_abs"])
        for side,s in result["sides"].items():
            print("side",side,"WCD",*[s["moments"][k] for k in ("W","C","D")])
            for key,v in s["signed_screen"].items():
                print(key,s["moments"][key],v["unbiased"],"+/-",v["delete_chain_se"],
                      "angle",v["angle_at_means"],"working lower",v["angle_lower_from_four_marginal_four_se_ranges"])
