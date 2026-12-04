"""Independently sample the two old-plane residuals and bound a signed unit-cube response."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

import numpy as np
from scipy.stats import t as student

from analyze import descriptive, load_rows
from sample import ENGINE, HERE

PLAN="b00bf2d3a02e976bd5cde4b61e05c737443a39bc5a664b98ab97e2b9824fb6d4"
OLD_SOURCE="15394e33e070df8fd31e14520e2e969389d9c56404e940e3882d96885919abea"
ARCHIVE=HERE/"residual.npz"


def config():
    data=(HERE/"residual-design.json").read_bytes()
    assert sha256(data).hexdigest()==PLAN
    return json.loads(data)["sampling"]


def compile_sampler(work):
    old=HERE.parent/"signed47"
    engine=old/"wilson-inputs.zip"
    assert sha256(engine.read_bytes()).hexdigest()==ENGINE
    with ZipFile(engine) as z:
        for name in ("scalar/mixed_paired_free_arc_boundary.cpp","slabs/heatbath.cpp","field.hpp"):
            p=work/name
            p.parent.mkdir(parents=True,exist_ok=True)
            p.write_bytes(z.read(name))
    source=(old/"observe.cpp").read_bytes()
    assert sha256(source).hexdigest()==OLD_SOURCE
    body, tail=source.split(b"void fixtures()",maxsplit=1)
    assert b"int main(" in tail
    (work/"upstream47.hpp").write_bytes(body+b"}\n")
    exe=work/"residual"
    subprocess.run(["g++","-O3","-std=c++17","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(work),str(HERE/"residual.cpp"),"-o",str(exe)],check=True)
    subprocess.run([exe,"--fixture"],check=True)
    return exe


def sample(work,args):
    cfg=config()
    exe=compile_sampler(work)
    if args.fixture:
        print("Sixteen-mask normalization, exact old/free cut, local cube and gauge checks passed.")
        return
    chains=list(range(cfg["chains"])) if args.chain is None else args.chain
    assert len(set(chains))==len(chains) and all(0<=i<cfg["chains"] for i in chains)
    if args.generate: assert args.chain is None
    def run(i):
        args=[str(exe),str(i),str(cfg["frames"]),str(cfg["outer_seed"]),str(cfg["inner_seed"])]
        data=np.frombuffer(subprocess.check_output(args),"<f8").reshape(cfg["frames"],2+16*22)
        assert np.isfinite(data).all()
        print(f"residual chain {i:02d}",flush=True)
        return data
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows=np.stack(list(pool.map(run,chains)))
    ids=rows[:,:,:2].astype(np.uint32)
    assert np.array_equal(ids,rows[:,:,:2])
    cuts=rows[:,:,2:].reshape(len(chains),cfg["frames"],cfg["centers"],22)
    if args.generate:
        with ARCHIVE.open("xb") as out: np.savez_compressed(out,ids=ids,cuts=cuts)
    else:
        with np.load(ARCHIVE,allow_pickle=False) as z:
            np.testing.assert_array_equal(z["ids"][chains],ids)
            np.testing.assert_array_equal(z["cuts"][chains],cuts)
    print("Raw cut digest",sha256(cuts.tobytes()).hexdigest())


def cross(a,b):
    return sum(a[...,i]*b[...,j] for i in range(3) for j in range(3) if i!=j)/6


def endpoint(cuts,risk,envelope,pad):
    chain=cuts.mean(axis=(1,2))
    s=descriptive(chain)
    critical=float(student.ppf(1-risk,len(chain)-1))
    heat=lambda n:.420**(n//8)*.898**(n%8)
    thermal=envelope**2*(heat(276)+heat(288))
    return dict(s,risk=risk,t=critical,thermal=thermal,numerical_pad=pad,
                upper=s["mean"]+critical*s["se"]+thermal+pad,
                cold_mean=float(chain[::2].mean()),hot_mean=float(chain[1::2].mean()))


def report():
    cfg=config()
    with np.load(ARCHIVE,allow_pickle=False) as z:
        ids, cuts=z["ids"],z["cuts"]
    assert ids.shape==(cfg["chains"],cfg["frames"],2) and cuts.shape==(32,24,16,22)
    histories=[ids.reshape(-1,2)]
    for cohort in ("pilot","confirmation"): histories.append(load_rows(cohort)[1].reshape(-1,2))
    prev=HERE.parent/"signed47"
    with np.load(prev/"frames.npz",allow_pickle=False) as z: histories.append(z["ids"].reshape(-1,2))
    with np.load(prev/"source-inputs.npz",allow_pickle=False) as z:
        for name in z.files: histories.append(z[name][...,:2].reshape(-1,2).astype(np.uint32))
    all_ids=np.concatenate(histories)
    assert len(np.unique(all_ids,axis=0))==len(all_ids)
    h=cuts[...,0,None]
    arm=cuts[...,4:].reshape(32,24,16,3,6)
    f,g=arm[...,0],arm[...,5]
    assert np.max(np.abs(h))<=8 and np.max(np.abs(arm[...,1:5]))<=8
    assert np.max(np.abs(f))<=301/16 and np.max(np.abs(g))<=4
    previous=json.loads((prev/"report.json").read_text())
    fresh=json.loads((HERE/"report.json").read_text())["confirmation"]["vacuum_upper"]
    out=dict(parent_ids_checked=len(all_ids),cuts=len(cuts.reshape(-1,22)),source_upper=fresh,layouts={})
    for name,start,alpha,risk in (("Q(1,2)",1,1/16,.008),("Q(0,1)",3,1/4,.003)):
        residual=arm[...,start:start+2].mean(axis=-1)-alpha*h
        d=endpoint(cross(residual,residual),risk,8*(1+alpha),1e-9)
        old=(alpha-.5)*previous["prior_H"]["lower"]
        paid=previous["target"]-old
        row=dict(residual=d,signed_h_contribution=old,required_residual_at_fresh_A=paid**2/fresh,
                 f_residual_signed_fork=descriptive(cross(f,residual).mean(axis=(1,2))))
        if d["upper"]>0 and fresh>0:
            cap=old+sqrt(d["upper"]*fresh)
            row.update(required_source_at_new_residual=paid**2/d["upper"],signed_old_upper=cap,
                       passes=bool(cap<=previous["target"]),joint_risk=.015+.015+.005+risk)
        out["layouts"][name]=row
    minus,plus=[endpoint(cross(8*f+s*g/8,8*f+s*g/8),.0025,8*301/16+4/8,1e-8) for s in (-1,1)]
    out["cube"]=dict(minus=minus,plus=plus,signed_old_lower=-minus["upper"]/4,
                     signed_old_upper=plus["upper"]/4,fork_cross=descriptive(cross(f,g).mean(axis=(1,2))),
                     union_risk=.020)
    return out


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--report",action="store_true")
    cli.add_argument("--write",action="store_true")
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--fixture",action="store_true")
    cli.add_argument("--jobs",type=int,choices=range(1,25),default=8)
    cli.add_argument("--chain",type=int,nargs="+")
    args=cli.parse_args()
    if args.report:
        data=json.dumps(report(),indent=2,allow_nan=False)+"\n"
        if args.write:
            with (HERE/"residual-report.json").open("x") as f: f.write(data)
        print(data,end="")
    else:
        with tempfile.TemporaryDirectory(prefix="three-wilson-arms-") as folder: sample(Path(folder),args)
