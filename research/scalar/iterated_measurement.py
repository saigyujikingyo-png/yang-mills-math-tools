"""Run two independent periodic Wilson cohorts and evaluate conditional bridge bounds."""
import argparse
import csv
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.stats import t

if __package__:
    from .reflected_sampling import estimate, fieller, split_rhat, welch, write_rows
else:
    from reflected_sampling import estimate, fieller, split_rhat, welch, write_rows

ROOT=Path(__file__).resolve().parent/"iterated-measurement"
GROUPS={"first":202611290701, "replication":202611290703}
CHAINS, BLOCKS, DRAWS, BURN=16, 16, 12, 1536
STREAMS=("outer","a+","a-","c+","c-","d+","d-")


def seed(group, chain, stream):
    key=f"{GROUPS[group]}:{chain}:{stream}".encode("ascii")
    return int.from_bytes(hashlib.sha256(key).digest()[:8],"big")


def run_chain(program, group, chain):
    directory=ROOT/group/"raw"
    directory.mkdir(parents=True,exist_ok=True)
    final=directory/f"chain-{chain:02d}.csv"
    if final.exists():
        return f"{group}/{chain:02d} already complete"
    part=final.with_suffix(".partial")
    args=[program,chain,"hot" if chain%2 else "cold",*[seed(group,chain,s) for s in STREAMS],
          BURN,BLOCKS,DRAWS]
    with part.open("w") as io:
        subprocess.run([str(v) for v in args],stdout=io,check=True)
    with part.open() as io:
        assert sum(1 for _ in io)==1+BLOCKS*DRAWS
    part.replace(final)
    return f"{group}/{chain:02d} complete"


def run(program):
    subprocess.run([str(program),"--self-test"],check=True)
    with ThreadPoolExecutor(max_workers=12) as pool:
        jobs=[pool.submit(run_chain,program,group,i) for i in range(CHAINS) for group in GROUPS]
        for job in as_completed(jobs):
            print(job.result(),flush=True)


def exact_test():
    transfer=np.array([[1.55,.31],[.31,1.13]])
    p2,p6,p12=(np.linalg.matrix_power(transfer,k) for k in (2,6,12))
    mass=np.einsum("ac,cd,du,uv,va->acduv",p2,p2,p2,p6,p12)
    mass/=mass.sum()
    value=np.array([-.35,.8])
    y=(value[None,None,None,:,None]-value[None,None,:,None,None])*np.ones_like(mass)
    means, strengths=[],[]
    for j in range(3):
        axes=tuple(k for k in range(4) if k!=j)
        joint=mass.sum(axis=axes)
        m=(mass*y).sum(axis=axes)/joint
        means.append(m)
        strengths.append(np.sum(joint*m**2))
    for j in range(2):
        remaining=12-2*j
        short=np.linalg.matrix_power(transfer,remaining-2)
        long=np.linalg.matrix_power(transfer,remaining)
        propagated=np.einsum("xy,yb,yb->xb",p2,short,means[j+1])/long
        np.testing.assert_allclose(propagated,means[j],atol=4e-15)
        assert strengths[j]<strengths[j+1]
    c=(value[:,None]-.44)*np.ones((2,2))
    for j,alpha in ((1,-.07),(2,-.9)):
        axes=tuple(k for k in range(4) if k!=j)
        joint=mass.sum(axis=axes)
        lower=np.sum(joint*(2*alpha*c*means[j]-(alpha*c)**2))
        assert lower<=strengths[j]
    rho=.71
    for n in (2,4,8,16):
        times=np.arange(2*n)
        covariance=rho**abs(times[:,None]-times[None,:])
        direct=covariance[:n,n:].mean()
        formula=rho*((1-rho**n)/(n*(1-rho)))**2
        np.testing.assert_allclose(direct,formula,atol=1e-14)
        assert 0<=direct<=covariance.mean()
    print("Two-state Wilson-type transfer bridge V_A,V_C,V_D",*[f"{x:.10g}" for x in strengths])


def chain_data(group,chain):
    with (ROOT/group/"raw"/f"chain-{chain:02d}.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==BLOCKS*DRAWS
    idx=np.arange(len(rows))
    o=(5*idx+chain)%24
    assert all(int(r["chain"])==chain and r["start"]==("hot" if chain%2 else "cold")
               and int(r["block"])==n//DRAWS and int(r["draw"])==n%DRAWS
               and int(r["offset"])==o[n] and int(r["seed_outer"])==seed(group,chain,"outer")
               for n,r in enumerate(rows))
    w=np.array([[float(r[f"w{i}"]) for i in range(24)] for r in rows])
    assert np.isfinite(w).all() and np.max(abs(w))<=1.
    def both_slices(distance):
        return np.stack((w[idx,(o+distance)%24],w[idx,(o-distance)%24]),axis=1)
    obs={"w":w.mean(axis=1)}
    average={}
    for name in ("a","c","d"):
        q=np.array([[[float(r[f"{name}{direction}{k}"]) for k in range(4)] for direction in ("p","m")]
                    for r in rows])
        assert np.isfinite(q).all() and np.max(abs(q))<=2.
        full=average[name]=q.mean(axis=2)
        half=q.reshape(len(rows),2,2,2).mean(axis=-1)
        obs[f"cross_{name}"]=full[:,0]*full[:,1]
        obs[f"upper_{name}"]=(half[:,:,0]*half[:,:,1]).mean(axis=1)
        obs[f"upper_quarter_far_{name}"]=(q[:,:,0]*q[:,:,3]).mean(axis=1)
        obs[f"upper_quarter_adjacent_{name}"]=((q[:,:,0]*q[:,:,1]+q[:,:,2]*q[:,:,3])/2).mean(axis=1)
        obs[f"square_full_{name}"]=(full**2).mean(axis=1)
        obs[f"square_half_{name}"]=(half**2).mean(axis=(1,2))
        obs[f"square_quarter_{name}"]=(q**2).mean(axis=(1,2))
        assert np.all(obs[f"upper_{name}"]<=obs[f"square_full_{name}"]+1e-15)
    x={name:both_slices(j)-.44 for name,j in (("a",0),("c",2),("d",4),("b",12))}
    for name,coef in (("c",-.07),("d",-.90)):
        witness=coef*x[name]
        obs[f"lower_{name}"]=(2*witness*average[name]-witness**2).mean(axis=1)
        obs[f"project_{name}"]=(x[name]*average[name]).mean(axis=1)
    for name in ("a","b"):
        obs[f"project_{name}"]=(x[name]*average["c"]).mean(axis=1)
    obs["tower_at_a"]=(x["a"]*(average["a"]-average["c"])).mean(axis=1)
    obs["tower_at_c"]=(x["c"]*(average["c"]-average["d"])).mean(axis=1)
    obs["tower_at_b"]=(x["b"]*(average["a"]-average["d"])).mean(axis=1)
    obs["gap_dc"]=obs["lower_d"]/2-obs["upper_c"]
    obs["gap_ca"]=obs["lower_c"]/2-obs["cross_c"]
    obs["loss_dc_lo"]=obs["lower_d"]-obs["upper_c"]
    obs["loss_dc_hi"]=obs["upper_d"]-obs["lower_c"]
    obs["loss_ca_lo"]=obs["lower_c"]-obs["cross_c"]
    obs["loss_ca_hi"]=obs["upper_c"]-obs["cross_c"]
    obs["cross_a_minus_c"]=obs["cross_a"]-obs["cross_c"]
    obs["cross_d_minus_c"]=obs["cross_d"]-obs["cross_c"]
    raw=(np.roll(w,-2,axis=1)-w)*(np.roll(w,10,axis=1)-np.roll(w,8,axis=1))
    obs["ordinary_b4"]=raw.mean(axis=1)
    return {k:v.reshape(BLOCKS,DRAWS).mean(axis=1) for k,v in obs.items()}


def analyze():
    exact_test()
    seeds={seed(g,c,s) for g in GROUPS for c in range(CHAINS) for s in STREAMS}
    assert len(seeds)==len(GROUPS)*CHAINS*len(STREAMS)
    from hashlib import sha256
    archived={int.from_bytes(sha256(f"{r}:{i}:{s}".encode()).digest()[:8],"big")
              for r in (202611290537,202611290539) for i in range(24) for s in ("outer","inner")}
    assert seeds.isdisjoint(archived)
    for group in GROUPS:
        records=[chain_data(group,c) for c in range(CHAINS)]
        batches={k:np.stack([d[k] for d in records]) for k in records[0]}
        means={k:v.mean(axis=1) for k,v in batches.items()}
        directory=ROOT/group
        write_rows(directory/"batches.csv",[dict(chain=c,batch=b,**{k:v[c,b] for k,v in batches.items()})
                                            for c in range(CHAINS) for b in range(BLOCKS)])
        write_rows(directory/"chains.csv",[dict(chain=c,**{k:v[c] for k,v in means.items()})
                                           for c in range(CHAINS)])
        out={k:estimate(v) for k,v in means.items()}
        out["ratio_upper_dc"]=fieller(means["lower_d"],means["upper_c"])
        out["ratio_upper_ca"]=fieller(means["lower_c"],means["cross_c"])
        out["diagnostics"]={}
        for k in ("w","lower_d","upper_c","lower_c","cross_c","gap_dc","gap_ca"):
            x=means[k]
            v=batches[k]
            out["diagnostics"][k]=dict(hot_minus_cold=welch(x[1::2],x[::2]),split_rhat=split_rhat(v),
                late_minus_early=estimate(v[:,BLOCKS//2:].mean(axis=1)-v[:,:BLOCKS//2].mean(axis=1)))
        for k in ("gap_dc","gap_ca"):
            out[k]["one_sided_bonferroni_lower"]=out[k]["mean"]-t.ppf(.975,CHAINS-1)*out[k]["se"]
        with (directory/"summary.json").open("w") as f:
            json.dump(out,f,indent=2,allow_nan=False)
            f.write("\n")
        print(group,[(k,round(out[k]["mean"]*1e6,3),round(out[k]["lo"]*1e6,3),round(out[k]["hi"]*1e6,3))
                     for k in ("lower_d","upper_d","lower_c","upper_c","cross_c","gap_dc","gap_ca")])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    actions=parser.add_subparsers(dest="action",required=True)
    launch=actions.add_parser("sample")
    launch.add_argument("program",type=Path)
    actions.add_parser("verify")
    actions.add_parser("analyze")
    args=parser.parse_args()
    if args.action=="sample":
        run(args.program.resolve())
    elif args.action=="verify":
        exact_test()
    elif args.action=="analyze":
        analyze()
