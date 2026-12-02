"""Preassigned ordinary Wilson thermodynamic integration and correlated CC comparison."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import time

import numpy as np
from scipy.stats import t as student


ROOT = Path(__file__).resolve().parent
DEFAULT_DATA = ROOT / "mixed_center_integration_data"
END = 2.510363
TIMES = (4, 6, 8)
CHAINS = 8
BASE_BLOCK = 32
COEFFICIENT = {4: 4, 6: -12, 8: 8}
HEADER = "time,node,chain,beta,seed,hot,block,p_conditional,p_raw"


def cc(degree):
    angles = np.arange(degree+1) * np.pi / degree
    nodes = END * (1-np.cos(angles)) / 2
    weights = np.full(degree+1, 1 / (degree**2-1))
    middle = np.ones(degree-1)
    for j in range(1, degree//2):
        middle -= 2*np.cos(2*j*angles[1:-1]) / (4*j**2-1)
    middle -= np.cos(degree*angles[1:-1]) / (degree**2-1)
    weights[1:-1] = 2*middle/degree
    weights *= END/2
    for j in range(degree+1):
        assert abs(np.dot(weights,(nodes/END)**j) - END/(j+1)) < 3e-14
    return nodes, weights


def rules():
    betas, fine = cc(32)
    coarser, small = cc(16)
    assert np.allclose(betas[::2], coarser, atol=1e-15, rtol=0)
    coarse = np.zeros(len(fine))
    coarse[::2] = small
    return betas, {"CC32": fine, "CC16": coarse, "CC32-CC16": fine-coarse}


def settings(beta):
    return (416, 3072) if beta >= 1.75 else (160, 1536)


def seed_for(node, n, chain):
    name = f"YM-independent-cc32-actions-20261129-v1/{node}/{n}/{chain}"
    return int.from_bytes(hashlib.sha256(name.encode()).digest()[:8], "big")


def run(directory, exe, workers):
    if not 1 <= workers <= 8:
        raise ValueError("choose 1 to 8 independent workers")
    betas, quadratures = rules()
    directory.mkdir(parents=True, exist_ok=False)
    with (directory/"nodes.csv").open("w",newline="") as f:
        out=csv.writer(f)
        out.writerow(["node","beta","w32","w16","warm","measured"])
        for i,beta in enumerate(betas):
            out.writerow([i,repr(beta),quadratures["CC32"][i],quadratures["CC16"][i],
                          *(settings(beta) if i else (0,0))])
    subprocess.run([exe,"--check"],check=True)
    seeds={seed_for(i,n,c) for i in range(1,33) for n in TIMES for c in range(CHAINS)}
    assert len(seeds)==32*len(TIMES)*CHAINS

    def one(n, chain):
        jobs=[]
        for i,beta in enumerate(betas[1:],start=1):
            warm,measured=settings(beta)
            jobs.append(f"{i} {chain} {beta:.17g} {seed_for(i,n,chain)} "
                        f"{chain%2} {warm} {measured} {BASE_BLOCK}\n")
        start=time.monotonic()
        p=subprocess.run([exe,str(n)],input="".join(jobs),text=True,
                         stdout=subprocess.PIPE,check=True)
        raw=p.stdout
        assert len(raw.splitlines())==sum(settings(beta)[1]//BASE_BLOCK for beta in betas[1:])
        with gzip.open(directory/f"nt{n}-chain{chain}.csv.gz","wt") as f:
            f.write(HEADER+"\n"+raw)
        return n,chain,time.monotonic()-start

    total=time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tasks=[pool.submit(one,n,c) for c in range(CHAINS) for n in reversed(TIMES)]
        for task in as_completed(tasks):
            n,c,duration=task.result()
            print(f"N={n}, chain={c}: {duration:.1f} s, elapsed {time.monotonic()-total:.1f} s",
                  flush=True)
    (directory/"runtime.txt").write_text(f"{workers} workers, {time.monotonic()-total:.2f} s\n")


def read(directory):
    betas,_=rules()
    data={}
    for n in TIMES:
        for c in range(CHAINS):
            with gzip.open(directory/f"nt{n}-chain{c}.csv.gz","rt") as f:
                rows=list(csv.DictReader(f))
            for node in range(1,33):
                selected=[r for r in rows if int(r["node"])==node]
                warm,measured=settings(betas[node])
                assert len(selected)*BASE_BLOCK==measured and warm>0
                for i,r in enumerate(selected,1):
                    assert int(r["time"])==n and int(r["chain"])==c and int(r["block"])==i
                    assert abs(float(r["beta"])-betas[node])<1e-14
                    assert int(r["seed"])==seed_for(node,n,c) and int(r["hot"])==c%2
                data[node,n,c]=np.array([[float(q["p_conditional"]),float(q["p_raw"])]
                                         for q in selected])
    return data


def estimates(data,weights,column=0,contrast=None):
    # Independent (node,N,start) groups. Each group has four independent chains.
    # Retain shared-node covariance by forming the desired weight *before* variance.
    groups=[]; replicas=np.zeros(CHAINS); batch_vars=np.zeros(4)
    for node in range(1,33):
        for n in TIMES:
            factor=6*6**3*COEFFICIENT[n]*weights[node]
            if not factor:continue
            values=[]
            for c in range(CHAINS):
                a=data[node,n,c]
                series=a[:,column] if contrast!="rb-raw" else a[:,0]-a[:,1]
                if contrast=="second-first":
                    half=len(series)//2
                    series=series[half:]-series[:half]
                value=series.mean()*factor
                replicas[c]+=value
                values.append(value)
                for j,size in enumerate((1,2,4,8)):
                    batches=series.reshape(-1,size).mean(1)
                    if len(batches)>1:
                        batch_vars[j]+=(factor/CHAINS)**2*batches.var(ddof=1)/len(batches)
            for hot in (0,1):
                group=np.asarray(values[hot::2]); count=len(group)
                if contrast=="hot-cold":
                    mean=(2*hot-1)*group.mean()
                    var=group.var(ddof=1)/count
                else:
                    mean=group.mean()/2
                    var=group.var(ddof=1)/(4*count)
                groups.append((mean,var,count-1))
    value=sum(g[0] for g in groups)
    variance=sum(g[1] for g in groups)
    df=variance**2 / sum(g[1]**2/g[2] for g in groups)
    se=np.sqrt(variance)
    return value,se,df,student.ppf(.975,df)*se,np.sqrt(batch_vars),replicas


def node_table(data, destination):
    betas,weights=rules()
    with destination.open("w",newline="") as f:
        out=csv.writer(f)
        out.writerow(["node","beta","N","mean_conditional","se_conditional",
                      "mean_raw","se_raw","hot_minus_cold_conditional","w32","w16"])
        for i,beta in enumerate(betas):
            for n in TIMES:
                if i:
                    chain=np.array([data[i,n,c].mean(axis=0) for c in range(CHAINS)])
                    cold,hot=chain[::2],chain[1::2]
                    mean=chain.mean(axis=0)
                    se=np.sqrt((cold.var(axis=0,ddof=1)+hot.var(axis=0,ddof=1))/(2*CHAINS))
                    contrast=hot[:,0].mean()-cold[:,0].mean()
                else:
                    mean=np.zeros(2);se=np.zeros(2);contrast=0.
                out.writerow([i,beta,n,mean[0],se[0],mean[1],se[1],contrast,
                              weights["CC32"][i],weights["CC16"][i]])


def analyze(directory, nodes_file=None):
    data=read(directory)
    betas,weights=rules()
    if nodes_file is not None:
        node_table(data,nodes_file)
    for name,w in weights.items():
        for label,col,contrast in (("conditional",0,None),("raw",1,None),
                     ("conditional-raw",0,"rb-raw"),("hot-cold",0,"hot-cold"),
                     ("second-first",0,"second-first")):
            mean,se,df,half,batches,reps=estimates(data,w,col,contrast)
            print(f"{name:10s} {label:16s} {mean:10.5f} SE {se:8.5f} "
                  f"df {df:6.1f} 95% [{mean-half:.5f}, {mean+half:.5f}]")
            if label=="conditional":
                print("  batch SE (32,64,128,256):"," ".join(f"{x:.5f}" for x in batches))
                rep_se=np.std(reps,ddof=1)/np.sqrt(len(reps))
                print("  eight independent integral replicates:",np.array2string(reps,precision=4),
                      f"SE {rep_se:.5f}")
    print("beta* endpoint p_conditional, p_raw")
    for n in TIMES:
        endpoint=np.array([data[32,n,c].mean(axis=0) for c in range(CHAINS)])
        cold,hot=endpoint[::2],endpoint[1::2]
        se=np.sqrt((cold.var(axis=0,ddof=1)+hot.var(axis=0,ddof=1))/(2*CHAINS))
        print(n,endpoint.mean(axis=0),se)
    print("Descriptive split of CC32 node weights at the preset warmup boundary")
    for mask,label in ((betas<1.75,"beta<1.75"),(betas>=1.75,"beta>=1.75")):
        for col,contrast,label2 in ((0,None,"conditional"),(1,None,"raw"),(0,"rb-raw","paired")):
            estimate,se,*_=estimates(data,weights["CC32"]*mask,col,contrast)
            print(f"  {label} {label2}: {estimate:.5f} SE {se:.5f}")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=("run","analyze"))
    parser.add_argument("--out",type=Path,default=DEFAULT_DATA)
    parser.add_argument("--exe",default="/tmp/ym-center-integral-20261129")
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--node-table",type=Path)
    args=parser.parse_args()
    if args.operation=="run":run(args.out,args.exe,args.workers)
    else:analyze(args.out,args.node_table)
