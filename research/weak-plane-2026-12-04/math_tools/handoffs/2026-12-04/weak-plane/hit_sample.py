"""Targeted multihit re-read and independent outer stream batch of the physical rectangle."""
from concurrent.futures import ThreadPoolExecutor
import argparse
from pathlib import Path
import subprocess
import numpy as np
from sample import build,HERE,digest

NAMES=["G1","G2","h1","h2","rawD11","G1_sa","G2_sa","h1_sa","h2_sa","D11","D12","D22","G_W","G_H","h_W","Gh_W"]
SETS={"revisit":(48,64,907523416099121),"fresh":(24,48,314021390915877)}

def run(out,jobs):
    out.mkdir(exist_ok=False)
    exe=build(out,HERE/"hit.cpp")
    def one(key):
        s,l,i=key;nc,nf,seed=SETS[s]
        args=[l,i,nf,seed,int(s=="fresh")]
        raw=subprocess.run([str(exe),*map(str,args)],check=True,stdout=subprocess.PIPE).stdout
        return key,np.frombuffer(raw,"<f8").reshape(nf,len(NAMES))
    keys=[(s,l,i) for s,(nc,*_) in SETS.items() for i in range(nc) for l in (6,4)]
    with ThreadPoolExecutor(jobs) as pool:rows=dict(pool.map(one,keys))
    data={s:np.array([[rows[s,l,i] for i in range(nc)] for l in (4,6)]) for s,(nc,*_) in SETS.items()}
    with np.load(HERE/"confirm.npz",allow_pickle=False) as ar:
        for i,k in ((4,"rawD11"),(9,"D11"),(10,"D12"),(11,"D22")):
            err=abs(data["revisit"][...,i]-ar["data"][...,list(ar["columns"]).index(k)]).max()
            assert err<2e-13,(k,err)
    for k,v in data.items():print(k,v.shape,digest(v),flush=True)
    np.savez_compressed(out/"hit.npz",**data,columns=NAMES)
    if (HERE/"hit.npz").is_file():
        with np.load(HERE/"hit.npz",allow_pickle=False) as ar:
            for k,v in data.items():assert digest(ar[k])==digest(v)
        print("All 144 multihit streams reproduced.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("output",type=Path);p.add_argument("--jobs",type=int,default=6)
    a=p.parse_args()
    if a.jobs<1:p.error("--jobs must be positive")
    run(a.output.resolve(),a.jobs)
