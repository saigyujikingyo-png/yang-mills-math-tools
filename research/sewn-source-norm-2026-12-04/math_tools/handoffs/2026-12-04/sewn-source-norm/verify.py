"""Recompute both frozen reports, independent signed contractions, exact models and optional seed replay."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

import analyze
import exact
import masks
import residual
from sample import HERE, SPLITS


def compare(current,saved):
    if isinstance(current,dict):
        assert current.keys()==saved.keys()
        for k in current: compare(current[k],saved[k])
    elif isinstance(current,list):
        assert len(current)==len(saved)
        for a,b in zip(current,saved): compare(a,b)
    elif isinstance(current,float):
        np.testing.assert_allclose(current,saved,rtol=8e-12,atol=3e-19)
    else: assert current==saved


def independent_contractions():
    bcfg=json.loads((HERE/"coefficients.json").read_text())
    b=np.array(bcfg["numerators"])/bcfg["denominator"]
    co=np.array([1,-44,256])/256
    rows,_=analyze.load_rows("confirmation")
    wi=np.zeros(len(SPLITS))
    for i in range(3):
        for j in range(3):
            wi[SPLITS.index((min(i,j)+1,max(i,j)+1))]+=co[i]*co[j]
    for (u,v),value in zip(bcfg["splits"],b):
        lag=u+v
        wi[SPLITS.index((u,v))]+=value
        wi[SPLITS.index((lag//2,(lag+1)//2))]-=value
    combined=np.einsum("...j,j->...",rows,wi)
    y,z=analyze.linear_rows(rows)
    np.testing.assert_allclose(combined,y+z@b,rtol=5e-13,atol=5e-18)
    data=json.loads((HERE/"report.json").read_text())["confirmation"]
    np.testing.assert_allclose(combined.mean(axis=1).mean(),data["mean"],rtol=2e-13)
    with np.load(HERE/"residual.npz",allow_pickle=False) as z:
        raw=z["cuts"]
    h=raw[...,0]
    arms=[raw[...,4+6*i:10+6*i] for i in range(3)]
    rows=json.loads((HERE/"residual-report.json").read_text())
    for key,alpha,index in (("Q(1,2)",1/16,1),("Q(0,1)",1/4,3)):
        legs=[(s[...,index]+s[...,index+1])/2-alpha*h for s in arms]
        mean_square=(sum(legs)**2-sum(v*v for v in legs))/6
        np.testing.assert_allclose(mean_square.mean(),rows["layouts"][key]["residual"]["mean"],rtol=2e-13)
    f=[s[...,0] for s in arms]
    g=[s[...,5] for s in arms]
    product=(sum(f)*sum(g)-sum(x*y for x,y in zip(f,g)))/6
    np.testing.assert_allclose(product.mean(),rows["cube"]["fork_cross"]["mean"],rtol=3e-13)
    for key,sgn in (("plus",1),("minus",-1)):
        legs=[8*x+sgn*y/8 for x,y in zip(f,g)]
        alt=(sum(legs)**2-sum(v*v for v in legs))/6
        np.testing.assert_allclose(alt.mean(),rows["cube"][key]["mean"],rtol=3e-13)


def run(args):
    compare(analyze.study(),json.loads((HERE/"report.json").read_text()))
    compare(residual.report(),json.loads((HERE/"residual-report.json").read_text()))
    independent_contractions()
    assert exact.audit()==504 and masks.audit()==4096
    print("Both reports, independent signed contractions, 504 equal-lag identities and 4096 mask summands passed.")
    print("Confirmation and residual input hashes",*[sha256((HERE/name).read_bytes()).hexdigest()
          for name in ("confirmation.npz","residual.npz")])
    if args.upstream:
        prior=HERE.parent/"signed47"
        subprocess.run([sys.executable,"-B","check.py","--purity"],cwd=prior,check=True,stdout=subprocess.DEVNULL)
        print("Round 47 source, true old-plane signed data and short-circle purity replayed.")
    if args.lean:
        subprocess.run(["lean","SewnSourceNorm.lean"],cwd=HERE,check=True)
        print("Ten rational scalar statements passed in Lean.")
    if args.fixture or args.seeds:
        jobs=str(args.jobs)
        for script,cohort in (("sample.py",["pilot"]),("sample.py",["confirmation"]),("residual.py",[])):
            cmd=[sys.executable,"-B",str(HERE/script),*cohort,"--jobs",jobs]
            if not args.seeds: cmd+=["--fixture"]
            subprocess.run(cmd,check=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for flag in ("lean","upstream","fixture","seeds"): parser.add_argument("--"+flag,action="store_true")
    parser.add_argument("--jobs",type=int,default=8,choices=range(1,25))
    run(parser.parse_args())
