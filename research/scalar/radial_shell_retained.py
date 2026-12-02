"""Replay archived chains and bound the true radius-three/radius-one response."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import numpy as np
from scipy.stats import t
from scalar.radial_shell_pointset_probe import DATA as ORIGINAL, jackknife

DATA = ORIGINAL.with_name("radial_shell_retained_paired_data")
M = 0.088


def load_chain(c):
    p = DATA/f"chain{c:02d}.csv.gz"
    a = np.loadtxt(p, delimiter=",", skiprows=1).reshape(96,16,27)
    old = np.loadtxt(ORIGINAL/p.name, delimiter=",", skiprows=1).reshape(96,3,8,3,10)
    if not (np.all(a[...,0]==np.arange(96)[:,None]) and np.all(a[...,1]==np.arange(16))
            and np.all((a[...,2:11]>=0)&(a[...,2:11]<=2))):
        raise ValueError(f"invalid rows in {p}")
    residual = np.max(abs(a[:,0,2]-old[:,0,0,0,7]))
    ends = a[:,::5,11:].reshape(96,4,2,8)
    if not np.all((ends>=0)&(ends<=2)) or not np.isnan(a[:,np.arange(16)%5!=0,11:]).all():
        raise ValueError(f"unexpected outer-shell records in {p}")
    return a, ends, float(residual)


def run(binary, c):
    p = DATA/f"chain{c:02d}.csv.gz"
    if not p.exists():
        data = subprocess.check_output([str(binary), str(c)])
        if len(data.splitlines()) != 1+96*16:
            raise RuntimeError(f"incomplete chain {c}")
        tmp = p.with_suffix(".partial")
        tmp.write_bytes(gzip.compress(data, compresslevel=5, mtime=0))
        tmp.replace(p)
    load_chain(c)
    print(f"chain {c:02d} verified", flush=True)


def pairs(x):
    count = x.shape[-1]
    return (x.sum(axis=-1)**2-(x*x).sum(axis=-1))/(count*(count-1))


def summarize(records):
    def stats(chains):
        mean2 = pairs(chains[:,0])
        return chains[:,1:].mean(axis=0)-mean2
    val, err = jackknife(stats, records.mean(axis=1))
    edge = t.ppf(.975, len(records)-1)
    lower = val[0]-edge*err[0]
    upper = val[3]+edge*err[3]
    return dict(quantities=["radius1_lower","radius1_upper","radius2_upper","radius3_upper"],
                estimate=val.tolist(), chain_jackknife_se=err.tolist(), radius1_working_lower=lower,
                radius3_working_upper=upper, retention_upper=upper/lower if lower>0 and upper>=0 else None)


def analyze():
    records, residuals, hashes = [], [], {}
    for c in range(12):
        a, ends, err = load_chain(c)
        aa, bb = a[:,:,3:7]-M, a[:,:,7:11]-M
        variational = 2*aa.mean(axis=2)*bb.mean(axis=2)-pairs(bb)
        q = pairs(ends-M).mean(axis=1)
        records.append(np.stack(((a[:,:,2]-M).mean(axis=1),variational.mean(axis=1),
                                  pairs(aa).mean(axis=1),q[:,0],q[:,1]),axis=1))
        residuals.append(err)
        for base in (DATA, ORIGINAL):
            p = base/f"chain{c:02d}.csv.gz"
            hashes[str(p.relative_to(DATA.parent))]=sha256(p.read_bytes()).hexdigest()
    records=np.array(records)
    groups={"cold":records[::2],"hot":records[1::2],"early":records[:,:48],"late":records[:,48:]}
    return dict(primary=summarize(records), diagnostics={k:summarize(v) for k,v in groups.items()},
                previous_ensemble_root_discrepancy=max(residuals), sha256=hashes)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","analyze"))
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args()
    if args.mode=="run":
        DATA.mkdir(exist_ok=True)
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(lambda c:run(args.binary.resolve(),c),range(12)))
    else:
        results=analyze()
        (DATA/"results.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
        print(json.dumps(results["primary"],indent=2))
