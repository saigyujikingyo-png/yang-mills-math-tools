"""Independent Wilson follow-up to the rejected signed spatial direction."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t

from . import shear_propagated_inner as old


STAGE = old.STAGE.parent / "column-wall-confirm"
DESIGN = STAGE / "design.json"
DESIGN_SHA = "fbbc5f9cc60e67195ba6c6e1f77b2dd7f9456fc9449fb9a190a8732b0b2e621c"
SAMPLER_SHA = "aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"
FRAME_FILE = STAGE / "fresh.npz"


def spec():
    assert old.digest(DESIGN) == DESIGN_SHA and old.digest(old.CPP) == SAMPLER_SHA
    return json.loads(DESIGN.read_text())


def row(d):
    m,r = map(F, d["weights_M_R"])
    return [2*m,2*r,-2*m,-2*r,-m*m,-2*m*r,-r*r,m*m,2*m*r,r*r,F(0),-F(d["eta"])]


def generate(path, workers):
    d = spec()
    if path.exists():
        raise FileExistsError(path)
    with TemporaryDirectory() as folder:
        base=Path(folder)
        exe=base/"sample"
        old.build(old.CPP,exe)
        old.fixture(exe,base)
        def chain(i):
            args = (i,d["frames"],d["warmup"],d["stride"],d["inner_observations"],
                    d["outer_seed"],d["inner_stream_base"])
            data = np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,args)])),delimiter=",")
            assert data.shape == (d["frames"],26) and np.isfinite(data).all()
            assert (data[:,0]==i).all() and np.array_equal(data[:,1],np.arange(d["frames"]))
            return data[:,2:].reshape(d["frames"],2,12)
        with ThreadPoolExecutor(workers) as pool:
            frames = np.stack(list(pool.map(chain,range(d["chains"]))))
    np.savez_compressed(path,frames=frames,design_sha256=DESIGN_SHA,sampler_sha256=SAMPLER_SHA)
    return {"sha256":old.digest(path),"shape":list(frames.shape)}


def report(path):
    d=spec()
    with np.load(path,allow_pickle=False) as data:
        assert data["design_sha256"].item()==DESIGN_SHA and data["sampler_sha256"].item()==SAMPLER_SHA
        frames=data["frames"]
    assert frames.shape == (d["chains"],d["frames"],2,12) and np.isfinite(frames).all()
    w = np.array(row(d),dtype=float)
    means=frames.mean(axis=1)
    values=means@w
    caps=np.array([1024]*4+[256]*6+[4096]*2)
    bias=abs(w)@caps*(.43**27+.43**28)+(1+sum(abs(w)))*1.e-11
    n=d["chains"]
    def stats(v):
        return {"mean":float(v.mean()),"chain_se":float(v.std(ddof=1)/np.sqrt(n))}
    q=stats(values[:,1])
    crit=float(t.isf(.035/2,n-1))
    radius=crit*q["chain_se"]+bias
    return {"sha256":old.digest(path),"chains":n,"frames_per_chain":d["frames"],
            "raw":stats(values[:,0]),"multilevel":q,"student_critical":crit,
            "total_systematic_allowance":float(bias),
            "primary_two_sided_working":[q["mean"]-radius,q["mean"]+radius],
            "cold_hot_points":[float(values[i::2,1].mean()) for i in (0,1)],
            "W3_descriptive":stats(means[:,1,11]),"weights":list(map(str,row(d)))}


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("generate","report"))
    cli.add_argument("--data",type=Path,default=FRAME_FILE)
    cli.add_argument("--workers",type=int,default=12)
    args=cli.parse_args()
    result=generate(args.data,args.workers) if args.mode=="generate" else report(args.data)
    print(json.dumps(result,indent=2))
