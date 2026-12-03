"""Independent integer-coefficient reconstruction from the saved IEEE observations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from math import sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import stdtrit

STAGE=Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/common-k2"


def rebuild_four(directory):
    from . import shear_common_k2 as frozen
    spec=frozen.spec()
    worker=frozen.build(directory)
    ids=[0,1,126,127]
    def replay(i):
        params=[i,spec["frames"],spec["warmup"],spec["stride"],spec["inner_observations"],
                spec["outer_seed"],spec["inner_stream_base"]]
        raw=np.loadtxt(BytesIO(subprocess.check_output([worker,*map(str,params)])),delimiter=",")
        assert (raw[:,0]==i).all() and np.array_equal(raw[:,1],np.arange(spec["frames"]))
        return raw[:,2:].reshape(spec["frames"],2,12)
    with ThreadPoolExecutor(max_workers=4) as pool:
        frames=np.stack(list(pool.map(replay,ids)))
    checkpoint=directory/"cold-four.npz"
    np.savez_compressed(checkpoint,ids=ids,frames=frames)
    return checkpoint


def check(compare=None):
    archive=STAGE/"fresh.npz"
    with np.load(archive,allow_pickle=False) as f:
        frames=f["frames"]
    n,draws,methods,words=frames.shape
    assert (n,draws,methods,words)==(128,96,2,12)
    report=json.loads((STAGE/"analysis.json").read_text())
    assert sha256(archive.read_bytes()).hexdigest()==report["archive_sha256"]
    stats={}
    for i,label in enumerate(("same_frame_all_origin_raw","four_cut_conditional_mean_products")):
        chain=[]
        for observations in frames[:,:,i]:
            sums=[sum(map(F.from_float,map(float,col))) for col in observations.T]
            linear=128*(sums[0]+sums[1]-sums[2]-sums[3])
            cost1=sums[4]+2*sums[5]+sums[6]
            cost2=sums[7]+2*sums[8]+sums[9]
            chain.append((linear-cost1+cost2-256*sums[11])/(4096*draws))
        mean=sum(chain)/n
        se2=sum((x-mean)**2 for x in chain)/(n*(n-1))
        observed=report["estimators"][label]["primary"]
        assert abs(float(mean)-observed["mean"])<1e-16 and abs(sqrt(se2)-observed["se"])<1e-16
        stats[label]={"exact_mean":str(mean),"exact_SE_squared":str(se2)}
    tail=F(43,100)
    thermal=F(769,2)*(tail**27+tail**28)
    numerical=F(609,512*10**11)
    radius=stdtrit(n-1,1-.035/2)*sqrt(se2)+float(thermal+numerical)
    decision=[float(mean)-radius,float(mean)+radius]
    assert np.max(abs(np.asarray(decision)-report["primary_working_interval"]))<1e-16
    out={"methods":stats,"exact_thermal":str(thermal),"exact_numeric":str(numerical),
         "reconstructed_interval":decision}
    if compare is not None:
        with np.load(compare,allow_pickle=False) as ref:
            ids=ref["ids"]
            assert ids.tolist()==[0,1,126,127]
            assert np.array_equal(ref["frames"].view(np.uint64),frames[ids].view(np.uint64))
        out["cold_replay"]={"chains":ids.tolist(),"frames_bit_equal":4*draws,
                            "chain_bytes_sha256":[sha256(frames[i].tobytes()).hexdigest() for i in ids]}
    return out


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    modes=cli.add_mutually_exclusive_group()
    modes.add_argument("--compare",type=Path)
    modes.add_argument("--rebuild-four",action="store_true")
    args=cli.parse_args()
    with TemporaryDirectory() as work:
        four=rebuild_four(Path(work)) if args.rebuild_four else args.compare
        print(json.dumps(check(four),indent=2))
