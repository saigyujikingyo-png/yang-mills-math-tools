"""Replay the independent midpoint chains with spatial resolution at lags 0, 2, 3, 4."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from .midpoint_purity_joint import DESIGN, OBS
from .ir_fifth_chains import ARCHIVE


LAGS = (0, 2, 3, 4)


def interior_origins(lag):
    valid = {}
    for t in range(12):
        u = (t+lag) % 12
        if t//6 != u//6:
            valid[t] = min(t%6, 5-t%6, u%6, 5-u%6)
    return np.array([t for t, depth in valid.items() if depth == max(valid.values())])


def replay_chain(binary, design, old, chain, frames, lags=LAGS):
    args = [chain, frames, design["warmup_sweeps"], design["outer_stride"],
            design["seed_base"], design["slab_sweeps"]]
    totals = np.zeros((len(lags), 4, 4, 4))
    worst = 0.
    with subprocess.Popen([binary, *map(str, args)], stdout=subprocess.PIPE) as proc:
        for start in range(0, frames, 8):
            n = min(8, frames-start)
            slab = np.frombuffer(proc.stdout.read(n*2*12*64*3*8), dtype=np.float64)
            raw, layered = slab.reshape(n, 2, 12, 4, 4, 4, 3).transpose(1,0,2,3,4,5,6)
            avg = raw.mean(axis=(2,3,4))
            zero_mode = np.stack([64*(avg*np.roll(avg,-k,axis=1)).sum(-1).mean(1)/3
                                  for k in range(1,7)],axis=1)
            archived = old[chain,start:start+n]
            worst = max(worst, float(abs(zero_mode-archived[:,:6]).max()))
            for j,k in enumerate(lags):
                if k:
                    origins = (interior_origins(k)+(chain+np.arange(start,start+n)[:,None])%6)%12
                    left = layered[np.arange(n)[:,None],origins]
                    right = layered[np.arange(n)[:,None],(origins+k)%12]
                else:
                    left = right = raw
                a = np.fft.rfftn(left,axes=(2,3,4))
                b = a if not k else np.fft.rfftn(right,axes=(2,3,4))
                power = (a.conj()*b).sum(axis=(1,5))/(left.shape[1]*64*3)
                grid = np.fft.irfftn(power,s=(4,4,4),axes=(1,2,3)).transpose(0,3,2,1)
                if k:
                    worst = max(worst,float(abs(grid.sum((1,2,3))-archived[:,5+k]).max()))
                totals[j] += grid.sum(0)
            if worst > 1e-10:
                raise ArithmeticError(f"archived spatial sums differ by {worst} on chain {chain}")
        if proc.wait():
            raise RuntimeError(f"observer failed on chain {chain}")
    return {"chain":chain, "max_archived_error":worst, "C":(totals/frames).tolist()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--frames",type=int,default=64)
    parser.add_argument("--chains",type=int,default=16)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--ensemble", choices=("midpoint","confirmation","target"), default="midpoint")
    parser.add_argument("--lags",type=int,nargs="+",default=LAGS,help="time separations from 0 to 6")
    args = parser.parse_args()
    if args.ensemble == "midpoint":
        design_file, archive, array = DESIGN, OBS, "midpoint"
    elif args.ensemble=="confirmation":
        design_file, archive, array = DESIGN.with_name("fifth-confirmation-design.json"), ARCHIVE, "confirm"
    else:
        design_file, archive, array = DESIGN.with_name("fifth-target-design.json"), ARCHIVE, "target"
    design = json.loads(design_file.read_text())
    if len(set(args.lags))!=len(args.lags) or not all(0<=k<=6 for k in args.lags):
        parser.error("choose distinct time separations between 0 and 6")
    if not (0<args.chains<=design["chains"] and 0<args.frames<=design["frames_per_chain"]
            and args.workers>0):
        parser.error("use positive workers and a recorded prefix of the midpoint chains")
    with TemporaryDirectory() as tmp, np.load(archive,allow_pickle=False) as data:
        binary = Path(tmp)/"observe"
        cpp = Path(__file__).with_name("shear_cancel_observer.cpp")
        subprocess.run(["g++","-std=c++17","-O3","-march=native",str(cpp),"-o",str(binary)],check=True)
        old = data[array]
        with ThreadPoolExecutor(args.workers) as pool:
            records = list(pool.map(lambda i:replay_chain(binary,design,old,i,args.frames,args.lags),
                                    range(args.chains)))
    out = {"design":design_file.name,"frames":args.frames,"lags":args.lags,"records":records}
    args.output.write_text(json.dumps(out,separators=(",",":"))+"\n")
    print(len(records),args.frames,max(r["max_archived_error"] for r in records))
