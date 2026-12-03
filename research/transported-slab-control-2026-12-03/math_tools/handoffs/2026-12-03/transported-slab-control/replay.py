"""Rebuild the original 42 columns and a new set of controls, no outer changes."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from pathlib import Path
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
SRC = ROOT/"scalar"
BASE = HERE.parent/"gradient-probe"/"pilot-parity.npz"
BUNDLE = HERE/"transport.npz"
WIDE = HERE/"arm-gram.npz"


def build(folder, L):
    folder.mkdir()
    base = (SRC/"shear_propagated_inner.cpp").read_text()
    obs = (SRC/"shear_r1_bridge.cpp").read_text()
    prev = (SRC/"shear_gradient_probe.cpp").read_text()
    decl = "constexpr int side=4, volume=64, width=4;"
    assert base.count(decl)==1 and obs.count("class BridgeScores {")==1
    (folder/"physical-transfer.hpp").write_text(base.split("\nint main(")[0].replace(
        decl,f"constexpr int side={L}, volume=side*side*side, width=4;"))
    (folder/"score-baseline.hpp").write_text(obs.split("std::array<VRow,2> read_frame(")[0].replace(
        "class BridgeScores {","class BridgeScores { public:")+"\n}\n")
    (folder/"gradient-measure.hpp").write_text(prev.split("\nint main(")[0])
    exe = folder/"sweep"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off",
                    "-fno-tree-vectorize","-I",str(folder),"-I",str(SRC),
                    str(HERE/"sweep.cpp"),"-o",str(exe)],check=True)
    return exe


def run(exe, i, frames, nt=288):
    raw = subprocess.check_output([exe,str(i),str(frames),"320" if nt==288 else "0",
             "6" if nt==288 else "1","12836618500019",str(nt)])
    return np.frombuffer(raw,np.float64).reshape(frames,-1)


def replay(jobs,smoke=False):
    with np.load(BASE,allow_pickle=False) as z:
        old = z["frames"]
    assert old.shape == (2,12,48,42)
    with TemporaryDirectory() as tmp:
        exe = {L:build(Path(tmp)/str(L),L) for L in (4,6)}
        def one(pair):
            i,j=pair
            L=(4,6)[i]
            n=1 if smoke else 48
            u=run(exe[L],j,n)
            assert u.shape==(n,84+1332) and np.isfinite(u).all()
            assert np.array_equal(u[:,:42],old[i,j,:n]), (L,j,abs(u[:,:42]-old[i,j,:n]).max())
            print("matched",L,j,n,flush=True)
            return u[:,42:]
        with ThreadPoolExecutor(jobs) as pool:
            ar=np.stack(list(pool.map(one,[(i,j) for i in (0,1) for j in range(1 if smoke else 12)])))
    if smoke:
        print("one-frame smoke OK",ar.shape)
        return
    ar = ar.reshape(2,12,48,42+1332)
    wide = ar[:,:,:,42:].mean(axis=2).reshape(2,12,2,666)
    ar = ar[:,:,:,:42]
    with np.load(BUNDLE,allow_pickle=False) as z:
        assert np.array_equal(ar,z["frames"])
    with np.load(WIDE,allow_pickle=False) as z:
        assert np.array_equal(wide,z["gram"])
    print("all 48,384 original and 48,384 new entries matched")
    print("all 31,968 expanded outer-chain entries matched")


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--jobs",type=int,default=2)
    p.add_argument("--smoke",action="store_true")
    args=p.parse_args()
    replay(args.jobs,args.smoke)
