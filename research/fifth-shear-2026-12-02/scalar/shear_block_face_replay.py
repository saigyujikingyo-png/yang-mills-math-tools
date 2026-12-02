"""Translation-averaged original plaquette pairs for exterior block tests."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


ROOT=Path(__file__).resolve().parents[1]
BOX=ROOT/"math_tools/handoffs/2026-12-02/joint515-volume"


def collect(binary,design,index):
    args=[index,*(design[k] for k in ("frames","warmup","stride","seed"))]
    frames=design["frames"]
    sums=np.zeros((12,4,4,3,6,6),dtype=complex)
    check=np.zeros(6)
    with subprocess.Popen([binary,*map(str,args)],stdout=subprocess.PIPE) as proc:
        for start in range(0,frames,8):
            n=min(8,frames-start)
            buf=proc.stdout.read(n*768*6*8)
            faces=np.frombuffer(buf,dtype=np.float64).reshape(n,12,4,4,4,6).transpose(0,1,4,3,2,5)
            means=faces.mean(axis=(2,3,4))
            shear=means[:,:,:3]-(means[:,:,3:]+np.roll(means[:,:,3:],-1,axis=1))/2
            shear-=shear.mean(axis=2,keepdims=True)
            for j in range(6):
                check[j]+=64*(shear*np.roll(shear,-j-1,axis=1)).sum(2).mean(1).sum()/3
            spec=np.fft.rfftn(faces-.6,axes=(1,2,3,4))
            sums+=np.einsum("ntxyzj,ntxyzk->txyzjk",spec.conj(),spec)
        if proc.wait():
            raise RuntimeError(f"plaquette observer failed on chain {index}")
    corr=np.fft.irfftn(sums,s=(12,4,4,4),axes=(0,1,2,3))/(768*frames)
    return corr,check/frames


def simulate(dest,workers):
    train=json.loads((BOX/"design.json").read_text())["block_tests"]["training"]
    val=json.loads((ROOT/"scalar/shear_opposite_confirm_design.json").read_text())
    val["stride"]=val["outer_stride"]
    ref=json.loads((ROOT/"scalar/shear_opposite_confirm_results.json").read_text())
    payload={}
    with TemporaryDirectory() as tmp:
        binary=Path(tmp)/"block"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",
                        Path(__file__).with_name("shear_block_faces.cpp"),"-o",binary],check=True)
        for name,design in (("train",train),("hold",val)):
            with ThreadPoolExecutor(workers) as pool:
                rows=list(pool.map(lambda i:collect(binary,design,i),range(design["chains"])))
            corr,cal=map(np.stack,zip(*rows))
            if name=="hold":
                archive=np.array([r["columns"][:6] for r in ref["records"]])
                error=float(abs(cal-archive).max())
                if error>1e-12:
                    raise ValueError(f"outer chain replay mismatch {error}")
                print("largest difference on all six raw calibrations",error)
            payload[name]=corr
            payload[name+"_calibration"]=cal
    np.savez_compressed(dest,**payload)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--workers",type=int,default=4)
    a=p.parse_args()
    simulate(a.output,a.workers)
