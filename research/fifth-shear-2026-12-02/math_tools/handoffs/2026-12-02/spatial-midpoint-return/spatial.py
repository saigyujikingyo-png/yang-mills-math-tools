"""Full exterior plaquette ceiling and the 13 nonlinear midpoint witnesses."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
sys.path.insert(0,str(ROOT))
from scalar.shear_joint_block_budget import block_geometry, symmetric
from scalar.shear_displaced_cert import source_separations

BOX = HERE.parent/"joint515-volume"
SHAPE = (12,4,4,4)
Z = tuple(np.ndindex(4,4,4))
AX = (0,1,2,3)


def geometry(common=False):
    edges,face_dist = block_geometry()
    sep = source_separations((6,))
    radii = {z:(sep[6,z]-2)//2 for z in Z}
    near = [z for z in Z if radii[z]==1]
    tetra = [(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    from collections import Counter
    autocorr = Counter(tuple((a-b)%4 for a,b in zip(x,y)) for x in tetra for y in tetra)
    assert autocorr == Counter(near)+Counter({(0,0,0):3})
    halo=[(p,d) for (p,d),v in edges.items() if v==2]
    assert set(p[0] for p,d in halo) <= {10,11,0,1,2,3}
    assert not any(d==0 and p[0] in (3,9) for p,d in halo)
    core=[(p,d) for (p,d),v in edges.items() if v<=1]
    def code(p,d):
        t,x,y,z=p
        return 4*(64*t+x+4*y+16*z)+d
    core.sort(key=lambda pair:code(*pair))
    reflected=[(((1-p[0]-int(d==0))%12,*p[1:]),d) for p,d in core]
    assert set(core)==set(reflected) and len(core)==153
    orders=[]
    positions=Z if common else near
    for shift in ((0,0,0,0),*((6,*z) for z in positions)):
        def move(p):
            return tuple((a+b)%m for a,b,m in zip(p,shift,SHAPE))
        orders.append([code(shift,0)//4,
                       *[code(move(p),d) for p,d in core],
                       *[code(move(p),d) for p,d in reflected]])
    base=set(orders[0][1:154])
    for o in orders[1:]:
        assert not (base&set(o[1:154]))
    dist=np.asarray([face_dist[key] for key in np.ndindex(*SHAPE,6)]).reshape(*SHAPE,6)
    if common:
        assert min(radii.values()) >= 1
        radii=dict.fromkeys(Z,1)
    masks={z:(dist>radii[z]) & (np.roll(dist,(6,*z),AX)>radii[z]) for z in Z}
    return radii,masks,orders


def reduce_table(table):
    t=symmetric(table)
    spec=np.fft.fftn(t,axes=(1,2,3,4)).reshape(len(t),768,6,6)
    assert np.max(abs(spec-spec.conj().swapaxes(-1,-2))) < 1e-11
    smallest=np.linalg.eigvalsh(spec[:,1:]).min(axis=(1,2))
    cross=sum(a*(t[...,i,:]-(t[...,i+3,:]+np.roll(t[...,i+3,:],1,axis=1))/2)
              for i,a in enumerate((2/3,-1/3,-1/3)))
    return smallest,cross


def squared_gradients(cross,masks):
    if len(cross)%2:
        raise ValueError("use disjoint pairs of independent chains")
    pairs=np.zeros(len(cross)//2)
    n=len(cross)
    mid=n//2
    all_pairs=0.
    between_halves=0.
    for z,mask in masks.items():
        g=(cross-np.roll(cross,(6,*z),(1,2,3,4)))*mask
        missing=(~mask).sum(axis=AX)
        assert min(missing)>0
        sums=g.sum(axis=(1,2,3,4))
        pairs+=(g[::2]*g[1::2]).sum(axis=(1,2,3,4,5))
        pairs+=(sums[::2]*sums[1::2]/missing).sum(axis=1)
        # These two alternative pairings are descriptive. The frozen endpoint
        # still uses the independent consecutive pairs above.
        whole=g.sum(axis=0)
        total=sums.sum(axis=0)
        all_pairs+=np.sum(whole**2)-np.sum(g**2)
        all_pairs+=np.sum((total**2-np.sum(sums**2,axis=0))/missing)
        between_halves+=np.sum(g[:mid].sum(0)*g[mid:].sum(0))
        between_halves+=np.sum(sums[:mid].sum(0)*sums[mid:].sum(0)/missing)
    return pairs,{"all_distinct_pairs":float(all_pairs/(n*(n-1))),
                  "cross_half_pairs":float(between_halves/(mid*(n-mid)))}


def stat(x,risk):
    se=float(x.std(ddof=1)/np.sqrt(len(x)))
    mean=float(x.mean())
    width=float(student.isf(risk,len(x)-1))*se
    return {"n":len(x),"mean":mean,"chain_or_pair_se":se,"lower":mean-width,"upper":mean+width}


def audit(floor,cross,masks,nonlinear,common=False):
    gradients,sensitivity=squared_gradients(cross,masks)
    f,n,h=(stat(v,.05/3) for v in (floor,gradients,nonlinear))
    upper=None if f["lower"]<=0 else max(0,n["upper"])/(2*f["lower"])
    return {"family_directed_endpoints":3,"fourier_floor":f,"sum_gradient_squared":n,
            "descriptive_gradient_pairings":sensitivity,
            "all_64_affine_upper":upper,"nonlinear_64" if common else "nonlinear_13":h,
            "nonlinear_minus_all_affine_lower":None if upper is None else h["lower"]-upper}


def archived(common=False):
    radii,masks,_=geometry(common)
    with np.load(BOX/"block-face-pairs.npz",allow_pickle=False) as data:
        floor,cross=reduce_table(data["hold"])
        w1=data["hold_calibration"][:,0]
    with np.load(BOX/"replicas.npz",allow_pickle=False) as data:
        a=data["table"]
        assert np.max(abs(a[:,:,0].mean(1)-w1))<1e-12
        lo,hi=a[:,::4,1:3].mean(1).T
    with np.load(BOX/"signed-midpoint.npz",allow_pickle=False) as data:
        assert np.max(abs(data["w1"].mean(1)-w1))<1e-12
        signed=data["layered"].mean(1)
    wnear=sum(signed[:,*z] for z in Z if radii[z]==1)
    if common:
        result=audit(floor,cross,masks,64*lo-wnear,True)
        result["separate_gain_minus_four_fifths_J_lower"]=stat(64*(lo-.8*hi)-.2*wnear,.05)
        return result
    lower_J=13*lo-wnear
    d=hi-lo
    result=audit(floor,cross,masks,lower_J-16*d)
    result["sharper_reflected_lower"]=stat(16*lo-3*hi-wnear,.05/3)
    result["no_reflection_lower_comparator"]=stat(lower_J-26*d,.05/3)
    result["separate_half_fraction_lower"]=stat(.5*lower_J-16*d,.05)["lower"]
    result["original_input_sha256"]={s:sha256((BOX/s).read_bytes()).hexdigest()
                                      for s in ("block-face-pairs.npz","replicas.npz","signed-midpoint.npz")}
    return result


def collect_chain(exe,geom,spec,index,shifts):
    keys=("frames","warmup","stride","skip","copies","burn","kept","outer_seed","inner_seed")
    args=[exe,geom,index,*(spec[k] for k in keys)]
    frames=spec["frames"]
    samples=0
    pair=np.zeros(2)
    fourier=np.zeros((12,4,4,3,6,6),dtype=complex)
    calibrations=np.zeros(2)
    cols=768*6+2
    with subprocess.Popen(list(map(str,args)),stdout=subprocess.PIPE) as proc:
        for j in range(0,frames,8):
            wanted=min(8,frames-j)
            buf=proc.stdout.read(wanted*cols*8)
            if len(buf)!=wanted*cols*8:
                raise IOError(f"short binary output on chain {index}")
            items=np.frombuffer(buf,dtype=np.float64).reshape(wanted,cols)
            draws=(j+np.arange(wanted))%spec["skip"]==0
            assert np.all(items[~draws,-2:]==0)
            samples+=int(draws.sum())
            pair+=items[draws,-2:].sum(0)
            faces=items[:,:-2].reshape(wanted,12,4,4,4,6).transpose(0,1,4,3,2,5)
            mean=faces.mean((2,3,4))
            shear=mean[:,:,:3]-(mean[:,:,3:]+np.roll(mean[:,:,3:],-1,axis=1))/2
            shear-=shear.mean(axis=-1,keepdims=True)
            for k,lag in enumerate((1,6)):
                calibrations[k]+=64*(shear*np.roll(shear,-lag,axis=1)).mean(axis=(1,2)).sum()
            ft=np.fft.rfftn(faces-.6,axes=(1,2,3,4))
            fourier+=np.einsum("ntxyzj,ntxyzk->txyzjk",ft.conj(),ft)
        assert proc.stdout.read(1)==b""
        if proc.wait(): raise RuntimeError(f"chain {index} failed")
    assert samples%shifts==0
    t=np.fft.irfftn(fourier,s=SHAPE,axes=AX)/(768*frames)
    floor,cross=reduce_table(t[None])
    # An independent zero-mode extraction from the reduced plaquette pair table,
    # averaged over the three component choices by cubic symmetry.
    for i,lag in enumerate((1,6)):
        row=cross[0]
        w=sum(a*(row[lag,...,k]-(row[lag,...,k+3]+row[(lag+1)%12,...,k+3])/2)
              for k,a in enumerate((2/3,-1/3,-1/3))).sum()
        assert abs(w-calibrations[i]/frames)<1e-12
    return float(floor[0]),cross[0],pair/samples,calibrations/frames


def simulate(dest,workers,common=False):
    design=HERE/("all-design.json" if common else "design.json")
    spec=json.loads(design.read_text())
    _,_,orders=geometry(common)
    with TemporaryDirectory(prefix="ym-spatial-pairs-") as tmp:
        geom=Path(tmp)/"orders.txt"
        geom.write_text("\n".join(" ".join(map(str,row)) for row in orders))
        exe=Path(tmp)/"paired"
        subprocess.run(["g++","-O3","-march=native","-std=c++17",HERE/"paired.cpp","-o",exe],check=True)
        def run(i):
            row=collect_chain(exe,geom,spec,i,len(orders)-1)
            print(f"verified chain {i}",flush=True)
            return row
        with ThreadPoolExecutor(workers) as pool:
            rows=list(pool.map(run,range(spec["chains"])))
    floor,cross,pair,checks=map(np.stack,zip(*rows))
    np.savez_compressed(dest,floor=floor,cross=cross,pair=pair,calibration=checks,
                        design_hash=sha256(design.read_bytes()).hexdigest())


def confirm(path,common=False):
    design=HERE/("all-design.json" if common else "design.json")
    with np.load(path,allow_pickle=False) as data:
        assert data["design_hash"].item()==sha256(design.read_bytes()).hexdigest()
        floor,cross,pair,w=(data[k] for k in ("floor","cross","pair","calibration"))
    _,masks,_=geometry(common)
    assert cross.shape==(32,*SHAPE,6) and pair.shape==(32,2)
    result=audit(floor,cross,masks,pair[:,0],common)
    if common:
        result["separate_gain_minus_four_fifths_J_upper"]=stat(pair[:,0]-.8*pair[:,1],.05)
    else:
        result["separate_gain_minus_half_J_upper"]=stat(pair[:,0]-.5*pair[:,1],.05)
    result["diagnostic_shared_start_upper"]=stat(pair[:,1],.05)
    result["descriptive_raw_W1_W6"]=w.mean(axis=0).tolist()
    result["direct_gain_by_start"]={"cold":float(pair[::2,0].mean()),
                                    "hot":float(pair[1::2,0].mean())}
    result["input_sha256"]=sha256(path.read_bytes()).hexdigest()
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("archive","generate","confirm"))
    parser.add_argument("--data",type=Path)
    parser.add_argument("--common",action="store_true",help="one radius-one block at all 64 displacements")
    parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    data=args.data or HERE/("all-independent.npz" if args.common else "independent.npz")
    if args.mode=="generate":
        simulate(data,args.workers,args.common)
    else:
        print(json.dumps(archived(args.common) if args.mode=="archive" else confirm(data,args.common),indent=2))
