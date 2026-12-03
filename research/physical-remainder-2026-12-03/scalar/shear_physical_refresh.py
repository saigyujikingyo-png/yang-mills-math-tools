"""Independent field-dependent refresh witness on P z2 and P v, at h=4a."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import subprocess
import numpy as np
from scipy.stats import t as student

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/"math_tools/handoffs/2026-12-03/physical-remainder"
PLAN=HERE/"design.json"
CONF=json.loads(PLAN.read_text())["schedule"]
UP=ROOT/"scalar/shear_propagated_inner.cpp"
CPP=Path(__file__).with_suffix(".cpp")
LOCK=HERE/"freeze.json"
DATA=HERE/"physical.npz"
def digest(f):
    return sha256(f.read_bytes()).hexdigest()
def inputs():
    return {str(f.relative_to(ROOT)):digest(f) for f in
            (PLAN,Path(__file__),CPP,CPP.with_name("shear_physical_refresh_fixture.py"),UP,
             CPP.with_name("mixed_paired_free_arc_boundary.cpp"),ROOT/"slabs/heatbath.cpp")}


def build(tmp,L):
    assert digest(UP)=="aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"
    header,sep,_=UP.read_text().partition("    // A source i steps")
    assert sep and "side=4, volume=64, width=4" in header
    place=tmp/str(L)
    place.mkdir()
    header=header.replace("side=4, volume=64, width=4",f"side={L}, volume={L**3}, width=16")
    (place/"physical-source.hpp").write_text(header+"};\n}\n")
    exe=place/"refresh"
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize","-I",str(place),
                    "-I",str(CPP.parent),str(CPP),"-o",str(exe)],check=True)
    return exe


def fixture():
    from .shear_physical_refresh_fixture import check
    with TemporaryDirectory() as tmp:
        return {"inputs":inputs(),"controls":{str(L):check(build(Path(tmp),L),L) for L in (4,6)}}


def read():
    assert inputs()==json.loads(LOCK.read_text())["inputs"]
    with np.load(DATA,allow_pickle=False) as z:
        assert z["freeze"].item()==digest(LOCK)
        x=z["frames"]
    assert x.shape==(2,36,64,2,17) and np.isfinite(x).all()
    assert np.array_equal(x[:,:,:,0,15:],x[:,:,:,1,15:]) and np.all(x[:,:,:,:,15:]>=0)
    return x


def sample(mode,jobs):
    assert inputs()==json.loads(LOCK.read_text())["inputs"]
    if mode=="validation" and DATA.exists():
        raise FileExistsError(DATA)
    ids=[0,1,34,35] if mode=="replay" else list(range(CONF["chains"]))
    with TemporaryDirectory() as tmp:
        exe={L:build(Path(tmp),L) for L in (4,6)}
        def one(p):
            L,j=p
            args=[str(j)]+[str(CONF[k]) for k in ("frames","warmup","stride","draws","outer","inner")]
            a=np.loadtxt(BytesIO(subprocess.check_output([exe[L],*args])),delimiter=",")
            assert a.shape==(64,36) and np.all(a[:,0]==j) and np.array_equal(a[:,1],np.arange(64))
            return a[:,2:].reshape(64,2,17)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            seq=list(pool.map(one,[(L,j) for j in ids for L in (4,6)]))
        x=np.stack(seq).reshape(len(ids),2,64,2,17).swapaxes(0,1).copy()
    if mode=="validation":
        with DATA.open("xb") as f:
            np.savez_compressed(f,frames=x,freeze=digest(LOCK))
    else:
        assert np.array_equal(x.view(np.uint64),read()[:,ids].view(np.uint64))
    return {"ids":ids,"frames":128*len(ids),"sha256":digest(DATA)}


def box(data,L):
    N,s,y,p=(8,Q(".43"),Q(".803728741"),Q(".583473007")) if L==4 else (
             6,Q(".27"),Q(".698840310"),Q(".675653956"))
    assert p*(1+s)**2>1+s*s and p*(1+2*y**N)**2>1+2*y**(2*N)
    thermal=s**(262//N)+s**(288//N)
    h=3+6*Q("2.299188")
    limits=[36*L**3]*12+[6*h*L**3]*3+[2*h*h/Q(".2402907280")]*2
    risk=[.0015]*12+[.004]*3+[.003,.002]
    names=[f"W{2*i}" for i in range(12)]+["r1","r5","r9","cost","saving"]
    raw,layered=data.mean(axis=1).transpose(1,2,0)
    stats={}
    for i,name in enumerate(names):
        x=(7*raw[i]+layered[i])/8
        m=float(x.mean())
        se=float(x.std(ddof=1)/np.sqrt(len(x)))
        eps=float(limits[i]*thermal+Q(1,10**10))
        pad=eps+student.isf(risk[i]/(1 if i>=15 else 2),len(x)-1)*se
        item={"mean":m,"se":se,"raw":float(raw[i].mean()),"layered":float(layered[i].mean()),
              "cold":float(x[::2].mean()),"hot":float(x[1::2].mean()),"pad":eps}
        if i!=15:item["lo"]=float(m-pad)
        if i!=16:item["hi"]=float(m+pad)
        stats[name]=item
    lo=lambda n:stats[n]["lo"]
    hi=lambda n:stats[n]["hi"]
    w=[(max(0.,lo(f"W{2*k}")),hi(f"W{2*k}")) for k in range(12)]
    assert all(a<=b for a,b in w) and w[0][0]>0
    for k in range(1,len(w)):
        w[k]=(w[k][0],min(w[k][1],w[k-1][1]*float(y**2)))
        assert w[k][0]<=w[k][1]
    den=max(w[0][0]-2*w[2][1]+w[4][0],float((1-y**4)**2)*w[0][0])
    umin=max(0.,w[4][0]-w[6][1])/(w[0][1]-2*w[2][0]+w[4][1])
    umax=min((w[4][1]-w[6][0])/den,float(y**8/(1-y**4)))
    assert 0<=umin<=umax
    r=[(lo(v),hi(v)) for v in ("r1","r5","r9")]
    points=[r9-u*(r1-r5) for r1 in r[0] for r5 in r[1] for r9 in r[2] for u in (umin,umax)]
    cost=hi("cost")
    assert cost>0
    def floor(a,b):
        return max(0.,a,-b)**2/cost
    def witness(a,b):
        return {"response":[a,b],"D_lower":floor(a,b),"two_D_lower":2*floor(a,b)}
    z0=witness(*r[0])
    z0["two_D_relative_lower"]=z0["two_D_lower"]/w[0][1]
    z2=witness(min(points),max(points))
    norm_upper=w[8][1]-umin**2*den
    assert norm_upper>0
    z2["two_D_relative_lower"]=z2["two_D_lower"]/norm_upper
    z2["norm_upper"]=norm_upper
    z2["u"]=[umin,umax]
    return {"rows":stats,"heat":{"N":N,"S":float(s),"P_shear_upper":float(y)},
            "W_after_support":w,"P_v":z0,"P_z2":z2,"saving_fraction_lower":max(0.,lo("saving"))/(cost+max(0.,lo("saving")))}


def report():
    x=read()
    return {"sha256":digest(DATA),"boxes":{str(L):box(a,L) for L,a in zip((4,6),x)}}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=["fixture","validation","report","replay","replay-all"])
    cli.add_argument("--jobs",type=int,default=6)
    arg=cli.parse_args()
    obj=fixture() if arg.mode=="fixture" else report() if arg.mode=="report" else sample(arg.mode,arg.jobs)
    print(json.dumps(obj,indent=2))
