"""Reflected Wilson arm products for a frozen same-source propagation test."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from . import shear_propagated_inner as archive


STAGE = archive.STAGE.parent / "common-k2"
DESIGN = STAGE / "design.json"
FRESH = STAGE / "fresh.npz"
MEMBER = Path(__file__).with_name("shear_ordered_arm_row.inc")
PARENT_HASH = "aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"


def spec():
    d = json.loads(DESIGN.read_text())
    assert d["k"]==2 and d["weights_M_R"]==["1/64","1/64"] and d["eta"]=="1/16"
    assert d["slab_width"]==4 and d["period"]==224 and d["side"]==4
    assert d["beta"]=="2.299188" and archive.digest(archive.CPP)==PARENT_HASH
    return d


def row(m,r,eta):
    return (2*m,2*r,-2*m,-2*r,-m*m,-2*m*r,-r*r,m*m,2*m*r,r*r,F(0),-eta)


def build(temp,k=2):
    if k<0 or (k+3)//2+2>4:
        raise ValueError("A source would extend beyond a four-slice arm.")
    # The historic generator is content-addressed by two earlier experiments.
    # Keep the original action, moment observations, RNG and conditional sweeps.
    assert archive.digest(archive.CPP)==PARENT_HASH
    source=archive.CPP.read_text()
    begin=source.index("    // A source i steps")
    end=source.index("    std::array<Row,2> observe",begin)
    sample=temp/"ordered.cpp"
    sample.write_text(source[:begin]+'#include "shear_ordered_arm_row.inc"\n'+source[end:])
    exe=temp/"common-arms"
    subprocess.run(["g++","-std=c++17","-O3","-march=native",f"-DYM_PROPAGATION_ORDER={k}",
                    "-I",str(MEMBER.parent),str(sample),"-o",str(exe)],check=True)
    return exe


def raw_reference(field):
    """Independent complex-matrix loop reconstruction and translation averages."""
    w,x,y,z=np.moveaxis(field,-1,0)
    u=np.empty(field.shape[:-1]+(2,2),complex)
    u[...,0,0],u[...,0,1],u[...,1,0],u[...,1,1]=w+1j*x,y+1j*z,-y+1j*z,w-1j*x
    def move(arr,mu):
        return np.roll(arr,-1,axis=(0,3,2,1)[mu])
    def traces(i,j):
        a,b=u[...,i,:,:],u[...,j,:,:]
        front,back=a@move(b,i),b@move(a,j)
        def half(first,second):
            return (first*second.conj()).sum(axis=(-2,-1)).real.mean(axis=(1,2,3))/2
        return half(front,back),half(front@move(move(b,i),j),b@move(b,j)@move(move(a,j),j))
    def shift(arr,j):
        return np.roll(arr,-j,axis=0)
    orientations=[]
    for i,j,common in ((1,2,3),(2,3,1),(3,1,2)):
        p,r=traces(i,common)
        q,s=traces(j,common)
        words=np.column_stack((p-q,r-s))
        bond=traces(0,i)[0]-traces(0,j)[0]+(words[:,0]+shift(words[:,0],1))/2
        source=bond-shift(bond,1)
        terms=[]
        for lag in (3,4):
            terms.extend(words.T@(shift(source,lag)-shift(source,-lag-2))/(2*len(source)))
        for lag in (2,3):
            g=words.T@shift(words,lag)/len(source)
            terms.extend(((g+g.T)/2)[np.triu_indices(2)])
        terms.extend([-np.mean(shift(source,-2)*shift(source,lag)) for lag in (3,4)])
        orientations.append(terms)
    return 64*np.mean(orientations,axis=0)


def fixture(exe,temp):
    legacy=temp/"original"
    archive.build(archive.ORIGINAL,legacy)
    data=subprocess.check_output([legacy,"--fixture"])
    size=32*64*4*4*8
    field=np.frombuffer(data[:size],dtype=np.float64).reshape(32,4,4,4,4,4)
    old=np.fromstring(data[size:].decode(),sep=",")[2:]
    observed=np.fromstring(subprocess.check_output([exe,"--fixture"]).decode(),sep=",")[2:]
    ref=raw_reference(field)
    assert old.size==50 and observed.size==24 and np.isfinite(observed).all()
    ext=float(np.max(np.abs(observed[:12]-ref)))
    common=float(np.max(np.abs(observed[[0,1,4,5,6,10]]-old[[42,43,20,21,24,49]])))
    sign_error=float(abs(observed[11]+ref[11]))
    assert max(ext,common)<2e-13 and sign_error>1e-12
    return {"raw_12_max_error":ext,"archived_6_max_error":common,
            "wrong_W4_reflection_absolute_error":sign_error}


def spin_control(p):
    # R=-2M makes the mixed cost and the net frozen word both nonzero.
    a=(F(1),F(-2))
    g=(1-p*p)/2
    def cut_row(mean):
        def obs(t,i):
            return (mean[t]-mean[t+2])/2 if i==2 else a[i]*mean[t]
        def pair(lag,i,j):
            l=lag//2
            def halves(u,v):
                return (-obs(-u-2,i) if i==2 else obs(-u,i))*obs(v,j)
            return (halves(l,lag-l)+halves(lag-l,l))/2
        b=[(pair(l,i,2)+pair(l,2,i))/2 for l in (3,4) for i in (0,1)]
        c=[(pair(l,i,j)+pair(l,j,i))/2 for l in (2,3) for i,j in ((0,0),(0,1),(1,1))]
        return b+c+[pair(3,2,2),pair(4,2,2)]
    raw=[F(0)]*12
    cond=[F(0)]*12
    for chain in product((F(-1),F(1)),repeat=9):
        weight=F(1,2)
        for x,y in zip(chain,chain[1:]):
            weight*=(1+x*y*p)/2
        for i,y in enumerate(cut_row(dict(zip(range(-4,5),chain)))):
            raw[i]+=weight*y
    for x,y,z in product((-1,1),repeat=3):
        weight=(1+x*y*p**4)*(1+y*z*p**4)/8
        mean={}
        for base,left,right in ((-4,x,y),(0,y,z)):
            for j in range(5):
                mean[base+j]=(left*p**j+right*p**(4-j))/(1+left*right*p**4)
        for i,val in enumerate(cut_row(mean)):
            cond[i]+=weight*val
    expected=[u*g*p**l for l in (3,4) for u in a]
    expected += [u*p**l for l in (2,3) for u in (a[0]**2,a[0]*a[1],a[1]**2)]
    expected += [g*g*p**l for l in (3,4)]
    assert cond==raw==expected and raw[11]>0
    return {"W4":str(raw[11]),"mixed_cost_2":str(raw[5]),"checked":len(raw)}


def controls():
    w=row(F(1,64),F(1,64),F(1,16))
    electric={}
    for u,sign in ((F(1,2),1),(F(9,10),-1)):
        p,s=u**4,u**6
        g=(1-p*p)/2
        values=[g*p**3/2,0,g*p**4/2,0,p*p/2,0,s*s/2,p**3/2,0,s**3/2,g*g*p**3/2,g*g*p**4/2]
        val=sum(x*y for x,y in zip(w,values))
        assert val*sign>0
        electric[str(u)]={"D2":str(val),"W4":str(values[11])}
    return {"left_W4_nodes":[-4,-3,-2],"right_W4_nodes":[2,3,4],"fixed_spatial_cuts":[-4,0,4],
            "pure_electric":electric,"spin":{str(p):spin_control(p) for p in (F(1,3),F(3,4))}}


def inputs():
    files=[DESIGN,Path(__file__),MEMBER,archive.CPP,archive.ORIGINAL,
           MEMBER.with_name("mixed_paired_free_arc_boundary.cpp"),archive.ROOT/"slabs/heatbath.cpp",
           Path(archive.__file__)]
    return {str(p.relative_to(archive.ROOT)):archive.digest(p) for p in files}


def preflight():
    spec()
    with TemporaryDirectory() as folder:
        temp=Path(folder)
        return {"inputs":inputs(),"controls":controls(),"same_field":fixture(build(temp),temp)}


def generate(path,workers):
    d=spec()
    if path.exists():
        raise FileExistsError(f"{path} already exists")
    verified=json.loads((STAGE/"preflight.json").read_text())
    assert verified["inputs"]==inputs() and verified["controls"]==controls()
    with TemporaryDirectory() as folder:
        temp=Path(folder)
        exe=build(temp)
        assert fixture(exe,temp)==verified["same_field"]
        def measure(i):
            args=(i,d["frames"],d["warmup"],d["stride"],d["inner_observations"],d["outer_seed"],d["inner_stream_base"])
            raw=subprocess.check_output([exe,*map(str,args)])
            arr=np.loadtxt(BytesIO(raw),delimiter=",",ndmin=2)
            assert arr.shape==(d["frames"],26) and np.isfinite(arr).all()
            assert (arr[:,0]==i).all() and np.array_equal(arr[:,1],np.arange(d["frames"]))
            return arr[:,2:].reshape(d["frames"],2,12)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            frames=np.stack(list(pool.map(measure,range(d["chains"]))))
    with path.open("xb") as output:
        np.savez_compressed(output,frames=frames,preflight_sha256=archive.digest(STAGE/"preflight.json"))
    return {"shape":list(frames.shape),"sha256":archive.digest(path)}


def report(path):
    d=spec()
    assert json.loads((STAGE/"preflight.json").read_text())["inputs"]==inputs()
    with np.load(path,allow_pickle=False) as f:
        assert f["preflight_sha256"].item()==archive.digest(STAGE/"preflight.json")
        frames=f["frames"]
    n=d["chains"]
    assert frames.shape==(n,d["frames"],2,12) and np.isfinite(frames).all()
    m,r=map(F,d["weights_M_R"])
    coef=row(m,r,F(d["eta"]))
    w=np.asarray(coef,float)
    x=frames.mean(axis=1)
    means=x@w
    crit=float(student.isf(.035/2,n-1))
    thermal=float(abs(w)@np.array([1024]*4+[256]*6+[4096]*2))*(.43**27+.43**28)
    margin=(1+abs(w).sum())*1e-11
    def stats(v):
        return {"mean":float(v.mean()),"se":float(v.std(ddof=1)/np.sqrt(n)),
                "cold":float(v[::2].mean()),"hot":float(v[1::2].mean())}
    estimators={}
    for i,name in enumerate(d["estimators"]):
        a=x[:,i]
        linear=a[:,:4]@w[:4]
        diag=a[:,[4,6,7,9]]@w[[4,6,7,9]]
        mix=a[:,[5,8]]@w[[5,8]]
        components=linear+diag+mix
        assert np.max(abs(components+a[:,11]*w[11]-means[:,i]))<1e-15
        estimators[name]={k:stats(v) for k,v in {
            "primary":means[:,i],"N2":components,"W3":a[:,10],"W4":a[:,11],
            "linear":linear,"signed_diag":diag,"signed_mixed":mix,"signed_net_cost":diag+mix}.items()}
    primary=stats(means[:,1])
    radius=crit*primary["se"]+thermal+margin
    return {"inputs":inputs(),"archive_sha256":archive.digest(path),"shape":list(frames.shape),
            "raw_coefficients":list(map(str,coef)),"estimators":estimators,"thermal":thermal,
            "numeric_allowance":float(margin),"student_critical":crit,"n_external_chains":n,
            "primary_working_interval":[primary["mean"]-radius,primary["mean"]+radius],
            "paired_raw_minus_inner":stats(means[:,0]-means[:,1]),
            "bare_se_over_inner_se":{k:estimators[d["estimators"][0]][k]["se"]/estimators[d["estimators"][1]][k]["se"]
                                     for k in ("primary","N2","W3","W4")}}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("preflight","generate","report"))
    cli.add_argument("--data",type=Path,default=FRESH)
    cli.add_argument("--workers",type=int,default=8)
    args=cli.parse_args()
    if args.mode=="preflight":
        result=preflight()
    elif args.mode=="generate":
        result=generate(args.data,args.workers)
    else:
        result=report(args.data)
    print(json.dumps(result,indent=2))
