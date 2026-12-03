"""Independent sampling and simultaneous inference for two parts of one Wilson omission."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from . import shear_common_addback as projection
from . import shear_common_k2 as old


ROOT=Path(__file__).resolve().parents[1]
STAGE=ROOT/"math_tools/handoffs/2026-12-03/joint-field"
DESIGN=STAGE/"design.json"
CPP=Path(__file__).with_suffix(".cpp")
OLD_SHA="44918d1f9ba976db35d2c7f3a6c9827a3421c02f9f2d241692061153da5eee18"
NAMES=("B3_M","B3_R","B4_M","B4_R","G2_MM","G2_MR","G2_RR","G3_MM","G3_MR","G3_RR",
       "W3","W4","R","C_field","C_constant","H0","H1","H2","W5")


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def build(temp):
    source=old.archive.CPP.read_text()
    assert digest(old.archive.CPP)==old.PARENT_HASH
    begin=source.index("    // A source i steps")
    end=source.index("    std::array<Row,2> observe",begin)
    main=source.index("\nint main(")
    inc='#include "shear_ordered_arm_row.inc"\n'
    (temp/"joint-frozen-k2.hpp").write_text(source[:begin]+inc+source[end:main])
    exe=temp/"joint"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off","-fno-tree-vectorize","-DYM_PROPAGATION_ORDER=2",
                    "-I",str(CPP.parent),"-I",str(temp),str(CPP),"-o",str(exe)],check=True)
    return exe


def sources():
    files=[DESIGN,CPP,Path(__file__),old.MEMBER,old.archive.CPP,old.archive.ORIGINAL,Path(old.__file__),
           Path(projection.__file__),Path(old.archive.__file__),CPP.with_name("mixed_paired_free_arc_boundary.cpp"),
           ROOT/"slabs/heatbath.cpp"]
    return {str(p.relative_to(ROOT)):digest(p) for p in files}


def complex_check(field):
    """Reconstruct all seven added observations directly from oriented 2x2 matrices."""
    w,x,y,z=np.moveaxis(field,-1,0)
    u=np.empty(w.shape+(2,2),complex)
    u[...,0,0],u[...,0,1],u[...,1,0],u[...,1,1]=w+1j*x,y+1j*z,-y+1j*z,w-1j*x
    def hop(arr,mu,step=1):
        return np.roll(arr,-step,axis=(0,3,2,1)[mu])
    def adj(a):
        return a.conj().swapaxes(-1,-2)
    def inner(a,b):
        return (a.conj()*b).sum(axis=(-1,-2)).real/2
    def staples(mu,nu):
        a,b=u[...,mu,:,:],u[...,nu,:,:]
        return b@hop(a,nu)@adj(hop(b,mu)),adj(hop(b,nu,-1))@hop(a,nu,-1)@hop(hop(b,nu,-1),mu)
    def traces(i,j):
        a,b=u[...,i,:,:],u[...,j,:,:]
        l,r=a@hop(b,i),b@hop(a,j)
        return (inner(l,r).mean(axis=(1,2,3)),inner(l@hop(hop(b,i),j),r@adj(hop(a,j))@hop(b,j)@hop(hop(a,j),j)).mean(axis=(1,2,3)))
    def roll(obs,lag):
        return np.roll(obs,-lag,axis=0)
    coords=np.indices(field.shape[1:4])
    totals=[]
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        mask=(coords[3-i]+coords[3-j])%2==0
        a,b=traces(i,k);c,d=traces(j,k)
        m,r=a-c,b-d
        electric=traces(0,i)[0]-traces(0,j)[0]
        source=electric-roll(electric,1)+(m-roll(m,2))/2
        word=(m+r)/64
        pi,mi=staples(k,i);pj,mj=staples(k,j)
        hp,hm=staples(k,0)
        g,hs=pi+mi-pj-mj,pi+mi+pj+mj
        link=u[...,k,:,:]
        val=inner(link,g)
        tangent=(val[...,None,None]*link-g)*(2.299188/8)
        static=3*val/8+inner(tangent,hs)
        plus,minus=inner(tangent,hp),inner(tangent,hm)
        rate=np.select([np.sqrt(inner(hs,hs))>=3.0000000001,np.sqrt(inner(hs,hs))>=2.0000000001],
                       [.4676306862,.3632769314],.2402907280)
        square=((static+plus+minus)**2)[:,mask]
        cost=(square*(1/roll(rate,1)[:,mask]+1/roll(rate,-1)[:,mask])/2).sum(axis=1).mean()
        fixed=(square/.2402907280).sum(axis=1).mean()
        right=roll(source,2)-roll(word,1)
        left=-roll(source,-4)-roll(word,-1)
        response=4*(right*(static+2*minus)[:,mask].sum(axis=1)+left*(static+2*plus)[:,mask].sum(axis=1)).mean()
        def moment(lag):
            return -64*(roll(source,-2)*roll(source,lag)).mean()
        def pairing(lag):
            return 32*(word*roll(source,lag)-roll(source,-2)*roll(word,lag)).mean()
        h=[moment(4+s)-2*pairing(3+s)+64*(word*roll(word,2+s)).mean() for s in range(3)]
        totals.append([response,cost,fixed,*h,moment(5)])
    return np.mean(totals,axis=0)


def controls():
    """Frozen field mixtures with conditionally independent coordinates and a blind interaction."""
    checks=0
    for a in (F(-1),F(0),F(1,3)):
        for b in (F(-2,3),F(1,4)):
            for mixed in (F(0),F(5,4)):
                d=e=rcost=ccost=F(0)
                for weight,p,r in ((F(1,3),F(1,4),F(1,2)),(F(2,3),F(3,4),F(1,3))):
                    # Conditional Walsh basis. The centered score is X + 2Y.
                    d+=weight*(p*a*a+r*b*b+(p+r-p*r)*mixed*mixed)
                    e+=weight*(a+2*b)
                    rcost+=weight*(1/p+4/r)
                    ccost+=weight*5/F(1,4)
                for t in (F(-1,5),F(0),F(1,9),e/rcost):
                    assert 2*t*e-t*t*ccost<=2*t*e-t*t*rcost<=d
                    checks+=1
    return checks


def fixture():
    with TemporaryDirectory() as wd:
        temp=Path(wd)
        exe=build(temp)
        measured=np.fromstring(subprocess.check_output([exe,"--fixture"]).decode(),sep=",")[2:].reshape(2,19)
        oldexe=old.build(temp)
        orig=np.fromstring(subprocess.check_output([oldexe,"--fixture"]).decode(),sep=",")[2:].reshape(2,12)
        fieldexe=temp/"field"
        old.archive.build(old.archive.ORIGINAL,fieldexe)
        raw=subprocess.check_output([fieldexe,"--fixture"])
        field=np.frombuffer(raw[:32*64*4*4*8],dtype=np.float64).reshape(32,4,4,4,4,4)
        expected=complex_check(field)
        first=float(np.max(abs(orig-measured[:,:12])))
        extra=float(np.max(abs(expected-measured[0,12:])))
        assert first<3e-13 and extra<3e-11,(first,extra,expected,measured[0,12:])
        row=np.asarray(old.row(F(1,64),F(1,64),F(1,16)),float)
        h0,h1,h2,w5=measured[0,15:]
        error=abs(measured[0,:12]@row+h0-h1-(15*measured[0,11]/16-w5))
        assert error<1e-13 and measured[1,13]<=measured[1,14]
        return {"files":sources(),"frozen_raw_and_arm_12_error":first,
                "independent_complex_7_raw_error":extra,"exact_raw_identity_fixture_error":error,
                "product_condition_controls":controls()}


def generate(mode,workers,path):
    design=json.loads(DESIGN.read_text())[mode]
    pre=json.loads((STAGE/"preflight.json").read_text())
    assert sources()==pre["files"]
    if path.exists():
        raise FileExistsError(path)
    if mode=="validation":
        lock=json.loads((STAGE/"frozen.json").read_text())
        assert lock==train()
    with TemporaryDirectory() as wd:
        exe=build(Path(wd))
        def chain(i):
            params=[i,*[design[k] for k in ("frames","warmup","stride","draws","outer_seed","inner_seed")]]
            result=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,params)])),delimiter=",",ndmin=2)
            assert result.shape==(design["frames"],40)
            assert (result[:,0]==i).all() and np.array_equal(result[:,1],np.arange(design["frames"]))
            return result[:,2:].reshape(design["frames"],2,19)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            data=np.stack(list(pool.map(chain,range(design["chains"]))))
    assert np.isfinite(data).all() and np.all(data[:,:,1,13]<=data[:,:,1,14]+1e-10)
    with path.open("xb") as f:
        np.savez_compressed(f,frames=data,design_sha256=digest(DESIGN),preflight_sha256=digest(STAGE/"preflight.json"))
    return {"shape":list(data.shape),"sha256":digest(path)}


def freeze_fraction(x,unit,cap):
    return max(-cap,min(cap,F(round(x*unit),unit)))


def train():
    assert digest(old.FRESH)==OLD_SHA
    pilot=STAGE/"pilot.npz"
    with np.load(old.FRESH,allow_pickle=False) as file: old_sample=file["frames"][:,:,1]
    # Taking the same old IEEE observations as rationals fixes weights across builds.
    def mean(col):
        return sum(map(F.from_float,map(float,col.ravel())))/col.size
    x=[mean(old_sample[:,:,k]) for k in range(12)]
    sv=[x[0]-x[2]-(x[4]+x[5]-x[7]-x[8])/64,x[1]-x[3]-(x[5]+x[6]-x[8]-x[9])/64]
    det=x[4]*x[6]-x[5]**2
    assert x[4]>0 and det>0
    sol=((x[6]*sv[0]-x[5]*sv[1])/det,(x[4]*sv[1]-x[5]*sv[0])/det)
    with np.load(pilot,allow_pickle=False) as file: arm=file["frames"][:,:,1]
    assert arm.shape==(16,48,19)
    response,cost=mean(arm[:,:,12]),mean(arm[:,:,13])
    assert cost>0
    return {"pilot_sha256":digest(pilot),"stage_preflight_sha256":digest(STAGE/"preflight.json"),
            "old_k2_sha256":OLD_SHA,"t":[str(freeze_fraction(z,4096,F(1))) for z in sol],
            "lambda":str(freeze_fraction(response/cost,1048576,F(1,32))),
            "pilot_R":float(response),"pilot_C":float(cost)}


def weights():
    frozen=json.loads((STAGE/"frozen.json").read_text())
    t=tuple(map(F,frozen["t"]));lam=F(frozen["lambda"])
    zeros=(F(0),)*7
    d2=old.row(F(1,64),F(1,64),F(1,16))+zeros
    temporal=projection.coefficients(t)+zeros
    field=(F(0),)*12+(lam,-lam*lam/2)+(F(0),)*5
    return {k:tuple(v) for k,v in {"total":tuple(map(sum,zip(d2,temporal,field))),
                "field_witness":field,"time_witness":temporal,"original":d2}.items()}


def report():
    path=STAGE/"validation.npz"
    with np.load(path,allow_pickle=False) as file:
        frames=file["frames"]
        assert file["preflight_sha256"].item()==digest(STAGE/"preflight.json")
    assert frames.shape==(192,96,2,19) and np.isfinite(frames).all()
    w=weights(); chains=frames.mean(axis=1)
    def stats(x):
        return {"mean":float(x.mean()),"se":float(x.std(ddof=1)/np.sqrt(len(x))),
                "cold":float(x[::2].mean()),"hot":float(x[1::2].mean())}
    c=3+6*F("2.299188")
    env=(F(1024),)*4+(F(256),)*6+(F(4096),)*2+(2*64*c*(6+F(4,64)),8*c*c/F(".2402907280"))+(F(0),)*5
    result={}
    for name,row in w.items():
        v=np.array(row,float)
        stat=stats(chains[:,1]@v)
        stat["bare"]=stats(chains[:,0]@v)
        if name!="original":
            eps=sum(abs(a)*b for a,b in zip(row,env))*(F(43,100)**27+F(43,100)**28)
            numerical=(1+sum(map(abs,row)))*F(1,10**11)
            tail=.025/2 if name=="total" else .005
            delta=student.isf(tail,191)*stat["se"]+float(eps+numerical)
            stat.update(thermal_pad=float(eps),numeric_pad=float(numerical),lower=stat["mean"]-delta)
            if name=="total": stat["upper"]=stat["mean"]+delta
        result[name]=stat
    h0,h1,h2,w5=[frames[:,:,0,k] for k in range(15,19)]
    ideal=15*frames[:,:,0,11]/16-w5
    rawbase=frames[:,:,0]@np.array(w["original"],float)
    identity=float(np.max(np.abs(rawbase+h0-h1-ideal)))
    assert identity<1e-12
    lam=F(json.loads((STAGE/"frozen.json").read_text())["lambda"])
    extras={name:stats(chains[:,1,i]) for i,name in enumerate(NAMES) if i in (10,11,12,13,14)}
    extras.update({"field_over_constant_cost":float(chains[:,1,13].mean()/chains[:,1,14].mean()),
                   "field_witness_improvement_over_flat_cost":stats(float(lam*lam/2)*(chains[:,1,14]-chains[:,1,13])),
                   "full_raw_time_half":stats(((h0-2*h1+h2)/2).mean(axis=1)),
                   "raw_two_step_half":stats(((h0-h2)/2).mean(axis=1)),
                   "ideal_raw_gap_row":stats(ideal.mean(axis=1))})
    return {"sha256":digest(path),"frozen":json.loads((STAGE/"frozen.json").read_text()),
            "rows":result,"weights":{k:list(map(str,v)) for k,v in w.items()},
            "descriptive":extras,"raw_identity_error":identity}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("fixture","pilot","train","validation","report"))
    cli.add_argument("--workers",type=int,default=8)
    cli.add_argument("--output",type=Path)
    args=cli.parse_args()
    if args.mode in ("pilot","validation"):
        result=generate(args.mode,args.workers,args.output or STAGE/(args.mode+".npz"))
    else: result={"fixture":fixture,"train":train,"report":report}[args.mode]()
    print(json.dumps(result,indent=2))
