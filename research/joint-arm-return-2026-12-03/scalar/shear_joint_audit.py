"""Independent reconstruction from exact IEEE values, plus optional cold seed checks."""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
from io import BytesIO
import json
from math import sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import stdtrit


STAGE=Path(__file__).resolve().parents[1]/"math_tools/handoffs/2026-12-03/joint-field"
BETA=Q("2.299188")
THERMAL=Q(43,100)


def load(name):
    return json.loads((STAGE/name).read_text())


def read(path,report):
    assert sha256(path.read_bytes()).hexdigest()==report["sha256"]
    with np.load(path,allow_pickle=False) as a:return a["frames"]


def moments(observations):
    return [[sum(map(Q.from_float,map(float,x)))/len(x) for x in row.T] for row in observations]


def ci(x,tail,thermal,absolute):
    n=len(x);v=sum(x)/n
    se2=sum((a-v)**2 for a in x)/(n*(n-1))
    radius=stdtrit(n-1,1-tail)*sqrt(se2)+float(thermal+(1+absolute)/10**11)
    return {"mean":float(v),"se":sqrt(se2),"lower":float(v)-radius,"upper":float(v)+radius}


def equal(actual,expected,*labels):
    for key in labels:
        assert abs(actual[key]-expected[key])<=1e-14*max(1.,abs(expected[key])),(key,actual,expected)


def micro():
    report=load("analysis.json");inputs=load("frozen.json")
    raw=read(STAGE/"validation.npz",report)
    assert raw.shape==(192,96,2,19)
    t,u=map(Q,inputs["t"]);l=Q(inputs["lambda"])
    def reconstruct(x):
        b=(x[0]+x[1]-x[2]-x[3])/64
        a=(x[4]+2*x[5]+x[6]-x[7]-2*x[8]-x[9])/4096
        d2=2*b-a-x[11]/16
        v0=x[0]-x[2]-(x[4]-x[7]+x[5]-x[8])/64
        v1=x[1]-x[3]-(x[5]-x[8]+x[6]-x[9])/64
        time=t*v0+u*v1-(t*t*x[4]+2*t*u*x[5]+u*u*x[6])/2
        field=l*x[12]-l*l*x[13]/2
        return [d2+time+field,time,field,d2]
    eye=[[Q(int(i==j)) for i in range(19)] for j in range(19)]
    weights=list(zip(*(reconstruct(x) for x in eye)))
    vals=list(zip(*(reconstruct(x) for x in moments(raw[:,:,1]))))
    s=3+6*BETA
    env=[Q(1024)]*4+[Q(256)]*6+[Q(4096)]*2+[128*s*Q(97,16),8*s*s/Q("0.2402907280")]+[Q(0)]*5
    answers={}
    for i,key in enumerate(("total","time_witness","field_witness","original")):
        w=weights[i]
        assert list(w)==list(map(Q,report["weights"][key]))
        if key=="original":continue
        systematic=sum(abs(a)*b for a,b in zip(w,env))*(THERMAL**27+THERMAL**28)
        stat=ci(vals[i],.0125 if not i else .005,systematic,sum(map(abs,w)))
        if i:del stat["upper"]
        equal(stat,report["rows"][key],*stat)
        answers[key]=stat
    x=raw[:,:,0]
    direct=(x[:,:,0]+x[:,:,1]-x[:,:,2]-x[:,:,3])/32
    direct-=(x[:,:,4]+2*x[:,:,5]+x[:,:,6]-x[:,:,7]-2*x[:,:,8]-x[:,:,9])/4096
    direct-=x[:,:,11]/16
    assert np.max(abs(direct+x[:,:,15]-x[:,:,16]-15*x[:,:,11]/16+x[:,:,18]))<1e-12
    return answers


def physical():
    report=load("bridge-analysis.json");train=load("bridge-frozen.json")
    data=read(STAGE/"bridge-validation.npz",report)
    assert data.shape==(2,48,64,2,16)
    results={}
    for side,box in zip((4,6),data):
        name=str(side);q=report["boxes"][name]
        v=list(map(Q,train["boxes"][name]["weights"]))
        temporal=[v[3*abs(i):3*abs(i)+3] for i in range(-3,4)]
        weights=[2*x for x in v[:3]]
        # Independent convolution, evaluated only at 0 and 1.
        for lag in (0,1):
            for i,j in ((0,0),(0,1),(0,2),(1,1),(1,2),(2,2)):
                total=Q(0)
                for a,b in zip(temporal,temporal[lag:]):
                    total+=a[i]*b[j]+(a[j]*b[i] if i!=j else 0)
                weights.append(-(1+lag)*total)
        weights.append(Q(0))
        assert weights==list(map(Q,q["coefficients"]))
        amp=Q(97,16);c=6*BETA
        sizes=(12+4*c,40+8*c,140+20*c)
        bounds=[amp*x for x in sizes]+[sizes[i]*sizes[j] for i in range(3) for j in range(i,3)]*2+[amp**2]
        tail=side**3*(THERMAL**33+THERMAL**36)
        systematic=tail*sum(abs(a)*b for a,b in zip(weights,bounds))
        columns=moments(box[:,:,1])
        row=ci([sum(a*b for a,b in zip(weights,c)) for c in columns],.0125,systematic,sum(map(abs,weights)))
        norm=ci([c[15] for c in columns],.01,tail*amp**2,Q(1))
        equal(row,q["witness"],"mean","se")
        equal(row,dict(zip(("lower","upper"),q["interval"])),"lower","upper")
        equal(norm,{"upper":q["norm_upper"]},"upper")
        results[name]={"signed_witness":row,"same_wave_norm_upper":norm["upper"]}
    return results


def regenerate(target):
    """Cold checks only; every seed is an existing member of the frozen cohorts."""
    from . import shear_joint_field as joint, shear_r1_bridge as physical
    if target.exists():raise FileExistsError(target)
    new={}
    for side in (0,4,6):
        plan=load("design.json" if side==0 else "bridge-design.json")["validation"]
        with TemporaryDirectory() as folder:
            if side:exe=physical.build(Path(folder),side)
            else:exe=joint.build(Path(folder))
            for i in (0,plan["chains"]-1):
                params=[i,*[plan[k] for k in ("frames","warmup","stride","draws","outer_seed","inner_seed")]]
                table=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,params)])),delimiter=",")
                assert (table[:,0]==i).all() and np.array_equal(table[:,1],np.arange(len(table)))
                new[f"side_{side}_id_{i}"]=table[:,2:].reshape(plan["frames"],2,-1)
    with target.open("xb") as out:np.savez_compressed(out,**new)


def replay(path):
    result={}
    with np.load(path,allow_pickle=False) as cold:
        with np.load(STAGE/"validation.npz",allow_pickle=False) as a:microdata=a["frames"]
        with np.load(STAGE/"bridge-validation.npz",allow_pickle=False) as a:physicaldata=a["frames"]
        for side,data in ((0,microdata),(4,physicaldata[0]),(6,physicaldata[1])):
            for chain in (0,len(data)-1):
                name=f"side_{side}_id_{chain}"
                assert np.array_equal(data[chain].view(np.uint64),cold[name].view(np.uint64))
                result[name]=sha256(cold[name].tobytes()).hexdigest()
    return result


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("micro","physical","rebuild","replay"))
    cli.add_argument("--file",type=Path)
    args=cli.parse_args()
    if args.mode in ("rebuild","replay"):
        if args.file is None:cli.error("--file is required for a seed check")
        if args.mode=="rebuild":regenerate(args.file)
        else:print(json.dumps(replay(args.file),indent=2))
    else:print(json.dumps(micro() if args.mode=="micro" else physical(),indent=2))
