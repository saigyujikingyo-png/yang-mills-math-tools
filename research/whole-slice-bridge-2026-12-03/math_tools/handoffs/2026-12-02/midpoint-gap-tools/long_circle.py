"""Replay and analyze two score directions on the shared Wilson long-circle field."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"signed-shift-audit"
EXTRA = ["W1","W3","W5","W7",*[f"K{k}" for k in range(8)],"B12","B22"]


def generate(path,workers):
    spec=json.loads((OLD/"seam-design.json").read_text())
    old=OLD/"seam-frames.npz"
    assert hashlib.sha256(old.read_bytes()).hexdigest()==json.loads((HERE/"design.json").read_text())["existing_15_frame_columns_sha256"]
    with np.load(old,allow_pickle=False) as data:
        original=data["frames"]
    with TemporaryDirectory(prefix="ym-midpoint-coverage-") as tmp:
        exe=Path(tmp)/"two_scores"
        scalar=HERE.parents[3]/"scalar"
        original_code=(scalar/"shear_seam_signed.cpp").read_text()
        entry="\nint main(int argc,char** argv) {"
        if original_code.count(entry)!=1:
            raise ValueError("could not identify the archived observer's driver")
        # The archived observer is local to its translation unit. Import its
        # unchanged functions, read the 15 parent columns, and supply our driver.
        (Path(tmp)/"seam_observer.hpp").write_text(original_code.partition(entry)[0]+"\n")
        subprocess.run(["g++","-O3","-march=native","-std=c++17","-I",tmp,"-I",scalar,
                        HERE/"two_scores.cpp","-o",exe],check=True)
        def sample(i):
            args=[exe,str(i),*(str(spec[k]) for k in ("frames","warmup","stride","seed"))]
            table=np.loadtxt(BytesIO(subprocess.check_output(args)),delimiter=",")
            assert table.shape==(spec["frames"],2+len(EXTRA)+15)
            assert np.all(table[:,0]==i) and np.array_equal(table[:,1],np.arange(spec["frames"]))
            error=np.max(np.abs(table[:,2+len(EXTRA):]-original[i]))
            assert error<1e-11
            print("verified original columns on chain",i,flush=True)
            return table[:,2:2+len(EXTRA)],error
        with ThreadPoolExecutor(workers) as pool:
            rows=list(pool.map(sample,range(spec["chains"])))
    values,errors=zip(*rows)
    np.savez_compressed(path,extra=np.stack(values),max_raw_error=max(errors),
                        design_hash=hashlib.sha256((HERE/"design.json").read_bytes()).hexdigest())


def mul(x,y):
    values=[a*b for a in x for b in y]
    return min(values),max(values)


def sub(x,y):
    return x[0]-y[1],x[1]-y[0]


def lin(a,x,b,y):
    l,r=mul((a,a),x)
    u,v=mul((b,b),y)
    return l+u,r+v


def analyze(path):
    with np.load(path,allow_pickle=False) as data:
        assert data["design_hash"].item()==hashlib.sha256((HERE/"design.json").read_bytes()).hexdigest()
        extra,error=data["extra"],float(data["max_raw_error"])
    with np.load(OLD/"seam-frames.npz",allow_pickle=False) as data:
        base=data["frames"]
    assert extra.shape==(16,48,14) and base.shape==(16,48,15)
    x=np.concatenate((extra,base),axis=2).mean(axis=1)
    means=x.mean(axis=0)
    spread=student.isf(.05/58,15)*x.std(axis=0,ddof=1)/4
    # The weight is visible and |weight|<=3/4. The parent bounded-insertion
    # envelope 8192 applies to all added mixed terms and costs.
    pad=8192*(.43**26+.43**28)
    names=EXTRA+json.loads((OLD/"seam.json").read_text())["labels"]
    limits=dict(zip(names,zip(means-spread-pad,means+spread+pad),strict=True))
    for j in range(11):
        name=f"W{j}"
        if name in limits:
            l,u=limits[name]
            limits[name]=(max(0.,l),u)
            assert u>=max(0.,l)
    w0,w2,w4=map(limits.get,("W0","W2","W4"))
    m=lin(1,lin(1,w0,-2,w2),1,w4)
    m=(max(m[0],0.),min(m[1],w0[1]))
    assert m[0]>0
    deltaj=sub(limits["J0"],limits["J2"])
    deltak=sub(limits["K0"],limits["K2"])
    b1,b12,b22=map(limits.get,("B","B12","B22"))
    det=b1[0]*b22[0]-max(abs(i) for i in b12)**2
    output={}
    rulers=[(1.,j/4) for j in range(-32,33)]+[(0.,1.)]
    for n in (0,1):
        k=4*n+1
        moment=sub(limits[f"W{k}"],limits[f"W{k+2}"])
        coefficient=(max(0.,moment[0])/m[1],moment[1]/m[0])
        assert coefficient[0]<=coefficient[1]
        size_upper=limits[f"W{2*k}"][1]-max(0.,moment[0])**2/m[1]
        assert size_upper>0
        def response(a,b):
            raw=lin(a,limits[f"J{k}"],b,limits[f"K{k}"])
            fixed=lin(a,deltaj,b,deltak)
            return sub(raw,mul(coefficient,fixed))
        best=0.
        ranked=None
        for a,b in rulers:
            lo,hi=response(a,b)
            cost=a*a*b1[1]+b*b*b22[1]+max(2*a*b*h for h in b12)
            if cost>0:
                lower=max(lo,0.,-hi)**2/(cost*size_upper)
                if lower>best:
                    best,ranked=lower,(a,b)
        output[str(n)]={"projection_coefficient":coefficient,"norm2_upper":size_upper,
                        "J_residual":response(1.,0.),"K_residual":response(0.,1.),
                        "two_score_determinant":sub(mul(deltaj,limits[f"K{k}"]),mul(deltak,limits[f"J{k}"])),
                        "best_working_fraction_lower":best,"attaining_positive_ruler":ranked}
    return {"chains":16,"frames_per_chain":48,"columns":29,"whole_chain_joint_working_coverage":.935,
            "source_raw_max_error":error,"purity_padding":pad,"squared_norm_w":m,
            "cost_determinant_lower":det,"output":output,"vacuum_rectangle":limits}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("generate","report"))
    parser.add_argument("--data",type=Path,default=HERE/"extra-frames.npz")
    parser.add_argument("--workers",type=int,default=4)
    args=parser.parse_args()
    if args.mode=="generate":
        generate(args.data,args.workers)
    else:
        print(json.dumps(analyze(args.data),indent=2))
