"""One independent test of the unpropagated Dirichlet trial on the original y."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from io import BytesIO
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from .shear_cyclic_transfer import HERE, ROOT, UPSTREAM, SCHEDULE, digest, manifest, read_data

SOURCE = Path(__file__).with_suffix(".cpp")
PLAN = HERE/"trial.json"
LOCK = HERE/"trial-freeze.json"
DATA = HERE/"trial.npz"
CONF = json.loads(PLAN.read_text())["schedule"]


def inputs():
    return {**manifest(), **{str(p.relative_to(ROOT)):digest(p)
                            for p in (PLAN,SOURCE,Path(__file__),HERE/"pair.json",HERE/"pair-report.json")}}


def build(tmp,fixture=False):
    prefix,sep,_ = UPSTREAM.read_text().partition("    // A source i steps")
    assert sep and digest(UPSTREAM)=="aa6ad35f5c21d589a429f7df16794f7ec8f5d7d3bc4049b4adcefa08cc1933e9"
    (tmp/"cyclic-source.hpp").write_text(prefix+"};\n}\n")
    source = SOURCE
    if fixture:
        source = tmp/"fixture.cpp"
        source.write_text(SOURCE.read_text().split("int main(")[0]+"""
int main(){
    Series m(32);
    for(int t=0;t<32;++t) for(int a=0;a<3;++a) for(int i=0;i<3;++i)
        if(!(std::cin>>m[t][a][i])) return 1;
    std::cout<<std::setprecision(17);
    for(int o=-1;o<4;++o) for(double x:moments(m,std::max(0,o),o<0 ? 1:4)) std::cout<<x<<' ';
}
""")
    exe = tmp/("fixture" if fixture else "trial")
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-fno-tree-vectorize",
                    "-I",str(tmp),"-I",str(SOURCE.parent),str(source),"-o",str(exe)],check=True)
    return exe


def chain(exe,i,cfg=CONF,short=False):
    args=[i,1 if short else cfg["frames"]]+[cfg[k] for k in ("warmup","stride","draws","outer","inner")]
    v=np.loadtxt(BytesIO(subprocess.check_output([exe,*map(str,args)])),delimiter=",",ndmin=2)
    assert v.shape==(args[1],48) and np.all(v[:,0]==i) and np.array_equal(v[:,1],np.arange(args[1]))
    assert np.isfinite(v).all()
    return v[:,2:].reshape(args[1],2,23)


def fixture():
    with TemporaryDirectory() as folder:
        t=Path(folder)
        m=np.random.default_rng(30418).normal(size=(32,3,3))/8
        buf=" ".join(map(str,m.ravel())).encode()
        out=np.fromstring(subprocess.check_output([build(t,True)],input=buf),sep=" ").reshape(5,23)
        def reference(idx):
            def value(k):
                a=k//2
                b=k-a
                def matrix(left,right):
                    ll=m[(idx-left)%32].copy()
                    ll[:,:,2]=-m[(idx-left-2)%32,:,2]
                    rr=m[(idx+right)%32]
                    v=ll.reshape(-1,3).T@rr.reshape(-1,3)*64/ll[:,:,0].size
                    u=ll[:,:,1].mean(axis=1)@rr[:,:,1].mean(axis=1)*64/len(idx)
                    return (v+v.T)/2,u
                l,u=matrix(a,b)
                r,v=matrix(b,a)
                return (l+r)/2,(u+v)/2
            d=[value(k) for k in range(5)]
            return [z[0][i,j] for z in d[:4] for i,j in ((0,0),(0,1),(1,1))]+[
                z[0][i,2] for z in d[2:] for i in (0,1)]+[d[4][0][2,2]]+[z[1] for z in d[:4]]
        expected=np.stack([reference(np.arange(32))]+[reference(np.arange(i,32,4)) for i in range(4)])
        err=float(np.max(np.abs(out-expected)))
        old=chain(build(t),0,SCHEDULE,True)[0,:,19:23]
        err2=float(np.max(np.abs(read_data()[0,0,:,:4]-old)))
        assert err<1e-13 and err2<1e-13
    return {"inputs":inputs(),"synthetic_115_max":err,"previous_first_frame_8_max":err2}


def read():
    assert inputs()==json.loads(LOCK.read_text())["inputs"]
    with np.load(DATA,allow_pickle=False) as a:
        assert a["freeze"].item()==digest(LOCK)
        frames=a["frames"]
    assert frames.shape==(72,64,2,23)
    return frames


def simulate(mode,jobs):
    assert inputs()==json.loads(LOCK.read_text())["inputs"]
    if mode=="validation" and DATA.exists():
        raise FileExistsError(DATA)
    ids=[0,1,70,71] if mode=="replay" else list(range(72))
    with TemporaryDirectory() as folder:
        exe=build(Path(folder))
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            raw=np.stack(list(pool.map(lambda i:chain(exe,i),ids)))
    if mode=="validation":
        with DATA.open("xb") as f:
            np.savez_compressed(f,frames=raw,freeze=digest(LOCK))
    else:
        assert np.array_equal(raw.view(np.uint64),read()[ids].view(np.uint64))
    return {"ids":ids,"frames":len(ids)*64,"sha256":digest(DATA)}


def weights():
    e=np.array([[Q(i==k) for k in range(23)] for i in range(23)],object)
    def G(k):
        a,b,c=e[3*k:3*k+3]
        return [[a,b],[b,c]]
    def a(k):
        return e[12+2*(k-2):14+2*(k-2)]
    j=[Q(1,64)]*2
    d=[-5,3]
    A=e[19:]
    def cross(p,k):
        return sum(p[i]*a(k)[i] for i in range(2))
    def gram(p,q,k):
        return sum(p[i]*G(k)[i][r]*q[r] for i in range(2) for r in range(2))
    S=2*(cross(j,3)-cross(j,4))-gram(j,j,2)+gram(j,j,3)-e[18]/16
    cost=gram(d,d,0)-gram(d,d,1)-9*(A[0]-A[1])
    resp=cross(d,2)-cross(d,3)-gram(d,j,1)+gram(d,j,2)+3*(A[1]-A[2])/64
    trial=resp/5000-cost/10**8
    angular=(A[2]-A[3])/4096
    return {"full":S+trial+angular,"cost":cost,"trial":trial,"angular":angular,"S":S,"response":resp}


def report():
    frames=read()
    data=frames.mean(axis=1)
    risk={"full":.015,"cost":.010,"trial":.006,"angular":.004}
    bounds=[256]*12+[1024]*6+[4096]+[256]*4
    rows={}
    for name,w in weights().items():
        x=data@np.array(w,float)
        v=x[:,1]
        se=float(v.std(ddof=1)/np.sqrt(len(v)))
        r=dict(mean=float(v.mean()),se=se,cold=float(v[::2].mean()),hot=float(v[1::2].mean()),
               raw=float(x[:,0].mean()),raw_se=float(x[:,0].std(ddof=1)/np.sqrt(len(v))),
               weights=list(map(str,w)))
        if name in risk:
            eps=float(sum(abs(z)*((Q(".43")**27+Q(".43")**28)*n+Q(1,10**10))
                          for n,z in zip(bounds,w)))
            margin=student.isf(risk[name]/2,71)*se+eps
            r.update(lower=float(v.mean()-margin),upper=float(v.mean()+margin),pad=eps)
        rows[name]=r
    return {"sha256":digest(DATA),"rows":rows}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=["fixture","validation","replay","replay-all","report"])
    cli.add_argument("--jobs",type=int,default=6)
    args=cli.parse_args()
    result=fixture() if args.mode=="fixture" else report() if args.mode=="report" else simulate(args.mode,args.jobs)
    print(json.dumps(result,indent=2))
