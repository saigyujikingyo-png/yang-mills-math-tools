"""Complete physical bridge, nonlinear single-link scores, and the actual propagated r1."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import t as student

from . import shear_joint_field as joint

STAGE=joint.STAGE
DESIGN=STAGE/"bridge-design.json"
CPP=Path(__file__).with_suffix(".cpp")
TRI=[(i,j) for i in range(3) for j in range(i,3)]


def build(folder,side):
    src=joint.old.archive.CPP
    assert joint.digest(src)==joint.old.PARENT_HASH and side in (4,6)
    head=src.read_text().split("\nint main(")[0]
    decl="constexpr int side=4, volume=64, width=4;"
    assert head.count(decl)==1
    (folder/"physical-transfer.hpp").write_text(head.replace(decl,"constexpr int side=YM_PHYSICAL_SIDE, volume=side*side*side, width=4;"))
    exe=folder/"bridge"
    subprocess.run(["g++","-std=c++17","-O3","-march=native","-ffp-contract=off","-fno-tree-vectorize",
                    "-DYM_PHYSICAL_SIDE="+str(side),"-I",str(folder),"-I",str(CPP.parent),str(CPP),"-o",str(exe)],check=True)
    return exe


def complex_raw(q):
    """Differentiate along all three SU(2) group generators, without the reduced Laplacian."""
    nt,L=q.shape[:2];root=L**1.5
    a,b,c,d=np.moveaxis(q,-1,0)
    u=np.empty(a.shape+(2,2),complex)
    u[...,0,0],u[...,0,1],u[...,1,0],u[...,1,1]=a+1j*b,c+1j*d,-c+1j*d,a-1j*b
    def at(x,mu,step=1):return np.roll(x,-step,axis=(0,3,2,1)[mu])
    def adj(x):return x.conj().swapaxes(-1,-2)
    def inner(a,b):return (a.conj()*b).sum(axis=(-1,-2)).real/2
    def pars(mu,nu):
        a,b=u[...,mu,:,:],u[...,nu,:,:]
        return b@at(a,nu)@adj(at(b,mu)),adj(at(b,nu,-1))@at(a,nu,-1)@at(at(b,nu,-1),mu)
    def loops(i,j):
        a,b=u[...,i,:,:],u[...,j,:,:];l,r=a@at(b,i),b@at(a,j)
        return inner(l,r).mean(axis=(1,2,3)),inner(l@at(at(b,i),j),b@at(b,j)@at(at(a,j),j)).mean(axis=(1,2,3))
    gen=np.asarray([[[1j,0],[0,-1j]],[[0,1],[-1,0]],[[0,1j],[1j,0]]])
    orientations=[]
    for i,j,k in ((1,2,3),(2,3,1),(3,1,2)):
        l1,l2=loops(i,k);s1,s2=loops(j,k);mag=l1-s1;word=(mag+l2-s2)/64
        el=loops(0,i)[0]-loops(0,j)[0]
        F=el-at(el,0)+(mag-at(mag,0,2))/2
        r=root*(at(F,0,8)-at(word,0,4));l=root*(-at(F,0,-10)-at(word,0,-4))
        pi,mi=pars(k,i);pj,mj=pars(k,j);hp,hm=pars(k,0)
        w,hs=pi+mi-pj-mj,pi+mi+pj+mj
        link=u[...,k,:,:];b=hs/4;p=inner(link,w);z=inner(link,b)
        scor=np.empty((nt,3,3))
        for h,(A,D,DD) in enumerate(((np.ones_like(z),0,0),(z,1,0),(2*z*z-1,4*z,4))):
            lap=np.zeros_like(z); force=[np.zeros_like(z) for _ in range(3)]
            for X in gen:
                du=X@link;dp=inner(du,w);dz=inner(du,b)
                lap+=p*A-2*dp*D*dz-p*(DD*dz**2-D*z)
                grad=dp*A+p*D*dz
                for v,stap in zip(force,(hs,hm,hp)):v-=2.299188*grad*inner(du,stap)
            for j_,v in enumerate((lap+force[0],force[1],force[2])):
                scor[:,j_,h]=v.sum(axis=(1,2,3))/root
        S=scor.sum(axis=1)
        rhs=(r[:,None]*(scor[:,0]+2*scor[:,1])+l[:,None]*(scor[:,0]+2*scor[:,2])).mean(axis=0)/2
        gram=[((S[:,i]*at(S[:,j],0,lag)+S[:,j]*at(S[:,i],0,lag))/2).mean() for lag in (0,1) for i,j in TRI]
        orientations.append([*rhs,*gram,(r*l).mean()])
    return np.mean(orientations,axis=0)


def exact_controls():
    # Binary Markov path. A conditional score at any interior time has zero
    # mean given both outside endpoints. Costs vanish beyond separation one.
    cases=0
    for p in (Q(1,3),Q(3,4)):
        end={};data=[]
        r1=p**8*(1-p**2)/2-p**4/64
        for x in product((-1,1),repeat=9):
            prob=Q(1,2)
            for a,b in zip(x,x[1:]):prob*=(1+p*a*b)/2
            score=[x[k]-(x[k-1]+x[k+1])*p/(1+p*p*x[k-1]*x[k+1]) for k in range(1,8)]
            y=x[4]*r1;key=x[0],x[-1]
            den,num=end.get(key,(0,0));end[key]=(den+prob,num+prob*y)
            data.append((prob,y,score,key))
        V=sum(prob*(y-end[k][1]/end[k][0])**2 for prob,y,s,k in data)
        assert V>0
        for t in range(7):
            if t!=3:assert sum(prob*y*s[t] for prob,y,s,k in data)==0
            for u in range(t+2,7):assert sum(prob*s[t]*s[u] for prob,y,s,k in data)==0
        for a,b in ((Q(0),Q(1)),(Q(1,6),Q(1,13)),(r1/2,r1/8)):
            row=sum(prob*(2*y*P-P*P) for prob,y,s,key in data for P in [a*s[3]+b*(s[2]+s[4])])
            assert V>=row;cases+=1
    # Haar S³ with p=u1, z=u2. The quadratic alone sees the entire centered u1*u2.
    assert Q(1,3)**2/Q(8,3)==Q(1,24)
    return {"binary_complete_bridge":cases,"haar_quadratic_full_variance":"1/24"}


def sources():
    return {str(p.relative_to(joint.ROOT)):joint.digest(p) for p in (CPP,Path(__file__),DESIGN,joint.old.archive.CPP,
            CPP.with_name("mixed_paired_free_arc_boundary.cpp"),joint.ROOT/"slabs/heatbath.cpp",Path(joint.__file__))}


def fixture():
    checks={}
    for side in (4,6):
        with TemporaryDirectory() as wd:
            exe=build(Path(wd),side)
            raw=subprocess.check_output([exe,"--fixture","field"])
            field=np.frombuffer(raw,np.float64).reshape(24,side,side,side,4,4)
            native=np.fromstring(subprocess.check_output([exe,"--fixture"]).decode(),sep=",")[2:].reshape(2,16)
            reference=complex_raw(field)
            error=float(np.max(np.abs(native[0]-reference)))
            assert error<3e-10,(side,error)
            checks[str(side)]=error
    return {"inputs":sources(),"complex_generators_max_error":checks,"controls":exact_controls()}


def generate(mode,workers):
    spec=json.loads(DESIGN.read_text())[mode]
    pre=json.loads((STAGE/"bridge-preflight.json").read_text())
    assert pre["inputs"]==sources()
    path=STAGE/("bridge-"+mode+".npz")
    if path.exists():raise FileExistsError(path)
    if mode=="validation":assert json.loads((STAGE/"bridge-frozen.json").read_text())==train()
    with TemporaryDirectory() as wd:
        exes={}
        for side in (4,6):
            d=Path(wd)/str(side);d.mkdir();exes[side]=build(d,side)
        def chain(key):
            side,i=key
            params=[i,*[spec[k] for k in ("frames","warmup","stride","draws","outer_seed","inner_seed")]]
            x=np.loadtxt(BytesIO(subprocess.check_output([exes[side],*map(str,params)])),delimiter=",",ndmin=2)
            assert x.shape==(spec["frames"],34) and (x[:,0]==i).all() and np.array_equal(x[:,1],np.arange(len(x)))
            return x[:,2:].reshape(len(x),2,16)
        keys=[(s,i) for i in range(spec["chains"]) for s in (4,6)]
        with ThreadPoolExecutor(max_workers=workers) as pool: rows=list(pool.map(chain,keys))
    frames=np.stack((rows[::2],rows[1::2]))
    assert np.isfinite(frames).all() and np.array_equal(frames[:,:,:,0,3:15],frames[:,:,:,1,3:15])
    with path.open("xb") as f:np.savez_compressed(f,frames=frames,preflight=joint.digest(STAGE/"bridge-preflight.json"))
    return {"shape":list(frames.shape),"sha256":joint.digest(path)}


def covariance(row):
    mats=[]
    for lag in (0,1):
        g=np.zeros((3,3))
        for x,(i,j) in zip(row[3+6*lag:9+6*lag],TRI):g[i,j]=g[j,i]=x
        mats.append(g)
    K=np.zeros((12,12))
    for s in range(-3,4):
        for t in range(max(-3,s-1),min(3,s+1)+1):
            i=abs(s)*3;j=abs(t)*3;K[i:i+3,j:j+3]+=mats[abs(s-t)]
    return K


def train():
    path=STAGE/"bridge-pilot.npz"
    with np.load(path,allow_pickle=False) as f:data=f["frames"]
    out={}
    for side,box in zip((4,6),data):
        x=box[:,:,1].mean(axis=(0,1));K=covariance(x)
        ridge=max(0.,-np.linalg.eigvalsh(K)[0])+np.trace(K)/(12*16)
        assert ridge>0
        rhs=np.r_[x[:3],np.zeros(9)]
        t=np.linalg.solve(K+ridge*np.eye(12),rhs)/2
        out[str(side)]={"weights":[str(joint.freeze_fraction(float(y),1048576,Q(1,32))) for y in t],
                        "ridge":float(ridge),"training_response":x[:3].tolist()}
    return {"pilot_sha256":joint.digest(path),"preflight_sha256":joint.digest(STAGE/"bridge-preflight.json"),"boxes":out}


def coefficients(t):
    out=list(2*v for v in t[:3])+[Q(0)]*13
    for s in range(-3,4):
        for t_ in range(max(-3,s-1),min(3,s+1)+1):
            lag=abs(s-t_)
            for idx,(i,j) in enumerate(TRI):
                d=t[3*abs(s)+i]*t[3*abs(t_)+j]
                if i!=j:d+=t[3*abs(s)+j]*t[3*abs(t_)+i]
                out[3+lag*6+idx]-=d
    return out


def report():
    path=STAGE/"bridge-validation.npz"
    with np.load(path,allow_pickle=False) as file:data=file["frames"]
    assert data.shape==(2,48,64,2,16)
    frozen=json.loads((STAGE/"bridge-frozen.json").read_text())
    results={};beta=Q("2.299188");amp=6+Q(4,64)
    h=[12+28*a+4*b+6*beta*(4+4*a) for a,b in ((0,0),(1,0),(4,4))]
    for side,samples in zip((4,6),data):
        n=samples.mean(axis=1);t=list(map(Q,frozen["boxes"][str(side)]["weights"]))
        w=coefficients(t);v=np.array(w,float)
        unit=side**3
        env=[unit*amp*y for y in h]+[unit*h[i]*h[j] for _ in (0,1) for i,j in TRI]+[unit*amp*amp]
        thermal=Q(43,100)**33+Q(43,100)**36
        def stat(a):return {"mean":float(a.mean()),"se":float(a.std(ddof=1)/np.sqrt(len(a))),
                            "cold":float(a[::2].mean()),"hot":float(a[1::2].mean())}
        row=stat(n[:,1]@v); norm=stat(n[:,1,15])
        eps=float(sum(abs(a)*b for a,b in zip(w,env))*thermal+(1+sum(map(abs,w)))*Q(1,10**11))
        half=student.isf(.025/2,47)*row["se"]+eps
        normpad=float(env[-1]*thermal+Q(2,10**11))
        normhi=norm["mean"]+student.isf(.01,47)*norm["se"]+normpad
        ratio=max(0.,row["mean"]-half)/normhi if normhi>0 else None
        u=np.array(t,float);centered=np.einsum("...i,i->...",n[:,1,:3],2*u[:3])
        cost=stat(centered-n[:,1]@v)
        exact_identity=max(abs(((u@covariance(x)@u)-((2*u[:3]@x[:3])-x@v))) for x in n[:,1])
        assert exact_identity<1e-13
        results[str(side)]={"witness":row,"same_frame_raw":stat(n[:,0]@v),"signed_cost":cost,
                            "response_twice":stat(centered),"row_pad":eps,"interval":[row["mean"]-half,row["mean"]+half],
                            "norm":norm,"norm_upper":normhi,"norm_pad":normpad,
                            "bridge_relative_lower":ratio,
                            "covariance_contraction_error":float(exact_identity),"coefficients":list(map(str,w))}
    return {"sha256":joint.digest(path),"frozen":frozen,"boxes":results}


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("fixture","pilot","train","validation","report"))
    cli.add_argument("--workers",type=int,default=6)
    args=cli.parse_args()
    ans=generate(args.mode,args.workers) if args.mode in ("pilot","validation") else {"fixture":fixture,"train":train,"report":report}[args.mode]()
    print(json.dumps(ans,indent=2))
