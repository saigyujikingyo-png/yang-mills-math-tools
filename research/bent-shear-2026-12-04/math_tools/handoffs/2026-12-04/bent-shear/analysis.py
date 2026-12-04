"""Compile the signed cut records and the preregistered 74 whole-chain margins."""
import argparse
from fractions import Fraction as F
from itertools import product
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
TRI=[(i,j) for i in range(3) for j in range(i,3)]
LABELS="MBG"
STAR=np.array([1/256,-11/64,1.])
CRIT=float(np.ceil(student.isf(.05/148,31)*1e6)/1e6)


def outer(a,b):return a[..., :,None]*b[...,None,:]


def moments(raw):
    shape=raw.shape[:-1]
    base=raw[...,4:7]
    central=raw[...,22:46].reshape(*shape,4,2,3).mean(axis=-3)
    remote=raw[...,46:70].reshape(*shape,4,2,3).mean(axis=-3)
    avg=remote.mean(axis=-2)
    reflected=outer(remote[...,0,:],remote[...,1,:])
    w=outer(base,base)
    arms=raw[...,70:82].reshape(*shape,4,3)
    h=(outer(arms.sum(axis=-2),arms.sum(axis=-2))-np.einsum("...ai,...aj->...ij",arms,arms))/12
    original=raw[...,10:22].reshape(*shape,2,3,2).mean(axis=-3)
    start=outer(raw[...,7:10],original[...,1])
    start[...,0]=(base*original[...,0,1,None]+raw[...,7:10]*original[...,0,0,None])/2
    return dict(C=outer(central[...,1,:],avg),C_local=outer(central[...,0,:],avg),C_start=start,
                D=(reflected+reflected.swapaxes(-1,-2))/2,W=w,H=h,
                cut=raw[...,:2].astype(np.int16),fingerprints=raw[...,2:4].astype(np.uint32))


def margins(b):
    out={};pad={};scale=[1,1,2]
    def add(key,a,factor):
        out[key]=a.mean(axis=(1,2));pad[key]=factor*1e-9
    for j,name in enumerate(LABELS):
        for i in range(3):add(f"C{name}{i+1}",b["C"][...,j,i],scale[j])
    for k in ("W","H","D"):
        for i,j in TRI:
            label=f"{i+1}{j+1}" if k=="D" else LABELS[i]+LABELS[j]
            add(k+label,b[k][...,i,j],1 if k=="D" else scale[i]*scale[j])
    l1=float(np.abs(STAR).sum())
    for i,word in enumerate(LABELS):
        add("C"+word+"s",b["C"][...,i,:]@STAR,scale[i]*l1)
        add("L"+word+"s",b["C_local"][...,i,:]@STAR,scale[i]*l1)
    add("Ds",np.einsum("i,...ij,j->...",STAR,b["D"],STAR),l1*l1)
    add("CQs",(b["C"][...,0,:]+b["C"][...,2,:])@STAR,3*l1)
    for k in ("W","H"):
        val=b[k][...,0,0]+2*b[k][...,0,2]+b[k][...,2,2]
        add(k+"QQ",val,9)
    assert len(out)==37
    names=list(out);chains=np.stack(list(out.values()),axis=1)
    means=chains.mean(axis=0);se=chains.std(axis=0,ddof=1)/np.sqrt(32)
    rows={}
    for i,n in enumerate(names):
        rad=CRIT*se[i]+pad[n]
        rows[n]=dict(mean=means[i],se=se[i],lo=np.nextafter(means[i]-rad,-np.inf),
                     hi=np.nextafter(means[i]+rad,np.inf))
    return dict(rows=rows,names=names,chains=chains.tolist(),cold=chains[::2].mean(axis=0).tolist(),
                hot=chains[1::2].mean(axis=0).tolist(),covariance=(np.cov(chains,rowvar=False)/32).tolist())


def gate(c,d,h,w):
    assert d["hi"]>0 and h["hi"]>0 and w["hi"]>0
    u=max(0,c["lo"],-c["hi"]);v=max(abs(c["lo"]),abs(c["hi"]))
    price=np.sqrt(d["hi"]*h["hi"])
    return dict(lower=u*u-price**2,upper=v*v-max(0,d["lo"])*max(0,h["lo"]),
                response_price=price,relative=max(0,u-price)**2/(w["hi"]*d["hi"]))


def tests(r):
    gates={w:gate(r["C"+w+"s"],r["Ds"],r["H"+w*2],r["W"+w*2]) for w in "MBGQ"}
    singles={w:[gate(r["C"+w+str(i)],r[f"D{i}{i}"],r["H"+w*2],r["W"+w*2])
                for i in (1,2,3)] for w in LABELS}
    def u_eigen(key):
        center=np.zeros((3,3));rad=center.copy()
        for i,j in TRI:
            name=key+(f"{i+1}{j+1}" if key=="D" else LABELS[i]+LABELS[j]);x=r[name]
            center[i,j]=center[j,i]=(x["lo"]+x["hi"])/2;rad[i,j]=rad[j,i]=(x["hi"]-x["lo"])/2
        e=np.linalg.eigvalsh(center);bound=np.linalg.norm(rad,ord=np.inf)
        return [float(e[0]-bound),float(e[-1]+bound)]
    spec={k:u_eigen(k) for k in ("W","H","D")}
    bounds=[[F.from_float(r[f"C{w}{j}"][k]) for k in ("lo","hi")] for w in LABELS for j in (1,2,3)]
    det=[]
    for a,b,c,d,e,f,g,h,i in product(*bounds):det.append(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g))
    center=np.array([(float(p)+float(q))/2 for p,q in bounds]).reshape(3,3)
    err=np.array([float(q-p)/2 for p,q in bounds]).reshape(3,3)
    sig=max(0,np.linalg.svd(center,compute_uv=False)[-1]-np.linalg.norm(err,2))
    full=max(0,sig/np.sqrt(spec["D"][1])-np.sqrt(spec["H"][1]))**2/spec["W"][1]
    return dict(gates=gates,singles=singles,spectrum=spec,all_three=full,
                determinant=[float(min(det)),float(max(det))],signs=[sum(x<0 for x in det),sum(x>0 for x in det)])


def build(raw,save_cuts=None):
    assert raw.shape==(2,32,20,12,82) and np.isfinite(raw).all()
    data=moments(raw);idx=data["fingerprints"]
    assert (idx==idx[:,:,:,:1]).all() and len(np.unique(idx[:,:,:,0].reshape(-1,2),axis=0))==1280
    if save_cuts is not None:
        with save_cuts.open("xb") as f:np.savez_compressed(f,**data)
    boxes={}
    for a,side in enumerate((4,6)):
        b={k:v[a] for k,v in data.items()}
        i,j,n=np.ogrid[:32,:20,:12]
        np.testing.assert_array_equal(b["cut"][...,0],(i+j)%24+24*n)
        np.testing.assert_array_equal(b["cut"][...,1],(i+2*j+n)%side)
        stats=margins(b);stats["tests"]=tests(stats["rows"])
        diagnostics={}
        for name in ("C_start","C_local"):
            delta=(b["C"]-b[name]).mean(axis=(1,2))
            direct=b[name].mean(axis=(1,2))@STAR
            diagnostics[name]=dict(delta=delta.mean(axis=0).tolist(),
                                   delta_se=(delta.std(axis=0,ddof=1)/np.sqrt(32)).tolist(),
                                   star_mean=direct.mean(axis=0).tolist(),
                                   star_se=(direct.std(axis=0,ddof=1)/np.sqrt(32)).tolist())
        stats["diagnostics"]=diagnostics;boxes[str(side)]=stats
    return dict(boxes=boxes,t31_upper=CRIT,margins=74,cuts=15360,nominal_failure_upper=.05,
                source=[str(F(x)) for x in STAR],raw_sha256=sha256(raw.tobytes()).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--cuts",type=Path);p.add_argument("--save",type=Path)
    a=p.parse_args()
    with np.load(HERE/"raw.npz",allow_pickle=False) as data:report=build(data["cuts"],a.cuts)
    if a.save:
        with a.save.open("x") as f:json.dump(report,f,allow_nan=False,indent=1);f.write("\n")
    for k,b in report["boxes"].items():print(k,b["rows"]["CGs"],b["tests"]["gates"]["G"])
