"""Compile the labelled cut moments and test the frozen 120 whole-chain margins."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student
from controls import circular_controls, relaxed_blind

HERE=Path(__file__).resolve().parent
PAIRS=[(i,j) for i in range(3) for j in range(i,3)]
SOURCES={4:(13,-842,4096),6:(17,-659,4096)}
CRIT=np.ceil(1e6*student.ppf(1-.05/240,23))/1e6
TWO_CRIT=np.ceil(1e6*student.ppf(1-.05/60,23))/1e6


def outer(a,b):
    return a[..., :,None]*b[...,None,:]


def triangle(a):
    return np.stack([a[...,i,j] for i,j in PAIRS],axis=-1)


def complete(a):
    result=np.empty((*a.shape[:-1],3,3))
    for j,(u,v) in enumerate(PAIRS):
        result[...,u,v]=result[...,v,u]=a[...,j]
    return result


def moments(raw):
    u=raw[...,2]
    coef=u-3/5
    def three(x):
        return np.concatenate((x,(coef*x[...,0])[...,None]),axis=-1)
    base,integral=three(raw[...,3:5]),three(raw[...,5:7])
    minus=raw[...,7:13].reshape(*u.shape,3,2)
    plus=raw[...,13:19].reshape(*u.shape,3,2)
    both=(minus+plus)/2
    c=outer(integral,both[...,1])
    c[...,0]=(integral*both[...,0,0,None]+base*both[...,0,1,None])/2
    d=outer(minus[...,1],plus[...,1])
    branches=raw[...,19:27].reshape(*u.shape,4,2)
    v=np.concatenate((branches,(coef[...,None]*branches[...,0])[...,None]),axis=-1)
    h=(outer(v.sum(axis=-2),v.sum(axis=-2))-np.einsum("...bi,...bj->...ij",v,v))/12
    far=raw[...,29]
    weights=np.stack(((u+far)/2-3/5,(u-far)/2),axis=-1)
    products=np.stack((weights[...,0]**2,weights[...,0]*weights[...,1],weights[...,1]**2),axis=-1)
    return dict(U=u,U_far=far,hit=u>=3/5,time=raw[...,0].astype(np.int16),old=raw[...,1].astype(np.int8),
                C=c,C_bare=outer(base,both[...,0]),W=triangle(outer(base,base)),H=triangle(h),
                D=triangle((d+d.swapaxes(-1,-2))/2),fingerprints=raw[...,27:29].astype(np.uint32),
                C_two=outer(weights,c[...,0,:]),W_two=products*(base[...,0]**2)[...,None],
                H_two=products*h[...,0,0,None])


def assemble(box, c):
    names=[]; arrays=[]; errors=[]
    def add(name,val,pad=1.):
        names.append(name); arrays.append(val); errors.append(pad*1e-9)
    d=complete(box["D"])
    dc=np.einsum("i,...ij,j->...",c,d,c)
    response=box["C"]@c
    h,w=complete(box["H"]),complete(box["W"])
    l1=np.abs(c).sum()
    for label,flag in (("low",~box["hit"]),("high",box["hit"])):
        add(label+"_p",flag,0)
        for i,r in enumerate("MB"):
            for j in range(3):add(f"{label}_C{r}{j+1}",flag*box["C"][...,i,j])
        for k,gram in (("W",w),("H",h)):
            for i,j in [(0,0),(0,1),(1,1)]:add(label+"_"+k+"MB"[i]+"MB"[j],flag*gram[...,i,j])
        for i,j in PAIRS:add(f"{label}_D{i+1}{j+1}",flag*d[...,i,j])
    for j in range(3):add(f"Cg{j+1}",box["C"][...,2,j],1.6)
    for k,gram in (("W",w),("H",h)):
        for j,r in enumerate("MBg"):add(k+"g"+r,gram[...,2,j],2.56 if j==2 else 1.6)
    for label,flag in (("low",~box["hit"]),("high",box["hit"])):
        for i,r in enumerate("MB"):add(f"{label}_C{r}c",flag*response[...,i],l1)
        add(label+"_Dc",flag*dc,l1*l1)
    sign=np.where(box["hit"],1.,-1.)
    add("Cgc",response[...,2],1.6*l1);add("Csc",sign*response[...,0],l1)
    add("Dc",dc,l1*l1)
    for i,j in ((0,1),(1,2)):
        simple=box["C"][...,j]-box["C"][...,i]/20
        add(f"Cg{j+1}minus{i+1}",simple[...,2],1.6*1.05)
        add(f"Cs{j+1}minus{i+1}",sign*simple[...,0],1.05)
    a=np.stack(arrays,axis=-1)
    assert len(names)==len(set(names))==60
    chains=a.mean(axis=(1,2))
    return names,chains,np.array(errors)


def radius_rows(names,chains,pads,critical=CRIT):
    avg=chains.mean(axis=0); se=chains.std(axis=0,ddof=1)/np.sqrt(24)
    lo=np.nextafter(avg-critical*se-pads,-np.inf); hi=np.nextafter(avg+critical*se+pads,np.inf)
    return {n:dict(mean=m,se=s,lo=a,hi=b) for n,m,s,a,b in zip(names,avg,se,lo,hi)}


def added_rows(box,c):
    arrays={}; pads=[]
    def add(name,value,bound):
        arrays[name]=value.mean(axis=(1,2)); pads.append(bound*1e-9)
    for i,label in enumerate(("e","o")):
        bound=(1.6,1)[i]
        for j in range(3):
            add(f"C{label}{j+1}",box["C_two"][...,i,j],bound)
        add(f"C{label}c",box["C_two"][...,i,:]@c,bound*np.abs(c).sum())
    for label in ("W","H"):
        for i,pair in enumerate(("ee","eo","oo")):
            add(label+pair,box[label+"_two"][...,i],(2.56,1.6,1)[i])
    add("Dc",np.einsum("i,...ij,j->...",c,complete(box["D"]),c),np.abs(c).sum()**2)
    chains=np.stack(list(arrays.values()),axis=-1)
    assert len(arrays)==15
    rows=radius_rows(list(arrays),chains,np.array(pads),TWO_CRIT)
    tests={r:gate(rows["C"+r+"c"],rows["Dc"],rows["H"+r+r],rows["W"+r+r]) for r in ("e","o")}
    return dict(rows=rows,tests=tests,names=list(arrays),chain_means=chains.tolist(),
                covariance=(np.cov(chains,rowvar=False)/24).tolist())


def interval_sum(terms):
    return dict(mean=sum(a*r["mean"] for a,r in terms),
                lo=float(np.nextafter(sum(min(a*r["lo"],a*r["hi"]) for a,r in terms),-np.inf)),
                hi=float(np.nextafter(sum(max(a*r["lo"],a*r["hi"]) for a,r in terms),np.inf)))


def literal_magnetic(rows,two,box,c):
    # U M = g + (3/5) M. Both-wall literal costs also need the mixed e,M
    # not in the independent 15-row contract. Cauchy gives a valid upper cost.
    def total(key):
        return interval_sum([(1,rows["low_"+key]),(1,rows["high_"+key])])
    result={}
    for name,weight,rc in (("near",box["U"],rows["Cgc"]),
                           ("both",(box["U"]+box["U_far"])/2,two["Cec"])):
        source=interval_sum([(1,rc),(.6,total("CMc"))])
        data={"C_c":source}
        for key in ("W","H"):
            cost=complete(box[key])[...,0,0]
            if name=="near":
                bound=interval_sum([(1,rows[key+"gg"]),(1.2,rows[key+"gM"]),(.36,total(key+"MM"))])
            else:
                a=two[key+"ee"]["hi"];b=total(key+"MM")["hi"]
                bound=dict(lo=0.,hi=float(np.nextafter((np.sqrt(a)+.6*np.sqrt(b))**2,np.inf)))
            bound["mean"]=float(np.mean(weight**2*cost))
            data[key]=bound
        data["row_mean"]=(weight[...,None]*box["C"][...,0,:]).mean(axis=(0,1,2)).tolist()
        assert abs(np.dot(data["row_mean"],c)-source["mean"])<1e-12
        data["gate"]=gate(source,rows["Dc"],data["H"],data["W"])
        result[name]=data
    return result


def gate(c,d,h,w):
    low=max(0.,c["lo"],-c["hi"]); high=max(abs(c["lo"]),abs(c["hi"]))
    if min(d["hi"],h["hi"],w["hi"])<=0:
        raise ValueError("inconsistent with positive Gram or zero bin")
    margin=low*low-d["hi"]*h["hi"]
    margin_hi=high*high-max(0.,d["lo"])*max(0.,h["lo"])
    paid=max(0.,low-np.sqrt(d["hi"]*h["hi"]))**2/w["hi"]
    return dict(margin_lo=margin,margin_hi=margin_hi,paid_variance=paid,
                price=np.sqrt(d["hi"]*h["hi"]))


def joint(rows):
    def total(name):
        return {k:rows["low_"+name][k]+rows["high_"+name][k] for k in ("lo","hi","mean")}
    result={}
    for g,h,w in (("g",rows["Hgg"],rows["Wgg"]),("s",total("HMM"),total("WMM"))):
        z=gate(rows["C"+g+"c"],rows["Dc"],h,w)
        z["share"]=z["paid_variance"]/rows["Dc"]["hi"];result[g]=z
    split={}
    for layer in ("low","high"):
        split[layer]={r:gate(rows[layer+"_C"+r+"c"],rows[layer+"_Dc"],
                             rows[layer+"_H"+r+r],rows[layer+"_W"+r+r])
                      for r in "MB"}
    result["split"]=split
    result["split_share"]=sum(max(v["paid_variance"] for v in z.values())
                              for z in split.values())/rows["Dc"]["hi"]
    # Enumerate the real 3x3 row box in exact binary-rational arithmetic.
    bounds=[total(f"C{r}{j}") if r!="g" else rows[f"Cg{j}"] for r in "MBg" for j in (1,2,3)]
    intervals=[(Fraction.from_float(x["lo"]),Fraction.from_float(x["hi"])) for x in bounds]
    def det(x):
        a,b,c,d,e,f,g,h,i=x
        return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
    vertices=[det(x) for x in product(*intervals)]
    result["vertex_counts"]=[sum(x<0 for x in vertices),sum(x==0 for x in vertices),sum(x>0 for x in vertices)]
    result["det_range"]=[float(min(vertices)),float(max(vertices))]
    # D, W and H norm enclosures work even if the sample centers are indefinite.
    def eig_range(data):
        a,b=[complete(np.array([x[k] for x in data])) for k in ("lo","hi")]
        rad=np.linalg.norm((b-a)/2,np.inf); ev=np.linalg.eigvalsh((a+b)/2)
        return [float(ev[0]-rad),float(ev[-1]+rad)]
    de=eig_range([total(f"D{i+1}{j+1}") for i,j in PAIRS])
    gram={}
    for k in ("W","H"):
        gram[k]=eig_range([total(k+"MB"[i]+"MB"[j]) if j<2 else rows[k+"g"+"MBg"[i]]
                           for i,j in PAIRS])
    mid=np.array([(x["lo"]+x["hi"])/2 for x in bounds]).reshape(3,3)
    rad=np.array([(x["hi"]-x["lo"])/2 for x in bounds]).reshape(3,3)
    sigma=max(0.,np.linalg.svd(mid,compute_uv=False)[-1]-np.linalg.norm(rad,2))
    result["D_eigen"]=de;result["gram_eigen"]=gram
    result["full_share"]=max(0.,sigma/np.sqrt(de[1])-np.sqrt(gram["H"][1]))**2/gram["W"][1]
    return result


def build(raw,cut_output=None):
    assert raw.shape==(2,24,24,16,30) and np.isfinite(raw).all()
    blocks=moments(raw)
    ids=blocks["fingerprints"]
    assert np.all(ids==ids[:,:,:,:1]) and len(np.unique(ids[:,:,:,0].reshape(-1,2),axis=0))==1152
    if cut_output is not None:
        with cut_output.open("xb") as output:np.savez_compressed(output,**blocks)
    results={}
    for k,side in enumerate((4,6)):
        box={n:a[k] for n,a in blocks.items()}
        i,f,z=np.ogrid[:24,:24,:16]
        np.testing.assert_array_equal(box["time"],(i+f)%18+18*z)
        np.testing.assert_array_equal(box["old"],(i+2*f+z)%side)
        assert np.max(abs(box["U"]))<=1+1e-13
        c=np.array(SOURCES[side])/4096
        names,chains,pads=assemble(box,c)
        rows=radius_rows(names,chains,pads)
        two=added_rows(box,c)
        deleted=(24*chains.mean(axis=0)-chains)/23
        bare_delta=(box["C"]-box["C_bare"]).mean(axis=(1,2))
        results[str(side)]=dict(rows=rows,tests=joint(rows),two=two,
                literal=literal_magnetic(rows,two["rows"],box,c),cold=chains[::2].mean(axis=0).tolist(),
                hot=chains[1::2].mean(axis=0).tolist(),leave_one_min=deleted.min(axis=0).tolist(),
                leave_one_max=deleted.max(axis=0).tolist(),names=names,chain_means=chains.tolist(),
                covariance=(np.cov(chains,rowvar=False)/24).tolist(),
                counts=[int((~box["hit"]).sum()),int(box["hit"].sum())],
                closest_threshold=float(np.min(abs(box["U"]-3/5))),
                signed_integration_check=dict(mean=bare_delta.mean(axis=0).tolist(),
                                              se=(bare_delta.std(axis=0,ddof=1)/np.sqrt(24)).tolist()))
        results[str(side)]["relaxed_blind"]=relaxed_blind(results[str(side)],side)
    return dict(boxes=results,raw_digest=sha256(raw.tobytes()).hexdigest(),margins=120,
                nominal_failure_upper=.05,t23_upper=float(CRIT),two_margins=30,
                two_nominal_failure_upper=.05,two_t23_upper=float(TWO_CRIT),
                controls=circular_controls(),cuts=int(np.prod(raw.shape[:-1])))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cuts",type=Path);ap.add_argument("--save",type=Path)
    args=ap.parse_args()
    with np.load(HERE/"raw.npz",allow_pickle=False) as z:report=build(z["cuts"],args.cuts)
    if args.save:
        with args.save.open("x") as f:json.dump(report,f,allow_nan=False,indent=1);f.write("\n")
    print("cuts and critical value",report["cuts"],report["t23_upper"])
    for s,box in report["boxes"].items():print(s,box["counts"],box["tests"]["g"],box["tests"]["vertex_counts"])
