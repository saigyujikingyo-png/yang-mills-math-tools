"""Re-evaluate the new spatial costs and the complex two-time certificates."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from replay import HERE, PAIRED, verify, verify_integrals

Q=F(1,20)
S=F(17,16)
PAD=F(1,10**9)
K=4
UNIT=10**22

def root(v):
    if v<0: raise ValueError("negative squared quantity")
    k=isqrt(v.numerator*UNIT**2//v.denominator)
    return F(k,UNIT),F(k+1,UNIT)

def chain_means(data):
    return np.array([[sum(map(F.from_float,col),F())/len(chain) for col in chain.T]
                     for chain in data],dtype=object)

def multiply(a,b):
    values=[x*y for x in a for y in b]
    return min(values),max(values)

def squash(x):
    if isinstance(x,F): return float(x)
    if isinstance(x,dict): return {k:squash(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [squash(v) for v in x]
    return x

class Summary:
    def __init__(self):
        self.rows={}

    def band(self,key,values,scale=(F(1),F(1)),pad=PAD):
        if key in self.rows: raise ValueError(f"duplicate scalar {key}")
        n=len(values)
        mean=sum(values,F())/n
        se=root(sum(((v-mean)**2 for v in values),F())/(n*(n-1)))[1]
        ends=multiply((mean-K*se-pad,mean+K*se+pad),scale)
        self.rows[key]=dict(n=n,mean=mean*scale[0],se_upper=se*scale[1],endpoints=ends)
        return ends

def ab(b):
    return max(-b[0],b[1])

def smallest_abs(b):
    return max(F(),b[0],-b[1])

def angle(c2_over_d,wij,h):
    a=min(F(1),root(max(F(),c2_over_d)/wij[1])[0])
    b=min(F(1),root(max(F(),h)/wij[0])[1])
    return max(F(),a*root(1-b*b)[0]-b*root(1-a*a)[1])**2

def overlap(a,b):
    c=max(a[0],b[0]),min(a[1],b[1])
    if c[0]>c[1]: raise ValueError("independent cohorts disagree about a shared marginal")
    return c

def source(s,side,x,prefix,alphas):
    root_l=root(F(side)); scale=(1/root_l[1],1/root_l[0])
    def row(name,y,lp=1,plane=False):
        return s.band(prefix+name,y,scale if plane else (F(1),F(1)),lp*PAD)
    m=x[:,:,0]; b=x[:,:,1]-S*m
    out=dict(m1=row("gM_m1",m[:,1],plane=True),m2=row("gM_m2",m[:,2],plane=True),
             mn=row("gM_n",m[:,2]-Q*m[:,1],1+Q,True),
             d11=row("D11",m[:,2]),d12=row("D12",m[:,3]),d22=row("D22",m[:,4]),
             d1n=row("D1n",m[:,3]-Q*m[:,2],1+Q),
             dnn=row("Dnn",m[:,4]-2*Q*m[:,3]+Q**2*m[:,2],(1+Q)**2))
    for label,v in alphas.items():
        out[label+"D"]=row(label+"_D",m[:,4]-2*v*m[:,3]+v**2*m[:,2],(1+v)**2)
        out[label+"C"]=row(label+"_gB",b[:,2]-v*b[:,1],(1+S)*(1+v),True)
    return out

def inspect(side,narrow,inner,old32,old48,cost):
    n=Summary(); a=chain_means(narrow); p=chain_means(inner); co=chain_means(cost[:,:,:19])
    w=n.band("new_M_W",a[:,0])
    wb=n.band("new_B_W",a[:,3])
    hb=n.band("new_B_mirror",a[:,9])
    wp=n.band("new_P_single_W",p[:,0])
    hp=n.band("new_P_single_mirror_66",p[:,3])
    for ind,key in ((1,"new_P_single_mirror_raw"),(2,"new_P_single_mirror_6bare"),
                    (4,"new_P_sixedge_mean_sq"),(5,"new_P_lag1"),(6,"new_P_lag2"),
                    (8,"new_P_time1_6bare"),(12,"new_P_time2_64")):
        n.band(key,p[:,ind])
    hcost=min(n.band("M_deep",co[:,16])[1],n.band("M_shallow",co[:,9])[1],
              n.band("M_mirror",a[:,6])[1])
    alphas=dict(mirror=F(53988 if side==4 else 47070,10**6),
                svd=F(244 if side==4 else 232,4096))
    from32=source(n,side,chain_means(old32[:,:,45:66]).reshape(-1,7,3),"src32_",alphas)
    from48=source(n,side,chain_means(old48[:,:,45:66]).reshape(-1,7,3),"src48_",alphas)
    t={k:overlap(from32[k],from48[k]) for k in from32}
    m1,m2=t["m1"][0],t["m2"][0]
    d11,d22,d12=t["d11"][1],t["d22"][1],t["d12"][1]
    halfplane=min(m1*m1/d11,m2*m2/d22,m1*m2/d12)
    allpos=angle(halfplane,w,hcost)
    first=angle(m1**2/d11,w,hcost);second=angle(m2**2/d22,w,hcost)
    a1=m1; b1=ab(t["mn"]); d1n=ab(t["d1n"]); dnn=t["dnn"][1]
    def on_cone(r):
        numerator=max(F(),a1*r-b1)**2
        denominator=d11*r*r+2*d1n*r+dnn
        return angle(numerator/denominator,w,hcost)
    examples={str(r):on_cone(r) for r in (F(3,100),F(4,100),F(1,20),F(3,40),F(1,10))}
    delta=F(1,100000)
    lo,hi=0,10000
    while lo+1<hi:
        j=(lo+hi)//2
        if on_cone(j*delta)>0:hi=j
        else:lo=j
    weak={}
    for label,al in alphas.items():
        d=t[label+"D"];c=t[label+"C"]
        cp=n.band("new_P_weak_64_"+label,p[:,12]-al*p[:,8],pad=(1+al)*PAD)
        def trial(c,w,h):
            c2=smallest_abs(c)**2
            return dict(C=c,W=w,H=h,D_upper=d[1],cost_pass_threshold=c2/d[1],
                        D_pass_threshold=c2/h[1] if h[1]>0 else None,
                        signed_lower=c2-d[1]*h[1],share_lower=angle(c2/d[1],w,h[1]))
        weak[label]=dict(alpha=al,slab_B=trial(c,wb,hb),transverse_P=trial(cp,wp,hp))
    return squash(dict(rows=n.rows,intersection_source=t,halfplane_share_lower=allpos,
                first_share_lower=first,second_share_lower=second,cone_radius_grid_upper=hi*delta,
                cones=examples,selected_cost_upper=hcost,weak=weak,
                risk_32count=sum(v["n"]==32 for v in n.rows.values()),
                risk_48count=sum(v["n"]==48 for v in n.rows.values())))

def make():
    paths=[HERE/"frames.npz",HERE/"integrated.npz",PAIRED/"source.npz",
           HERE.parent/"rest-pair/final.npz",PAIRED/"cost.npz"]
    vals=[]
    for p in paths:
        with np.load(p,allow_pickle=False) as d: vals.append(d["frames"])
    checks=[verify(vals[0]),verify_integrals(vals[1])]
    np.testing.assert_array_equal(vals[2][...,-2:],vals[4][...,-2:])
    boxes={str(l):inspect(l,*(v[i] for v in vals)) for i,l in enumerate((4,6))}
    k32=sum(b["risk_32count"] for b in boxes.values());k48=sum(b["risk_48count"] for b in boxes.values())
    return dict(boxes=boxes,checks=checks,chain_risk_union=float(2*k32*student.sf(K,31)+2*k48*student.sf(K,47)),
                input_sha256={str(p.relative_to(HERE.parent)):sha256(p.read_bytes()).hexdigest() for p in paths})

if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__);arg.add_argument("--record",action="store_true")
    expected=HERE/"report.json"; results=make()
    if arg.parse_args().record:
        expected.write_text(json.dumps(results,indent=2,ensure_ascii=False)+"\n")
    elif results!=json.loads(expected.read_text()):
        raise ValueError("archived statistics or source hash mismatch")
    for side,b in results["boxes"].items():
        print(side,b["halfplane_share_lower"],b["cone_radius_grid_upper"],
              {k:[v["slab_B"]["share_lower"],v["transverse_P"]["share_lower"]] for k,v in b["weak"].items()})
    print("two-box nominal union risk",results["chain_risk_union"])
