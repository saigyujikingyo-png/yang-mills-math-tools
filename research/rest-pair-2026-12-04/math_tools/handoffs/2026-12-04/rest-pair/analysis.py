"""Paired whole-chain analysis. Linear rows retain all lag and channel covariance."""
from hashlib import sha256
from itertools import permutations
from math import sqrt
from pathlib import Path
import json

import numpy as np
from scipy.stats import t as student

HERE=Path(__file__).resolve().parent
DAY=HERE.parents[1]/"2026-12-03"
HIST=DAY/"corner-team/seed32-evidence-chains.json"
UNIT=np.eye(21).reshape(7,3,21)
DEL=UNIT[:-2]-UNIT[2:]
nu,h,sig=DEL.transpose(1,0,2)
CM=UNIT[:,0]

def times(a,b):
    p=[x*y for x in a for y in b]
    return [min(p),max(p)]
def sub(a,b):return [a[0]-b[1],a[1]-b[0]]
def add(a,b):return [a[0]+b[0],a[1]+b[1]]
def divide(a,b):
    if b[0]<=0:raise ValueError("nonpositive pivot")
    return times(a,[1/b[1],1/b[0]])
def sq(a):
    return [0 if a[0]<=0<=a[1] else min(x*x for x in a),max(x*x for x in a)]
def det(a,b,c,d):return sub(times(a,d),times(b,c))
def projected(j,i,k):return sub(j[i+1][k+1],divide(times(j[i+1][0],j[0][k+1]),j[0][0]))

def make_rows():
    s,t=7/5,1/20
    j=np.array([[nu[0],nu[1],nu[2]],[h[0],h[1],h[2]],[h[1],h[2],h[3]]])
    tr=np.array([[1,0,0],[-17/16,1,0],[3/32,-1/8,1]])
    tc=np.array([[1,0,0],[-.03,1,0],[1/448,-1/8,1]])
    j=np.einsum("ij,jka,lk->ila",tr,j,tc)
    rows={f"p{i}{k}":j[i,k] for i in range(3) for k in range(3)}
    shift=[17/16,3/64]
    for i in range(2):
        rows[f"v{i}"]=h[i]-shift[i]*nu[0]
        for k in range(i,2):
            rows[f"k{i}{k}"]=sig[i+k]-shift[i]*h[k]-shift[k]*h[i]+shift[i]*shift[k]*nu[0]
    rows.update(w00=CM[2],w01=CM[3]-t*CM[2],w11=CM[4]-2*t*CM[3]+t*t*CM[2],
                g00=nu[0],g01=h[0]-s*nu[0],g11=sig[0]-2*s*h[0]+s*s*nu[0],
                a00=nu[1],a01=nu[2]-t*nu[1],a10=h[1]-s*nu[1],
                a11=h[2]-t*h[1]-s*(nu[2]-t*nu[1]))
    return rows

def primary(mats,side,alpha=.01):
    n=len(mats);v=mats[:,3,1];w=mats[:,5,1]
    se=lambda x:float(x.std(ddof=1)/sqrt(n))
    err=se(v-w);mu=float((v-w).mean());q=student.ppf(1-alpha,n-1)
    pad=budget(side)[[3,5],1].sum()
    return dict(C3=float(v.mean()),C5=float(w.mean()),h3=mu,se3=se(v),se5=se(w),
                cov35=float(np.cov(v,w)[0,1]/n),se=err,one_sided_lower=mu-q*err-pad,
                one_sided_upper=mu+q*err+pad,pad=float(pad),critical=float(q),alpha=alpha,
                hot_minus_cold=float((v-w)[1::2].mean()-(v-w)[::2].mean()))

def budget(side):
    p,b=(.43,8) if side==4 else (.27,6)
    return np.array([[1e-9+16*side**3*p**((288-j)//b)]*3 for j in range(7)])

def point(m):
    loss=m[:-2]-m[2:]
    u,h,s=loss.T
    j=np.array([[u[0],u[1],u[2]],[h[0],h[1],h[2]],[h[1],h[2],h[3]]])
    B=j[1:,1:]-np.outer(j[1:,0],j[0,1:])/u[0]
    k=np.array([[s[0],s[1]],[s[1],s[2]]])-np.outer(h[:2],h[:2])/u[0]
    residual=np.linalg.det(B)/B[0,0]
    return dict(B=B.tolist(),cost=k.tolist(),det=float(np.linalg.det(B)),
                critical_h3=float(h[3]-residual),margin=float(residual),
                old_blind=float(h[2]-u[2]*h[1]/u[1]),
                wave_gram=[[m[2,0],m[3,0]],[m[3,0],m[4,0]]])

def udet(mats):
    # Unbiased for the bordered determinant if distinct chains have the same mean.
    n=len(mats);a=(mats[:,:-2]-mats[:,2:]).transpose(0,2,1)
    v=np.stack([a[:,0,:3],a[:,1,:3],a[:,1,1:4]],axis=1)
    total=0.
    for p in permutations(range(3)):
        x,y,z=(v[:,i,j] for i,j in enumerate(p))
        term=(x.sum()*y.sum()*z.sum()-(x*y).sum()*z.sum()-(x*z).sum()*y.sum()
              -(y*z).sum()*x.sum()+2*(x*y*z).sum())
        sign=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
        total+=sign*term
    return total/(n*(n-1)*(n-2))

def infer(mats,side,alpha=.01):
    n=len(mats);columns=mats.reshape(n,21);rows=make_rows()
    bands={};linear={}
    for name,w in rows.items():
        obs=columns@w
        mu=float(obs.mean());se=float(obs.std(ddof=1)/sqrt(n))
        rad=4*se+abs(w)@budget(side).ravel()+1e-14
        bands[name]=[mu-rad,mu+rad]
        linear[name]=[mu,se]
    j=[[bands[f"p{i}{k}"] for k in range(3)] for i in range(3)]
    b=[[projected(j,i,k) for k in range(2)] for i in range(2)]
    detB=det(b[0][0],b[0][1],b[1][0],b[1][1])
    pivot=sub(b[1][1],divide(times(b[0][1],b[1][0]),b[0][0])) if b[0][0][0]>0 else None
    k={}
    for i,l in [(0,0),(0,1),(1,1)]:
        k[f"{i}{l}"]=sub(bands[f"k{i}{l}"],divide(times(bands[f"v{i}"],bands[f"v{l}"])
                                    if i!=l else sq(bands[f"v{i}"]),bands["g00"]))
    # Use the full signed old-plus-one pair and the actual time Gram.
    a,b0,c,d=[bands["a"+t] for t in ("00","01","10","11")]
    detA=det(a,b0,c,d)
    old_blind=divide(detA,a) if a[0]>0 else None
    def trace_price():
        # D = C' adj(G) C. Retain signs of both off-diagonals.
        g,h,k=(bands["g"+t] for t in ("00","01","11"))
        w,x,y=(bands["w"+t] for t in ("00","01","11"))
        def form(p,q,r,s):
            return sub(add(times(k,times(p,r)),times(g,times(q,s))),
                       times(h,add(times(p,s),times(q,r))))
        d00=form(a,c,a,c); d01=form(a,c,b0,d); d11=form(b0,d,b0,d)
        return sub(add(times(y,d00),times(w,d11)),times([2.,2.],times(x,d01)))
    trace=trace_price()
    lower=0 if trace[1]<=0 else sq(detA)[0]/trace[1]
    u=udet(mats)
    deletes=np.array([udet(np.delete(mats,i,axis=0)) for i in range(n)])
    jack=sqrt((n-1)/n*np.sum((deletes-deletes.mean())**2))
    return dict(n=n,signed=primary(mats,side,alpha),point=point(mats.mean(0)),linear=linear,
                intervals=bands,det_interval=detB,margin_interval=pivot,old_blind_interval=old_blind,
                complete_cost=k,old_plus_one_fraction_lower=float(lower),
                price_trace=trace,old_plus_one_det=detA,
                U_bordered_det=float(u),U_delete_se=float(jack),
                secondary_risk_upper=float(.015+len(rows)*2*student.sf(4,n-1)))

def datasets():
    assert sha256(HIST.read_bytes()).hexdigest()=="fb092c32a7e22175c2cd03d5298ee9b695f0f4de095e577ec6a08c7f11575ced"
    old=[]
    for r in json.loads(HIST.read_text())["runs"][:2]:
        a=np.array([c["conditional"] for c in r["rows"]])
        a[:,:,2]-=a[:,:,3];old.append(a[:,:,:3])
    out={"historical":np.array(old)}
    for file,n,f,columns,offsets in [("frames",16,16,93,{"raw":0,"cut1":21,"cut4":45,"pilot":69}),
                               ("joint",24,32,69,{"fresh_raw":0,"spatial":21,"primary":45}),
                               ("final",48,48,69,{"validation_raw":0,"validation_single":21,
                                                  "validation":45})]:
        ar=np.load(HERE/(file+".npz"),allow_pickle=False)["frames"]
        assert ar.shape==(2,n,f,columns)
        for mode,i in offsets.items():
            predicted=ar[:,:,:,i:i+21].reshape(2,n,f,7,3)
            if i>0:
                diff=predicted[:,:,:,3,:]-predicted[:,:,:,5,:]
                np.testing.assert_allclose(diff,ar[:,:,:,i+21:i+24],atol=2e-13,rtol=1e-13)
            out[mode]=predicted.mean(axis=2)
    return out

def report():
    data=datasets()
    results={}
    for k,mats in data.items():
        results[k]=[infer(ms,l,.005 if k=="validation" else .01)
                    if k in ("historical","pilot","primary","validation") else primary(ms,l)
                    for ms,l in zip(mats,(4,6))]
    return results
if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
