"""Three-slice whole-box rows on one shear. The two-end bridge uses separate conditional copies."""
from pathlib import Path
import numpy as np
from scipy.stats import t as student

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
FINAL = ROOT / "math_tools/handoffs/2026-12-04/rest-pair/final.npz"
COEF = 23/16

def read_frames():
    with np.load(FINAL, allow_pickle=False) as archive:
        data = archive["frames"]
    assert data.shape == (2,48,48,69)
    return data[...,45:66].reshape(2,48,48,7,3)

def coefficients(alternate=False):
    """Coefficient per raw MM, MR', R'R' lag. Keep all cross terms on one frame."""
    axes = np.eye(21).reshape(21,7,3)
    magnet, band = (1,0), (-COEF,1)
    tests = [(0,magnet), (0,band), (1,band if alternate else magnet)]
    sources = [(j,magnet) for j in (1,2,3)]
    def pairing(lag,u,v):
        return axes[:,lag] @ [u[0]*v[0], u[0]*v[1]+u[1]*v[0], u[1]*v[1]]
    def grid(left,right,loss):
        result=np.empty((3,3,21))
        for i,(s,u) in enumerate(left):
            for j,(r,v) in enumerate(right):
                val=pairing(s+r,u,v)
                result[i,j]=val-pairing(s+r+2,u,v) if loss else val
        return result
    return grid(tests,sources,True),grid(tests,tests,True),grid(sources,sources,False)

def matrices(means,coef):
    return tuple(np.einsum("...k,ijk->...ij",means,part) for part in coef)

def change(coef,left,right):
    return np.einsum("ia,abk,bj->ijk",left,coef,right)

def thermal_tail(box,k):
    from fractions import Fraction as F
    ell,r,z = (8,F(42,100),F(898,1000)) if box==4 else (6,F(256,1000),F(797,1000))
    if k<ell:
        raise ValueError("shorter trace has no supplied bound")
    return r**(k//ell)*z**(k%ell)

def interval(chains,coef,price,critical):
    sample=matrices(chains,[coef])[0]
    mid=sample.mean(axis=0)
    radius=critical*sample.std(axis=0,ddof=1)/np.sqrt(len(chains))+price*np.abs(coef).sum(axis=-1)
    return mid,radius

def blind_and_schur(raw,box,alternate):
    chain=raw.mean(axis=1).reshape(48,21)
    # Retrospective even/odd starts balance in both halves; coefficients only use the first 24 chains.
    coef=coefficients(alternate)
    raw_train=chain[:24].mean(axis=0)
    C,K,_=matrices(raw_train,coef)
    A=C[:2,:2]
    right=np.eye(3)
    right[:2,2]=-np.linalg.solve(A,C[:2,2])
    left=np.eye(3)
    left[2,:2]=-np.linalg.solve(A.T,C[2,:2])
    transforms=(change(coef[0],left,right),change(coef[1],left,left.T),change(coef[2],right.T,right))
    C,K,_=matrices(raw_train,transforms)
    fit=np.linalg.solve(K,C)
    eta=1.e-6
    cb,kb,db=transforms
    prod=change(cb,fit.T,np.eye(3))
    S=prod+prod.transpose(1,0,2)-change(kb,fit.T,fit)-eta*db
    price=1.e-9+float(8*box**3*(thermal_tail(box,282)+thermal_tail(box,288)))
    held=chain[24:]
    # Four full candidate matrices, six distinct S coordinates each, plus their four C33 proxies.
    critical=student.ppf(1-.05/(2*(4*6+4)),23)
    mu,rad=interval(held,S,price,critical)
    cm,cr=interval(held,cb,price,critical)
    al=mu[:2,:2]-rad[:2,:2]
    off=abs(mu[0,1])+rad[0,1]
    old_lb=(al[0,0]+al[1,1]-np.hypot(al[0,0]-al[1,1],2*off))/2
    schur=None
    if old_lb>0:
        schur=mu[2,2]-rad[2,2]-np.sum((abs(mu[:2,2])+rad[:2,2])**2)/old_lb
    samp=matrices(held,[cb])[0]
    return dict(box=box,third="P(R'-23M/16)" if alternate else "PM",
                blind=right[:,2].tolist(),left=left[2,:].tolist(),
                C33=float(cm[2,2]),SE33=float(samp[:,2,2].std(ddof=1)/np.sqrt(24)),
                C33_I=[float(cm[2,2]-cr[2,2]),float(cm[2,2]+cr[2,2])],
                center_full_C=cm.tolist(),fit=fit.tolist(),
                S_center=mu.tolist(),S_radius=rad.tolist(),S_old_lower=float(old_lb),
                S33_I=[float(mu[2,2]-rad[2,2]),float(mu[2,2]+rad[2,2])],
                Schur_lower=schur,critical=float(critical),eta=eta)

def old_rows(temporal):
    if temporal:
        return coefficients()[0][:2]
    e=np.eye(21).reshape(21,7,3)
    return np.stack((e[:,1:4,0].T,(e[:,1:4,1]-COEF*e[:,1:4,0]).T))

def blind_box(raw,box,temporal=True):
    """Price all 24 raw/centered row means across two boxes before taking the 64 corners."""
    from fractions import Fraction as F
    from itertools import product
    import math
    ch=raw.mean(axis=1).reshape(48,21)
    c=old_rows(temporal)
    price=1.e-9+int(temporal)*float(8*box**3*(thermal_tail(box,282)+thermal_tail(box,288)))
    mu,rad=interval(ch,c,price,student.ppf(1-.05/(2*24),47))
    scale=10**14
    ints=[(F(math.floor((v-r)*scale)-1,scale),F(math.ceil((v+r)*scale)+1,scale))
          for v,r in zip(mu.ravel(),rad.ravel())]
    triples=[]
    for a,b,e,c,d,f in product(*ints):
        det=a*d-c*b
        triples.append((det,b*f-d*e,c*e-a*f))
    ds=[z[0] for z in triples]
    if min(ds)<=0<=max(ds):
        return dict(det=[float(min(ds)),float(max(ds))],kernel=None)
    values=[[z[i]/z[0] for z in triples] for i in (1,2)]
    return dict(det=[float(min(ds)),float(max(ds))],
                kernel=[[float(min(v)),float(max(v))] for v in values])

if __name__=="__main__":
    import json
    frames=read_frames()
    print(json.dumps([blind_and_schur(row,box,alt) for row,box in zip(frames,(4,6))
                      for alt in (False,True)],indent=2))
