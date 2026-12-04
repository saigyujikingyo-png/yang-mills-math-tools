"""Affine common-ruler certificates on every endpoint vertex, and a separate two-ring Schur test."""
import argparse
from itertools import product
import json
from math import ceil,floor,sqrt
import numpy as np
from scipy.stats import t as student
from audit import HERE,NAMES,TABLES,cmp,matrices,rows,rulers,upper_abs,lower_abs
BASE=1<<56
BS=1<<32
KS=1<<30

def corners(z,trial):
    # All integer arithmetic after outward conversion to the same dyadic denominator.
    point=[[floor(float(lo)*BASE)-1,ceil(float(hi)*BASE)+1] for lo,hi in z]
    B=[[round(float(v)*BS) for v in row] for row in trial]
    col=[[B[0][i],B[1][i]] for i in range(2)]
    result=[]
    def lin(c,b):return (c[0]*b[0]+c[1]*b[1])*BS
    for a,b,c,d,u,v,w in product(*point[:7]):
        C=[[a,c],[b,d]]
        def quad(e,f):return u*e[0]*f[0]+v*(e[0]*f[1]+e[1]*f[0])+w*e[1]*f[1]
        A=[lin(C[i],col[j])+lin(C[j],col[i])-quad(col[i],col[j]) for i,j in ((0,0),(0,1),(1,1))]
        for D in product(*point[7:]):result.append((A,D))
    def good(k):
        for a,d in result:
            x,y,z=(ai*KS-k*di*BS**2 for ai,di in zip(a,d))
            if min(x,z)<0 or x*z<y*y:return False
        return True
    if not good(0):return 0
    lo,hi=0,4*KS+1
    while hi-lo>1:
        mid=(hi+lo)//2
        if good(mid):lo=mid
        else:hi=mid
    assert good(lo)
    return lo

def affine(train,held,cols,old):
    b,s=rulers(train,cols)
    w,c,_,_=matrices(train.mean((0,1)),cols)
    trial=np.linalg.solve(b@w@b.T,b@c@s)
    z=np.array(old["endpoints"])
    k=corners(z,trial)
    return {"word_coeffs_in_frozen_basis":np.round(trial*BS).astype(int).tolist(),"numerator":k,"denominator":KS,"fraction":k/KS,"vertices":1024}

def net(train,test):
    ids=TABLES["physical"]
    _,S=rulers(train,ids);v=S[:,1]
    w,c,_,_=matrices(train.mean((0,1)),ids)
    E=np.eye(4)[:2]
    L=np.linalg.cholesky(E@w@E.T)
    E=np.round(np.linalg.solve(L,E)*2**20)/2**20
    rem=np.column_stack((-w[2:,:2]@np.linalg.inv(w[:2,:2]),np.eye(2)))
    y=(np.linalg.solve(rem@w@rem.T,rem@c@v)@rem)
    if y@w@y==0:return {"lower":0.}
    y=np.round(y/np.sqrt(y@w@y)*2**20)/2**20
    def measurements(x):
        w,c,d,_=matrices(x,ids)
        return np.r_[(E@w@E.T)[np.triu_indices(2)],E@w@y,E@c@v,y@c@v,y@w@y,v@d@v]
    h=test.mean(1);rv=np.array([measurements(x) for x in h]);mu=rv.mean(0)
    se=rv.std(0,ddof=1)/sqrt(len(h))
    er=1e-9*np.sum(abs(np.array([measurements(e) for e in np.eye(len(NAMES))])),axis=0)
    er+=student.ppf(1-.05/40,len(h)-1)*se
    z=np.column_stack((mu-er,mu+er))
    lam=min(z[0,0],z[2,0])-upper_abs(z[1])
    pay=float(np.linalg.norm([upper_abs(e) for e in z[3:5]])*np.linalg.norm([upper_abs(e) for e in z[5:7]])/lam) if lam>0. else None
    lower=max(0.,lower_abs(z[7])-pay)**2/(z[8,1]*z[9,1]) if pay is not None and min(z[8,1],z[9,1])>0 else 0.
    return {"lower":float(lower),"raw":z[7].tolist(),"old_cost":pay,"D_upper":float(z[9,1]),"R_upper":float(z[8,1]),"lambda_lower":float(lam),
            "y":y.tolist(),"weak_time":v.tolist(),"endpoints":z.tolist()}

def calculate():
    table=json.loads((HERE/"report.json").read_text())["families"]
    out={}
    with np.load(HERE/"odd-physical.npz",allow_pickle=False) as x:
        for key,cols in TABLES.items():
            out[key]={str(l):affine(t,h,cols,table[key][str(l)]) for l,t,h in zip((4,6),x["train"],x["test"])}
        out["bilocal_separate"]={str(l):net(t,h) for l,t,h in zip((4,6),x["train"],x["test"])}
    return out
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--write",action="store_true");args=parser.parse_args()
    out=calculate();file=HERE/"certified.json"
    if args.write:
        with file.open("x") as f:json.dump(out,f,indent=2)
    else:cmp(out,json.loads(file.read_text()))
    for name,table in out.items():
        print(name,[(l,d.get("fraction",d.get("lower"))) for l,d in table.items()])
