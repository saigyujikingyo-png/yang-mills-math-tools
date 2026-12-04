"""Two held-out temporal directions with the same parent Gram and full spatial cost."""
import argparse
import json
from pathlib import Path
from itertools import product
import numpy as np
from scipy.linalg import eigh
from scipy.stats import t as student
from sample import NAMES, digest
HERE=Path(__file__).resolve().parent
SCALE=2**20
TABLES={"physical":[0,1,2,3],"microscopic":[4,5],"together":list(range(6))}

def sym(x):
    return np.array([[x[0],x[1]],[x[1],x[2]]])

def matrices(x,cols):
    w=np.zeros((6,6))
    i,j=np.triu_indices(6)
    w[i,j]=x[:21];w[j,i]=x[:21]
    return w[np.ix_(cols,cols)], x[21:33].reshape(6,2)[cols],sym(x[33:36]),sym(x[36:39])

def rulers(train,cols):
    w,c,_,_=matrices(train.mean((0,1)),cols)
    gram=w+1e-8*np.trace(w)/len(w)*np.eye(len(w))
    def ruler(v):
        b=np.linalg.solve(gram,v)
        norm=np.sqrt(b@gram@b)
        if norm==0:return np.zeros(len(b))
        return np.round(b*SCALE/norm)/SCALE
    b1=ruler(c[:,0])
    a=np.round((b1@c[:,1])/(b1@c[:,0])*SCALE)/SCALE if b1@c[:,0] else 0.
    b2=ruler(c[:,1]-a*c[:,0])
    return np.array([b1,b2]),np.array([[1.,-a],[0.,1.]])

def rows(x,cols,b,s):
    w,c,d,_=matrices(x,cols)
    ii=np.triu_indices(2)
    return np.concatenate(((b@c@s).ravel(),(b@w@b.T)[ii],(s.T@d@s)[ii]))

def upper_abs(z):return max(abs(z[0]),abs(z[1]))
def lower_abs(z):return max(0.,z[0],-z[1])
def multiply(e,f):
    v=[x*y for x,y in product(e,f)]
    return [min(v),max(v)]

def bound(z):
    a,b,c,d=z[:4]
    ad,bc=multiply(a,d),multiply(b,c)
    det=[ad[0]-bc[1],ad[1]-bc[0]]
    h=lower_abs(det)
    wu,wc,wv=z[4,1],upper_abs(z[5]),z[6,1]
    du,dc,dv=z[7,1],upper_abs(z[8]),z[9,1]
    ax,bx,cx,dx=map(upper_abs,(a,b,c,d))
    v0=dx*dx*du+2*cx*dx*dc+cx*cx*dv
    v1=bx*bx*du+2*ax*bx*dc+ax*ax*dv
    # adj(C) columns map trial channels to time directions.
    denom=wu*v0+2*wc*np.sqrt(max(0.,v0*v1))+wv*v1
    if min(wu,wv,du,dv)<=0:raise ValueError("nonpositive variance upper endpoint")
    return {"det_interval":det,"full_table":float(h*h/denom) if denom>0 else 0.,
            "first":float(lower_abs(a)**2/(wu*du)),"residual_direction":float(lower_abs(d)**2/(wv*dv)),
            "cross_12":b.tolist(),"cross_21":c.tolist()}

def analyze(train,test,cols):
    b,s=rulers(train,cols)
    held=test.mean(1); entries=np.array([rows(y,cols,b,s) for y in held])
    numerical=np.array([np.linalg.norm([rows(e,cols,b,s)[j] for e in np.eye(len(NAMES))],1) for j in range(10)])*1e-9
    n=len(entries);crit=float(student.ppf(1-.05/40,n-1))
    mu=entries.mean(0);se=entries.std(0,ddof=1)/np.sqrt(n)
    err=crit*se+numerical
    endpoints=np.column_stack((mu-err,mu+err))
    w,c,d,u=matrices(held.mean(0),cols)
    def desc():
        if np.linalg.eigvalsh(d).min()<=0:return None
        return eigh(c.T@np.linalg.pinv(w)@c,d,eigvals_only=True).tolist()
    return {"cols":cols,"B":b.tolist(),"S":s.tolist(),"critical":crit,"endpoints":endpoints.tolist(),
            "means":mu.tolist(),"se":se.tolist(),"chain_covariance_of_mean":(np.cov(entries,rowvar=False)/n).tolist(),
            "numerical_pad":numerical.tolist(),"point_gram_eigenvalues":desc(),
            "H_parent":d.tolist(),"H_daughter":u.tolist(),"hot_minus_cold":(entries[1::2].mean(0)-entries[::2].mean(0)).tolist(),
            **bound(endpoints)}

def make(archive):
    with np.load(archive,allow_pickle=False) as a:
        assert list(a["columns"])==NAMES
        t,h=a["train"],a["test"]
        assert t.shape==(2,24,24,41) and h.shape==(2,48,64,41)
        return {"hash_train":digest(t),"hash_test":digest(h),"families":{
            name:{str(l):analyze(t[i],h[i],cols) for i,l in enumerate((4,6))} for name,cols in TABLES.items()}}

def cmp(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:cmp(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):cmp(x,y)
    elif isinstance(a,(float,int)):np.testing.assert_allclose(a,b,rtol=1e-8,atol=5e-18)
    else:assert a==b

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=HERE/"odd-physical.npz")
    p.add_argument("--write",type=Path);a=p.parse_args()
    out=make(a.data)
    if a.write:
        with a.write.open("x") as f:json.dump(out,f,ensure_ascii=False,indent=2,allow_nan=False)
    else:cmp(out,json.loads((HERE/"report.json").read_text()))
    for name,tab in out["families"].items():
        for l,r in tab.items():
            print(name,l,"full",r["full_table"],"first",r["first"],"residual",r["residual_direction"],"det",r["det_interval"])
