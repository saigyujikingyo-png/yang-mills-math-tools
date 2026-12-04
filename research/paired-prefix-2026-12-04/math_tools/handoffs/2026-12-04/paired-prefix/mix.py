"""All-coefficient simultaneous bounds on old-preserving linear corrections."""
from math import sqrt
import numpy as np
from scipy.stats import t as student
from analysis import data,decompose,form,interval,squared_endpoints,TRIALS,ORDER

# Each box has two linear responses, one same-wave norm, three spatial costs,
# and ten distinct mixed-branch costs in the same basis.
Q=float(student.ppf(1-.05/(2*32),31))

def endpoints(coeff,bands):
    coeff=np.asarray(coeff)
    x=np.where(coeff>=0,0,1)
    i=np.arange(len(coeff))
    return [float(coeff@bands[i,x]),float(coeff@bands[i,1-x])]

def products(v):
    return [v[i]*v[j]*(1 if i==j else 2) for i in range(len(v)) for j in range(i,len(v))]

def assess(side,c,mat):
    base=np.column_stack([TRIALS["M"],TRIALS["R_minus_17M_over_16"]])
    s=np.array([-c,1.])
    cb=np.array([interval(form(mat["L"],w,s),Q) for w in base.T])
    db=interval(form(mat["A"],s),Q)
    full=np.kron(np.eye(2),base)
    hb=np.array([interval(form(mat["H"],full[:,i],full[:,j]),Q) for i,j in ORDER])
    wb=np.array([interval(form(mat["W"],base[:,i],base[:,j]),Q) for i,j in ((0,0),(0,1),(1,1))])
    best=None
    for v in [np.array([1.,0.])]+[np.array([i/16,1.]) for i in range(-64,65)]:
        ci=endpoints(v,cb);wi=endpoints(products(v),wb)
        c2=squared_endpoints(ci)[0]
        orth=np.array([-v[1],v[0]])
        for alpha in (-2,-1.5,-1,-.75,-.5,-.25,0,.25,.5,1):
            for delta in (-.5,-.25,0,.25,.5):
                u=alpha*v+delta*orth
                coeff=np.r_[u,v-u]
                hi=endpoints(products(coeff),hb)[1]
                if hi<0 or wi[0]<=0 or db[1]<=0:
                    continue
                wh=min(hi,wi[1])
                a=sqrt(min(1,c2/(db[1]*wi[1])))
                b=sqrt(min(1,hi/wi[0]))
                share=max(0.,a*sqrt(1-b*b)-b*sqrt(1-a*a))**2
                gate=(c2-db[1]*wh)/(wi[1]*db[1])
                row=dict(word=v.tolist(),correction=u.tolist(),C=ci,D=db,W=wi,
                         H_upper=hi,homogeneous_lower=c2-db[1]*wh,
                         normalized_working_score=gate,relative_lower=share)
                if best is None or (share,gate)>(best["relative_lower"],best["normalized_working_score"]):
                    best=row
    return dict(critical=Q,candidates=130*10*5,best=best,C=cb.tolist(),H=hb.tolist(),D=db,W=wb.tolist())

def report():
    src,cos=data()
    return [assess(l,c,decompose(l,src[i].mean(1),cos[i].mean(1),c))
            for i,(l,c) in enumerate(((4,.053988),(6,.047070)))]
