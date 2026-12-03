"""Actual column-wall response, time-optimal scalar score cost and h=4a endpoint upper."""
import json
from fractions import Fraction as F
from hashlib import sha256
from math import sqrt

import numpy as np
from scipy.stats import t

from rows import HERE, filehash


def pack(x,y):
    p = np.outer(x,y)
    p += np.tril(p,-1).T
    return p[np.triu_indices(len(x))]


def bridge_factors():
    # Parent two-step time-column comparison, with an exact rational Haar tail.
    r=2*F("2.299188")
    z=term=F(1)
    for i in range(1,41):
        term*=r*r/(4*i*(i+1));z+=term
    ratio=r*r/(4*41*42)
    z+=term*ratio/(1-ratio)
    u=((z-1)/(z+1))**2
    return {"single":((1-u)*10**9).__floor__()/1e9,
            "double":(((1-u*u)**2)*10**9).__floor__()/1e9}


def report_box(side,frames,ref,design):
    mean=frames.mean(axis=1)
    V=side**3
    s=3+6*2.299188
    amp=np.array([2,2,2,2,6+4/64,6+4/64,6,12])
    env=V*np.r_[np.full(12,s*s),np.outer(amp,[s]*3).ravel(),np.full(3,4),
                np.array([36,72,144]),np.array([12,12,24,24])]
    cache={}
    crit=float(t.isf(.035/(2*220),len(mean)-1))
    def ci(offset,values):
        row=np.zeros(46)
        row[offset:offset+len(values)]=values
        k=row.tobytes()
        if k not in cache:
            a=mean@row
            se=a.std(ddof=1)/sqrt(len(a))
            thermal=abs(row)@env*(.43**33+.43**36)
            pad=crit*se+thermal+1e-10*(1+sum(abs(row)))
            cache[k]=dict(lo=a.mean()-pad,hi=a.mean()+pad,estimate=a.mean(),se=se,thermal=thermal)
        return cache[k]
    def distance(lo,hi):return max(0.,lo,-hi)
    e=np.eye(8)
    endpoints=[e[6]+u*e[7] for u in ref["u"]]
    waves={name:[e[i]]*2 for i,name in enumerate(("PM","PR","P4M","P4R","r0","r1"))}
    waves["Pz2"]=endpoints
    out={}
    costs=[]
    for ell in np.array(design["score_rulers"]):
        g=ci(0,pack(ell,ell))
        c=ci(6,pack(ell,ell))
        cmin=distance(c["lo"],c["hi"])
        G=g["hi"]
        assert G>2*cmin
        infinite=sqrt((G-2*cmin)*(G+2*cmin))
        costs.append(dict(ruler=ell.tolist(),g=g,c=c,central_upper=G,
                          first_neighbors_upper=G-2*cmin*cmin/G,infinite_upper=infinite))
    for name,coeffs in waves.items():
        raw=[]; central=0.; toll=0.
        for cost in costs:
            ell=cost["ruler"]
            m=[ci(12,np.outer(z,ell).ravel()) for z in coeffs]
            lo=min(a["lo"] for a in m);hi=max(a["hi"] for a in m)
            j=distance(lo,hi)
            l0=j*j/cost["central_upper"]; linf=j*j/cost["infinite_upper"]
            central=max(central,l0);toll=max(toll,linf)
            raw.append(dict(ruler=ell,J=[lo,hi],central_lower=l0,wall_lower=linf))
        out[name]=dict(single_slice_score_lower=central,column_lower=toll,rows=raw)
    uu=[np.array([1.,u]) for u in ref["u"]]
    triples=[ci(39,pack(uu[i],uu[j])) for i,j in ((0,0),(0,1),(1,1))]
    nn=max(v["hi"] for v in triples)
    reductions=[]
    for ell in np.array(design["endpoint_rulers"]):
        cost=ci(36,pack(ell,ell))
        j=[ci(42,np.outer(z,ell).ravel()) for z in uu]
        lo=min(v["lo"] for v in j);hi=max(v["hi"] for v in j)
        gain=distance(lo,hi)**2/cost["hi"]
        reductions.append(dict(ruler=ell.tolist(),cost=cost,cross=[lo,hi],gain_lower=gain))
    upper=nn-max(v["gain_lower"] for v in reductions)
    Nlo,Nhi=ref["z2_norm_sq"]
    cap=ref["old_scaled_fraction_cap"]
    # Every fixed central score (not an extended wall score) also bounds B_x.
    lower=4*out["Pz2"]["single_slice_score_lower"]
    frac=[lower/Nhi,min(cap,4*upper/Nlo)]
    k=.25
    hi=min(4*upper-k*Nlo,(frac[1]-k)*(Nhi if frac[1]>=k else Nlo))
    assert lower>=0 and hi>=lower-k*Nhi and len(cache)<=220
    fac=bridge_factors()
    for result in out.values():
        result["Dirichlet_additive_floor"]=fac["single"]*result["column_lower"]
        result["two_ended_bridge_floor"]=fac["double"]*result["column_lower"]
    return dict(chains=len(mean),critical=crit,distinct_rows=len(cache),costs=costs,waves=out,
                factors=fac,physical_endpoint_Gaussian_or_linear_assumption=False,
                physical_endpoint_costs=reductions,physical_endpoint_true_norm_upper=nn,
                physical_endpoint_scaled_upper=4*upper,scaled_fraction=frac,
                signed_margin=[lower-k*Nhi,hi])


def report():
    design=json.loads((HERE/"wall-design.json").read_text())
    upstream=json.loads((HERE/"reference.json").read_text())["boxes"]
    with np.load(HERE/"wall.npz",allow_pickle=False) as z:
        assert z["design"].item()==filehash(HERE/"wall-design.json")
        assert z["build"].item()==filehash(HERE/"wall_build.py")
        assert z["source"].item()==sha256((HERE/"observe.cpp").read_bytes()+(HERE/"wall.cpp").read_bytes()).hexdigest()
        assert tuple(z["ids"])==tuple(range(48))
        a=z["frames"]
    assert a.shape==(2,48,96,46) and np.isfinite(a).all()
    return {"wall_sha256":filehash(HERE/"wall.npz"),"boxes":{
        str(n):report_box(n,f,upstream[str(n)],design) for n,f in zip((4,6),a)}}


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
