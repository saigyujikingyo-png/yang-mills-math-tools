"""Locked working intervals and separate descriptive Gram diagnostics."""
import itertools
import json
from fractions import Fraction as F
from math import sqrt,ceil
import numpy as np
from scipy.stats import t
from sample import HERE,TRI,load,lock,matrix,digest

BETA=2.299188
RATE=.2402907280
THERM=.43**27+.43**28
AMP=(3+6*BETA)*np.array([4.,8.,8.])
LABELS=["G","H","coin_extra","separate_extra","flat_extra","diagonal","single","double",
        "union_extra","projection_saving","coin_projection_saving","H_gradient"]


def stat(x):
    x=np.asarray(x)
    return {"mean":float(x.mean()),"se":float(x.std(ddof=1)/sqrt(len(x)))}


def signed(x,risk,pad):
    u=stat(x)
    rad=t.isf(risk/2,len(x)-1)*u["se"]+pad
    # Enclose each working endpoint outward at 12 decimal places.
    u.update(pad=float(pad),lo=-ceil((rad-u["mean"])*1.e12)/1.e12,
             hi=ceil((rad+u["mean"])*1.e12)/1.e12)
    return u


def range0(z):
    return (F(str(z["lo"])),F(str(z["hi"])))


def plus(*x):return sum(y[0] for y in x),sum(y[1] for y in x)
def scale(x,a):return min(a*t for t in x),max(a*t for t in x)
def times(x,y):
    w=[a*b for a,b in itertools.product(x,y)]
    return min(w),max(w)


def box(rows,w,frozen_response):
    # Six symmetric entries followed by the three layered response coordinates.
    gp=16*THERM*np.outer(AMP,AMP)[TRI]+1.e-9
    jp=THERM*8*(6+4/64)*4*AMP+1.e-9
    vals=[signed(rows[:,i],.017/9,pad)
          for i,pad in zip([6,7,8,9,10,11,3,4,5],np.r_[gp,jp])]
    a,b,c,d,e,f,x,y,z=map(range0,vals)
    p,q=map(F.from_float,w[:2])
    det=plus(times(a,d),scale(times(b,b),-1))
    assert a[0]>0 and det[0]>0
    invdet=(1/det[1],1/det[0])
    u=plus(c,scale(a,p),scale(b,q))
    v=plus(e,scale(b,p),scale(d,q))
    h=times(plus(times(d,u),scale(times(b,v),-1)),invdet)
    k=times(plus(times(a,v),scale(times(b,u),-1)),invdet)
    coeff=[plus((p,p),scale(h,-1)),plus((q,q),scale(k,-1))]
    response0=plus(z,times(coeff[0],x),times(coeff[1],y))
    # The frozen scalar is in the same preallocated joint working event.
    direct=plus(range0(frozen_response),scale(times(h,x),-1),scale(times(k,y),-1))
    response=(max(response0[0],direct[0]),min(response0[1],direct[1]))
    assert response[0]<=response[1]
    # Lower bound by concavity at the 64 Gram corners. Upper bound by
    # the fixed pilot vector. All endpoint operations here are rational.
    schur=[];upper=[]
    for A,B,C,D,E,U in itertools.product(a,b,c,d,e,f):
        det0=A*D-B*B
        schur.append(U-(D*C*C-2*B*C*E+A*E*E)/det0)
        upper.append(U+2*p*C+2*q*E+A*p*p+2*B*p*q+D*q*q)
    lo,hi=min(schur),max(upper)
    assert lo>0
    rmin=max(F(0),response[0],-response[1])
    rmax=max(map(abs,response))
    def out(v):
        l,r=v
        return [float((l*10**14//1)/10**14),float(-((-r*10**14)//1)/10**14)]
    return {"input_bounds":vals,"residual_coefficients":[out(g) for g in coeff],
            "G_residual":out((lo,hi)),"separate_coordinate_j":out(response0),"j_residual":out(response),
            "increment_to_unmasked_central_squared_projection":out((rmin*rmin/hi,rmax*rmax/lo))}


def diagnostics(rows,w):
    avg=rows.mean(axis=0)
    mats={k:matrix(avg,6+6*i) for i,k in enumerate(LABELS)}
    m={k:np.array([w@matrix(x,6+6*i)@w for x in rows]) for i,k in enumerate(LABELS)}
    g=mats["G"]
    c=np.r_[-np.linalg.solve(g[:2,:2],g[:2,2]),1.]
    J=avg[3:6]
    raw_mean=avg[:3]
    G=m["G"]
    K=G+m["coin_extra"]
    union=G+m["union_extra"]
    origin=G-m["projection_saving"]
    mixed_projected=K-m["coin_projection_saving"]
    projected=union-m["projection_saving"]
    ell=K-(91/291)*(G-m["diagonal"])
    def readings(y):
        return stat(y)
    def se_delta(x):
        a=stat(x)
        return a["mean"]/a["se"]
    costs={k:stat(v) for k,v in m.items()}
    extra={"cross_edges":G-m["diagonal"],"G_minus_single_double":G-m["single"]-m["double"],
           "coin_cost":K,"union_cost":union,"projection_raw_cost":origin,"coin_projected_cost":mixed_projected,
           "union_with_unmasked_correction":projected,"union_minus_same_score_sharp_bound":union-ell,
           "unshared_minus_coin":m["separate_extra"]-m["coin_extra"],"coin_minus_union":K-union,
           "coin_minus_projected_union":K-projected,"H_minus_gradient":m["H"]-m["H_gradient"]}
    costs.update({k:stat(v) for k,v in extra.items()})
    def shift(g,h):
        chol=np.linalg.cholesky(g)
        Z=np.linalg.inv(chol)
        lam,U=np.linalg.eigh(Z@(2*h)@Z.T)
        assert max(abs(lam))<1
        return chol@(U*np.sqrt(1-lam**2))@U.T@chol.T
    unmasked=shift(g,mats["H_gradient"])
    geom_raw=shift(g,mats["H"])
    def schur(A):
        return float(A[2,2]-A[2,:2]@np.linalg.solve(A[:2,:2],A[:2,2]))
    return {"matrices":{k:v.tolist() for k,v in mats.items()},
       "matrix_se":{k:(rows[:,6+6*i:12+6*i].std(axis=0,ddof=1)/sqrt(len(rows))).tolist()
                    for i,k in enumerate(LABELS)},
       "response_raw":[stat(y) for y in rows[:,:3].T],"response_layered":[stat(y) for y in rows[:,3:6].T],
       "frozen_G_row":(g@w).tolist(),"frozen_costs":costs,
       "frozen_j_raw":stat(rows[:,:3]@w),"frozen_j_layered":stat(rows[:,3:6]@w),
       "cold_hot_layered":[float((rows[i::2,3:6]@w).mean()) for i in (0,1)],
       "raw_minus_layered_SE":se_delta((rows[:,:3]-rows[:,3:6])@w),
       "schur_refit_only":{"w":c.tolist(),"G":float(c@g@c),"fraction_of_Q":float(c@g@c/g[2,2]),
            "j":float(c@J),"projection_increment":float((c@J)**2/(c@g@c)),
            "single":float(c@mats["single"]@c),"pair":float(c@mats["double"]@c)},
       "all_time_gradient_gram":unmasked.tolist(),
       "all_time_schur_gradient":schur(unmasked),"all_time_schur_raw":schur(geom_raw),
       "fitted_all_time_three_word_unmasked":float(J@np.linalg.solve(unmasked,J))}


def report():
    frozen=json.loads((HERE/"frozen.json").read_text())
    assert frozen==lock()
    w=np.array(frozen["coefficients_over_1048576"])/2**20
    pilot=load("pilot").mean(axis=1)
    rows=load("validation").mean(axis=1)
    assert len(rows)==80
    force=abs(w)@AMP
    pad=THERM*(6+4/64)*8*4*force+1.e-9
    work=signed(rows[:,3:6]@w,.012,pad)
    ks=np.array([w@(matrix(x,6)+matrix(x,54)-matrix(x,60))@w for x in rows])
    K=stat(ks)
    kpad=THERM*(17+2.5*(1/RATE-1))*force**2+1.e-9
    K.update(pad=float(kpad),hi=float(K["mean"]+t.isf(.006,len(rows)-1)*K["se"]+kpad))
    assert K["hi"]>0
    d=max(0,work["lo"],-work["hi"])**2/K["hi"]
    return {"pilot_sha256":digest(HERE/"pilot.npz"),"validation_sha256":digest(HERE/"validation.npz"),
     "frozen":frozen,"coefficients":w.tolist(),"chains":len(rows),
     "working":{"risk":[.015,.012,.006,.017],"response":work,"cost":K,"D_lower":d,
                "half_energy_lower":d/2,"population_orthogonal":box(rows,w,work)},
     "pilot":diagnostics(pilot,w),"independent":diagnostics(rows,w)}


if __name__=="__main__":print(json.dumps(report(),indent=2,allow_nan=False))
