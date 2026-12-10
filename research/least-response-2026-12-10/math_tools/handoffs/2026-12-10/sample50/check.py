"""Rebuild the complete 3-by-2 analysis from raw wall and interior summaries."""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import ceil, floor, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import minimize_scalar
from scipy.stats import f as fisher, t as student
import sympy as sp

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1]/"2026-12-04"/"zero-mode-strip"
SPEC = json.loads((HERE/"design.json").read_bytes())
N = SPEC["cohort"]["chains"]
Q = np.array([1/256, -11/64, 1.])
R = sp.Rational
sys.path.insert(0, str(OLD))
import exact as inherited

def ceil6(x):
    return ceil(x*1e6)/1e6

def radius(p):
    return ceil6(sqrt(p*(N-1)/(N-p)*fisher.isf(.01,p,N-p)))

T = ceil6(student.isf(.01/30,N-1))

def frozen():
    assert __debug__ and N == 40 and (radius(3),radius(6),T) == (3.712893,4.827606,3.698512)
    assert sha256((HERE/"freeze.sha256").read_bytes()).hexdigest() ==         (HERE/"frozen-at.txt").read_text().splitlines()[1].split()[0]
    for line in (HERE/"freeze.sha256").read_text().splitlines():
        digest, name = line.split("  ",1)
        assert sha256((HERE/name).read_bytes()).hexdigest()==digest, name
    old = json.loads((OLD/"report.json").read_bytes())
    for s in SPEC["slope"]:
        assert old[s]["singular"]["kernel_work_slope"] == SPEC["slope"][s]
    # Old uniform bound E=8V e+4V e^2, V=216, e=single-face error.
    # e_pair=2e+e^2; M times pair costs 4V*(3e+3e^2+e^3)<2E.
    err = inherited.face_error()
    assert 0<err<1e-9
    assert err/(8*216)<1e-10

def as_matrix(x):
    n = 2 if len(x)==3 else 3
    y = np.zeros((n,n))
    y[np.triu_indices(n)] = x
    return y+np.triu(y,1).T

def averages(x):
    return x.mean(axis=tuple(range(1,x.ndim-1)))

def gram(x):
    return np.stack([np.mean(x[...,i]*x[...,j],axis=tuple(range(1,x.ndim-1)))
                     for i,j in zip(*np.triu_indices(3))],axis=-1)

def observations(side):
    with np.load(HERE/f"samples{side}.npz",allow_pickle=False) as f:
        ids, planes, inner = (f[k] for k in ("ids","planes","inner"))
    assert ids.shape==(N,32,2) and planes.shape==(N,32,96,3,side,3)
    assert inner.shape==(N,32,96,2,3,3)
    assert np.isfinite(planes).all() and np.isfinite(inner).all()
    with np.load(OLD/f"samples{side}.npz",allow_pickle=False) as f:
        allids=np.concatenate((ids.reshape(-1,2), f["ids"].reshape(-1,2)))
    assert np.unique(allids,axis=0).shape==allids.shape
    wall = planes.sum(axis=4)/sqrt(side)
    assert np.max(np.abs(wall.sum(axis=-2)))<2e-12
    assert np.max(np.abs(inner.sum(axis=-2)))<2e-12
    lag = [averages(wall[...,:1]*(inner[:,:,:,0]+np.roll(inner[:,:,:,1],1,axis=2))/2)]
    for step in range(2,7):
        pairs=[]
        for depth in (1,2):
            nb, end = divmod(depth+step,3)
            if not nb or not end:
                continue
            left=inner[:,:,:,depth-1]
            right=np.roll(inner[:,:,:,end-1],-nb,axis=2)
            pairs.append(averages((left[...,:1]*right+right[...,:1]*left)/2))
        assert len(pairs)==(2 if step%3==0 else 1)
        lag.append(np.mean(pairs,axis=0))
    lag=np.stack(lag,axis=1)
    # Independent explicit periodic index enumeration on one full 288-slice frame.
    direct=np.zeros((6,3))
    for step in range(1,7):
        terms=[]
        for i in range(288):
            j=(i+step)%288
            if step==1:
                if i%3==0: terms.append(wall[0,0,i//3,:,:1]*inner[0,0,j//3,0])
                if j%3==0: terms.append(wall[0,0,j//3,:,:1]*inner[0,0,i//3,1])
            elif i%3 and j%3 and i//3!=j//3:
                a=inner[0,0,i//3,i%3-1]
                b=inner[0,0,j//3,j%3-1]
                terms += [a[:,:1]*b,b[:,:1]*a]
        direct[step-1]=np.mean(terms,axis=(0,1))
    # The following recomputation uses a single frame, preserving the wraparound.
    terms=[np.mean(wall[0,0,:,:,:1]*(inner[0,0,:,0]+np.roll(inner[0,0,:,1],1,axis=0))/2,axis=(0,1))]
    for step in range(2,7):
        products=[]
        for depth in (1,2):
            nb,end=divmod(depth+step,3)
            if not nb or not end: continue
            x=inner[0,0,:,depth-1]
            y=np.roll(inner[0,0,:,end-1],-nb,axis=0)
            products.append((x[...,:1]*y+y[...,:1]*x)/2)
        terms.append(np.mean(products,axis=(0,1,2)))
    np.testing.assert_allclose(direct,terms,rtol=1e-12,atol=1e-16)
    moment=lag[:,:,0]
    A=np.stack((moment[:,1],moment[:,1:4]@Q,moment[:,1:6]@np.convolve(Q,Q)),axis=1)
    contact=np.stack((lag[:,0],lag[:,2]-11/64*lag[:,1]),axis=2)
    return contact.reshape(N,6), (A,gram(wall),gram(planes)), lag

def exact_matrix(mat):
    return sp.Matrix(np.asarray(mat).tolist()).applyfunc(R)

def positive(m):
    return all(m[:i,:i].det()>0 for i in range(1,m.rows+1))

def op(vec):
    return np.kron(np.eye(3),np.atleast_2d(vec))

def distance(mu,cov,vec):
    b=op(vec)
    x=b@mu
    return sqrt(x@np.linalg.solve(b@cov@b.T,x))

def exact_projection(m,c,b):
    d=c*b.T*(b*c*b.T).inv()*b*m
    g=(m-d).reshape(3,2)
    assert b*(m-d)==sp.zeros(3,1) and g.rank()==1
    d2=(d.T*c.inv()*d)[0]
    return g,d2

def joint_witness(g,means,widths,side):
    # Only a witness inside the stated measurements. No claim of Wilson realizability.
    contact=g*sp.Matrix([[1,R(1,256)],[0,1]])
    a,C,K=map(exact_matrix,means)
    assert positive(K-C/side)
    candidates=[("centers",a),("A22_plus_half_width",a+sp.diag(0,R(widths[0][1,1])/2)),
                ("A22_plus_0.99_width",a+sp.diag(0,R(widths[0][1,1])*R(99,100)))]
    for label,A in candidates:
        joint=C.row_join(contact).col_join(contact.T.row_join(A))
        if positive(joint):
            return {"costs":label,"A22":float(A[1,1]),"joint_gram_pd":True,"K_minus_C_over_L_pd":True}
    return {"costs":"no witness found among tested values","joint_gram_pd":False,"K_minus_C_over_L_pd":True}

def singular(mu,cov,means,widths,side):
    z=exact_matrix(mu[:,None])
    c=exact_matrix(cov)
    assert positive(c)
    t=sp.Symbol('t',real=True)
    b=sp.kronecker_product(sp.eye(3),sp.Matrix([[t,1]]))
    def one(t0,lower=None):
        br=b.subs(t,R(t0))
        g,d2=exact_projection(z,c,br)
        bf=b.subs(t,R(SPEC["slope"][str(side)]))
        shift=bf*(z-g.reshape(6,1))
        d3=(shift.T*(bf*c*bf.T).inv()*shift)[0]
        out={"frozen_event_distance_of_witness":sqrt(float(d3)),
             "in_frozen_event":bool(d3<R(str(radius(3)))**2),
             "work_slope":str(t0),"original_PM_shift":float(R(t0)-R(1,256)),
             "distance":sqrt(float(d2)),"work_rank_one":np.array(g,dtype=float).tolist(),
             "in_raw_6d":bool(d2<R(str(radius(6)))**2),
             "gram_witness":joint_witness(g,means,widths,side)}
        if lower is not None:
            v,m=b*z,b*c*b.T
            polynomial=sp.Poly((v.T*m.adjugate()*v)[0]-R(str(lower))**2*m.det(),t)
            assert polynomial.degree()==6 and polynomial.LC()>0
            assert polynomial.count_roots(-sp.oo,sp.oo)==0
            hi=ceil(sqrt(float(d2))*1e5)/1e5
            assert R(str(lower))**2<d2<R(str(hi))**2 and hi-lower<2e-5
            out.update({"radius_range":[lower,hi],"sturm_real_roots":0,"leading_sign":1})
        return out
    def obj(a): return distance(mu,cov,[np.sin(a),np.cos(a)])
    angles=np.linspace(-np.pi/2,np.pi/2,1001)
    values=[obj(a) for a in angles]
    j=int(np.argmin(values))
    assert 0<j<len(angles)-1
    opt=minimize_scalar(obj,bounds=(angles[j-1],angles[j+1]),method="bounded",options={"xatol":1e-15})
    # Freeze the rounded witness as a deterministic rational; global optimality follows separately.
    slope=Fraction(round(np.tan(opt.x)*10**9),10**9)
    t0=SPEC["slope"][str(side)]
    return {"nearest":one(str(slope),floor(opt.fun*1e5)/1e5),"frozen":one(t0)}

def box_shift(cov,pad):
    # A positive quadratic reaches its maximum on this finite box at a vertex.
    u=pad.reshape(-1)
    signs=np.array(list(product([-1,1],repeat=len(u))))
    p=signs*u
    return sqrt(np.max(np.einsum('ij,ji->i',p,np.linalg.solve(cov,p.T))))

def wrap(side):
    h,r,z,y=(8,.420,.898,.804) if side==4 else (6,.256,.797,.699)
    def S(n): return r**(n//h)*z**(n%h)
    def endpoint(norm2,sup,ell):
        return np.sqrt(4*y**(2*ell)*norm2+2*sup**2*(z**(2*ell)*S(2*ell)+S(4*ell)))
    return S,endpoint

def direction(mu,cov,v,original,r,pads,cp,A,width):
    b=op(v)
    x=b@mu
    V=b@cov@b.T
    err=pads@np.abs(v)
    total=original@A@original+np.abs(original)@width@np.abs(original)
    assert total>0
    def score(ray):
        w=ray/np.linalg.norm(ray)
        margin=w@x-r*sqrt(w@V@w)-np.abs(w)@err
        return margin/sqrt(w@cp@w)
    # Every candidate is protected by the same ellipsoid.
    candidates=[np.linalg.solve(V,x),np.linalg.solve(cp,x)]
    for s in np.logspace(-5,5,51):
        candidates.append(np.linalg.solve(cp+s*V*np.trace(cp)/np.trace(V),x))
    best=max(candidates,key=score)
    ray=np.rint(best/np.linalg.norm(best)*1e8)/1e8
    margin=ray@x-r*sqrt(ray@V@ray)-np.abs(ray)@err
    gain=max(0.,margin-1e-15)**2/(total*(ray@cp@ray))*(1-1e-8)
    return {"response":x.tolist(),"ray":ray.tolist(),"signed_margin":margin,
            "source_upper":total,"distance_to_zero":distance(mu,cov,v),
            "explained_lower":gain,"e_over_alpha_upper":sqrt(1-gain)}

def endpoints(side,ell,mu,cov,means,widths,primitive,sing):
    S,end=wrap(side)
    A,C,K=means
    plus=[a+np.diag(w.sum(axis=1)) for a,w in zip(means,widths)]
    a,cp,kp=plus
    sup=2*sqrt(side**3)
    dn=(C+widths[1]).diagonal()
    an=(A+widths[0]).diagonal()
    assert np.min(an)>0 and np.min(dn)>0
    de=end(dn,sup,ell)
    fe=end(np.array([an[0],(sqrt(an[1])+sqrt(an[0])/256)**2]),sup*np.array([1.,75/64]),ell)
    pad=np.outer(de,fe)+np.tile([primitive,primitive*75/64],(3,1))
    cm=C-np.diag(widths[1].sum(axis=1))-np.eye(3)*(de@de)
    layout=ceil6(eigvalsh(kp,cm)[-1]) if eigvalsh(cm)[0]>0 else None
    v=np.array([float(Fraction(SPEC["slope"][str(side)])),1.])
    b=op(v)
    joint=radius(6)+box_shift(cov,pad)
    fixed=radius(3)+box_shift(b@cov@b.T,pad@np.abs(v))
    rays={}
    for name,work,initial,r in (("PM",np.array([1.,0.]),np.array([1.,0.]),radius(6)),
                                ("fstar",np.array([1/256,1.]),np.array([0.,1.]),radius(6)),
                                ("frozen",v,v-np.array([1/256,0]),radius(3))):
        rays[name]=direction(mu,cov,work,initial,r,pad,cp,A,widths[0])
    lower=sing["nearest"]["radius_range"][0]
    min_sigma=sqrt(eigvalsh(cov)[0])*max(0.,lower-joint)*(1-1e-8)
    work=np.array([[1.,-1/256],[0.,1.]])
    gain=min_sigma**2/(eigvalsh(cp)[-1]*eigvalsh(work.T@a@work)[-1])*(1-1e-8)
    return {"reader_end_norm":de.tolist(),"source_work_end_norm":fe.tolist(),
            "systematic_pad":pad.tolist(),"radius_6d_with_pads":joint,"radius_3d_with_pads":fixed,
            "rank_one_excluded_after_pads":bool(lower>joint),
            "frozen_null_excluded_after_pads":bool(sing["frozen"]["distance"]>fixed),
            "C_lower_min_eigenvalue":eigvalsh(cm)[0],"layout_ratio_upper":layout,
            "C_lower":cm.tolist(),"C_upper":cp.tolist(),"K_upper":kp.tolist(),
            "directions":rays,"all_explained_lower":gain}

def summarize(side):
    resp,grams,moments=observations(side)
    S,_=wrap(side)
    circ=4*side**3*(S(282)+S(288))
    primitive=2e-9+circ
    q=np.sum(abs(Q))
    pads=(primitive*np.array([1,q,q*q]),2e-12+8*side**3*S(288),2e-12+8*side**2*S(288))
    means=[as_matrix(x.mean(axis=0)) for x in grams]
    widths=[as_matrix(T*x.std(axis=0,ddof=1)/sqrt(N)+p) for x,p in zip(grams,pads)]
    mu=resp.mean(axis=0)
    cov=np.cov(resp,rowvar=False)/N
    sing=singular(mu,cov,means,widths,side)
    return {"radius_3d":radius(3),"radius_6d":radius(6),"student":T,
            "thermal_primitive":circ,"primitive":primitive,"lag_means":moments.mean(axis=0).tolist(),
            "response_work":mu.reshape(3,2).tolist(),"covariance_of_mean":cov.tolist(),
            "cold_hot":[resp[k::2].mean(axis=0).reshape(3,2).tolist() for k in (0,1)],
            "gram_means_A_C_K":[g.tolist() for g in means],
            "gram_widths_A_C_K":[g.tolist() for g in widths],
            "singular":sing,"ends":{str(ell):endpoints(side,ell,mu,cov,means,widths,primitive,sing)
                                    for ell in (96,144)}}

def audit_exact(side,data):
    """Rational checks on the reported binary sample moments and outward margins."""
    F=Fraction
    def sqrt_up(x):
        return R(inherited.sqrt_upper(F(x)))
    h,r,z,y=((8,R(".420"),R(".898"),R(".804")) if side==4
             else (6,R(".256"),R(".797"),R(".699")))
    S=lambda n:r**(n//h)*z**(n%h)
    mu=exact_matrix(data["response_work"]).reshape(6,1)
    cov=exact_matrix(data["covariance_of_mean"])
    A,C,K=map(exact_matrix,data["gram_means_A_C_K"])
    wa,wc,wk=[exact_matrix(g)+sp.ones(len(g))*R("1e-16") for g in data["gram_widths_A_C_K"]]
    prim=R("2e-9")+4*side**3*(S(282)+S(288))
    sup=2*sqrt_up(side**3)
    cplus=C+sp.diag(*list(wc*sp.ones(3,1)))
    kplus=K+sp.diag(*list(wk*sp.ones(3,1)))
    t=R(SPEC["slope"][str(side)])
    for tag,obj in data["ends"].items():
        ell=int(tag)
        def end(norm2,cap):
            return sqrt_up(4*y**(2*ell)*norm2+2*cap**2*(z**(2*ell)*S(2*ell)+S(4*ell)))
        de=[end(C[i,i]+wc[i,i],sup) for i in range(3)]
        an=[A[i,i]+wa[i,i] for i in range(2)]
        fe=[end(an[0],sup),end((sqrt_up(an[1])+sqrt_up(an[0])/256)**2,sup*R(75,64))]
        pads=sp.Matrix(3,2,lambda i,j:de[i]*fe[j]+prim*[1,R(75,64)][j])
        cmin=C-sp.diag(*list(wc*sp.ones(3,1)))-sp.eye(3)*sum(q*q for q in de)
        if obj["layout_ratio_upper"] is not None:
            assert positive(cmin) and positive(R(str(obj["layout_ratio_upper"]))*cmin-kplus)
        for d,B,u in ((6,sp.eye(6),pads.reshape(6,1)),
                      (3,sp.kronecker_product(sp.eye(3),sp.Matrix([[t,1]])),pads*sp.Matrix([t,1]))):
            inv=(B*cov*B.T).inv()
            limit=R(obj[f"radius_{d}d_with_pads"])+R("1e-10")-R(str(radius(d)))
            for signs in product([-1,1],repeat=d):
                v=sp.diag(*signs)*u
                assert (v.T*inv*v)[0]<limit**2
        for name,v,w,p in (("PM",[1,0],[1,0],6),("fstar",[R(1,256),1],[0,1],6),
                             ("frozen",[t,1],[t-R(1,256),1],3)):
            item=obj["directions"][name]
            ray=sp.Matrix([R(str(x)) for x in item["ray"]])
            vec=sp.Matrix(v)
            total=sp.Matrix(w)
            hh=(ray*vec.T).reshape(6,1)
            bound=((hh.T*mu)[0]-R(str(radius(p)))*sqrt_up((hh.T*cov*hh)[0])
                   -(ray.applyfunc(abs).T*pads*vec.applyfunc(abs))[0]-R("5e-16"))
            source=(total.T*A*total+total.applyfunc(abs).T*wa*total.applyfunc(abs))[0]
            gain=max(0,bound)**2/(source*(ray.T*cplus*ray)[0])
            assert source>0 and gain>=R(item["explained_lower"])
            if obj["directions"][name]["explained_lower"]>0:
                assert bound>0

def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a: compare(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for u,v in zip(a,b): compare(u,v)
    elif isinstance(a,(str,bool)) or a is None: assert a==b
    else: np.testing.assert_allclose(a,b,rtol=1e-7,atol=1e-21)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save",action="store_true",help="create a new report, never overwrite")
    args=parser.parse_args()
    if not __debug__: raise RuntimeError("enable Python assertions")
    frozen()
    data={str(side):summarize(side) for side in (4,6)}
    for side,d in data.items(): audit_exact(int(side),d)
    if args.save:
        with (HERE/"report.json").open("x") as out:
            json.dump(data,out,indent=2,allow_nan=False)
            out.write("\n")
    else:
        for line in (HERE/"outputs.sha256").read_text().splitlines():
            digest,name=line.split("  ",1)
            assert sha256((HERE/name).read_bytes()).hexdigest()==digest,name
        compare(data,json.loads((HERE/"report.json").read_bytes()))
    for side,d in data.items():
        e=d["ends"]["96"]
        print(side,"frozen distance and padded radius",d["singular"]["frozen"]["distance"],e["radius_3d_with_pads"],
              "rank-one distance range and padded radius",d["singular"]["nearest"]["radius_range"],e["radius_6d_with_pads"],
              "layout upper",e["layout_ratio_upper"])
        print("explained fractions", {k:x["explained_lower"] for k,x in e["directions"].items()})
        print("joint witnesses", {k:row["gram_witness"] for k,row in d["singular"].items()})

if __name__=="__main__":
    main()
