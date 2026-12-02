"""Direct Haar integral and exact Gram matrix for small stored Wilson-source mixtures."""

import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.integrate import quad
from scipy.special import ive

if __package__:
    from .mixed_paired_plaquette_projection import multiply, adjoint
    from .mixed_paired_spatial_affinity import rule
else:
    from mixed_paired_plaquette_projection import multiply, adjoint
    from mixed_paired_spatial_affinity import rule


HERE = Path(__file__).resolve().parent
SIDE = 12
BETA = 2.299188
STEPS = (0,256,512,768)
GRIDS = ((20,40), (36,72), (64,128))


def logz(s):
    s = np.asarray(s, dtype=float)
    safe = np.where(s==0, 1., s)
    return np.where(s==0, 0., np.log(2*ive(1,safe)/safe)+safe)


def gram(h, g, b, lam):
    """Integral R_h R_g/(lambda R_b) as a matrix over the sources of two libraries."""
    s = np.linalg.norm(h[:,None,:]+g[None,:,:]-b, axis=-1)
    return np.exp(logz(np.linalg.norm(b))-np.log(lam)+logz(s)
                  -logz(np.linalg.norm(h,axis=1))[:,None]-logz(np.linalg.norm(g,axis=1))[None,:])


def one_source_tail(h,b,lam,power):
    """Integral of L (1 - sqrt(R_h/L))_+^power by a one-dimensional positive integral."""
    d=h-b
    radius=np.linalg.norm(d)
    blog=float(logz(np.linalg.norm(b)))
    cut=float(np.log(lam)+logz(np.linalg.norm(h))-blog)
    if radius < 1e-14:
        return lam*max(0.,1-1/math.sqrt(lam))**power
    if cut<=-radius:
        return 0.
    axis=d/radius
    parallel=float(b@axis)
    perpendicular=np.linalg.norm(b-parallel*axis)
    start=math.acos(min(1.,cut/radius))
    def integrand(angle):
        sin,cos=math.sin(angle),math.cos(angle)
        arg=perpendicular*sin
        sinhc=1. if arg<1e-12 else math.sinh(arg)/arg
        deficit=-math.expm1(.5*(radius*cos-cut))
        return math.exp(parallel*cos-blog)*sin*sin*sinhc*max(0.,deficit)**power
    value,_=quad(integrand,start,math.pi,epsabs=2e-14,epsrel=2e-13)
    return 2*lam*value/math.pi


def negative_moment_tail(h,b,lam,exponent):
    a=exponent
    constant=(a/(a+2))**(2*a)*(2/(a+2))**4
    log_moment=(a*logz(np.linalg.norm(h))+logz(np.linalg.norm((1+a)*b-a*h))
                -(1+a)*logz(np.linalg.norm(b)))
    return float(lam**(1+a)*constant*np.exp(log_moment))


def endpoint_covariance_test(src,b):
    gram_matrix=gram(src.reshape(8,4),src.reshape(8,4),b,1.)
    means=gram_matrix.reshape(2,4,2,4).mean(axis=(1,3))
    a=np.array([.8,.2])
    r=np.array([.25,.75])
    diagonal=means.diagonal()
    costs=diagonal[:,None]+diagonal[None,:]-2*means
    var_a=a@diagonal-a@means@a
    var_r=r@diagonal-r@means@r
    shift=(a-r)@means@(a-r)
    actual=a@costs@r
    assert abs(actual-var_a-var_r-shift)<4e-13 and shift>1e-8
    return dict(posterior=a.tolist(),prior=r.tolist(),A=float(actual),
                var_posterior=float(var_a),var_prior=float(var_r),
                squared_difference_of_means=float(shift))


def shift(s, d, step):
    stride=SIDE**d
    v=s//stride%SIDE
    return s+(((v+step)%SIDE)-v)*stride


def tree(s,d):
    x,y,z=s%SIDE,s//SIDE%SIDE,s//SIDE**2
    return ((d==0 and x!=SIDE-1) or (d==1 and x==0 and y!=SIDE-1)
            or (d==2 and x==y==0 and z!=SIDE-1))


def magnetic_reference(field, rank, e):
    edges=[(s,d) for s in range(SIDE**3) for d in range(3)]
    chords=[ed for ed in edges if not tree(*ed)]
    assert chords[rank]==e
    known={ed for ed in edges if tree(*ed)} | set(chords[:rank])
    s,d=e
    candidates=[]
    for nu in range(3):
        if nu==d:
            continue
        sn,sd,sminus=shift(s,nu,1),shift(s,d,1),shift(s,nu,-1)
        paths=[[(s,nu,1),(sn,d,1),(sd,nu,-1)],
               [(sminus,nu,-1),(sminus,d,1),(shift(sminus,d,1),nu,1)]]
        candidates.extend(path for path in paths if all((u,v) in known for u,v,_ in path))
    def parallel(path):
        result=np.array([1.,0.,0.,0.])
        for site,axis,sign in path:
            edge=field[site,axis]
            result=multiply(result, edge if sign==1 else adjoint(edge))
        return result
    b=sum((BETA*parallel(path) for path in candidates),np.zeros(4))
    return b, candidates


def read_fixed_sources(root):
    raw=HERE/"mixed_paired_spatial_affinity_data"/f"root{root:02d}.csv.gz"
    anchor=HERE/"mixed_paired_fixed_anchor_probe_data"/f"root{root:02d}.f64"
    with gzip.open(raw,"rt") as f:
        rows=np.loadtxt(f,delimiter=",",skiprows=1)
    labels=np.indices((2,2,2,1024)).reshape(4,-1).T
    assert np.array_equal(labels,rows[:,4:8])
    fields=rows[:,8:].reshape(2,2,2,1024,4)
    e=int(rows[0,2]),int(rows[0,3])-1
    rank=int(rows[0,1])
    y=0
    fixed=np.fromfile(anchor,"<f8").reshape(2,2,SIDE**3,3,4)[y,1]
    b,paths=magnetic_reference(fixed,rank,e)
    src=fields[y,:,0][:,STEPS,:].copy()
    remaining=BETA*(6-len(paths))
    assert np.linalg.norm(src-b,axis=-1).max() <= remaining+2e-12
    return src,b,dict(root=root,rank=rank,target_site=e[0],direction=e[1]+1,y=y,clone=0,
                      steps=STEPS,known_staples=paths,remaining_source_radius=remaining,
                      source_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                      original_anchor_sha256=hashlib.sha256(anchor.read_bytes()).hexdigest())


def moments(src,b,lam,grid):
    u,wt=rule(*grid)
    joined=src.reshape(-1,4)
    logs=logz(np.linalg.norm(joined,axis=1))[:,None]
    source_min=np.zeros(4)
    accum=np.zeros(11)
    matrix=np.zeros((8,8))
    # Bound each library relative to the strip's known magnetic density on a cap.
    dmax=np.max(np.linalg.norm(src-b,axis=-1),axis=1)
    for start in range(0,len(wt),8192):
        uu=u[start:start+8192]
        w=wt[start:start+8192]
        rs=np.exp(joined@uu.T-logs)
        p,q=rs.reshape(2,4,-1).mean(axis=1)
        ell=lam*np.exp(uu@b-logz(np.linalg.norm(b)))
        rp,rq=[np.maximum(np.sqrt(ell)-np.sqrt(v),0.) for v in (p,q)]
        square=(np.sqrt(p)-np.sqrt(q))**2
        innovation=(p-q)**2/ell
        tail=(rp-rq)**2
        tail_high=(rp**2-rq**2)**2/ell
        side2,side4=rp**2+rq**2,(rp**4+rq**4)/ell
        raw_tail=np.maximum(np.sqrt(ell)[None,:]-np.sqrt(rs),0.)
        row_tails=raw_tail.reshape(2,4,-1)
        library2=(row_tails**2).mean(axis=1).sum(axis=0)
        library4=(row_tails**4).mean(axis=1).sum(axis=0)/ell
        sharp=(np.abs(p-q)+np.abs(rp**2-rq**2))/(2*np.sqrt(ell))
        assert np.min(sharp-np.sqrt(square)) >= -1e-12
        measured=np.vstack([.5*square,innovation,tail,side2,tail_high,side4,library2,library4,
                            (p<ell)|(q<ell),p,q])
        accum+=measured@w
        matrix+=(rs*(w/ell))@rs.T
        if grid==GRIDS[0]:
            # A deterministic witness of an open cap where the signed tail is nonzero.
            score=(rp-rq)**2
            i=int(np.argmax(score))
            if score[i]>source_min[0]:
                small,big=sorted((0,1),key=lambda j: (p,q)[j][i])
                x=(p,q)[small][i]/ell[i]
                y=(p,q)[big][i]/ell[i]
                if x<min(1.,y):
                    dist=min(.1, -math.log(x)/(2*max(dmax[small],1e-20)),
                              math.log(y/x)/(2*max(dmax.sum(),1e-20)))
                    upper_x=x*math.exp(dist*dmax[small])
                    lower_y=y*math.exp(-dist*dmax[big])
                    diff=(max(0.,1-math.sqrt(upper_x))-max(0.,1-math.sqrt(lower_y)))
                    cap=(dist-math.sin(2*dist)/2)/math.pi
                    lower_bound=cap*ell[i]*math.exp(-np.linalg.norm(b)*dist)*diff**2
                    source_min=np.array([score[i],dist,lower_bound,diff])
    h,A,B,T2,B2,T4,J2,J4,fraction,mp,mq=accum
    assert max(abs(mp-1),abs(mq-1))<5e-9
    assert min(T2-B,4*B-B2,T4-B2,T2-T4,J2-T2,J4-T4)>-1e-10
    exact=gram(joined,joined,b,lam)
    coeff=np.r_[np.full(4,.25),np.full(4,-.25)]
    a=float(coeff@exact@coeff)
    assert abs(a-A)<3e-7*max(1,a)
    psd_error=np.linalg.eigvalsh(exact).min()
    assert psd_error>=-1e-11*np.max(exact)
    row=dict(H2=h,A_gram=a,A_quadrature=A,max_gram_relative_error=float(np.max(abs(matrix/exact-1))),
             B=B,T2=T2,B2=B2,T4=T4,J2_single=J2,J4_single=J4,
             haar_fraction_either_below=fraction,naive_without_tail=a/8,
             original_with_B=.5*(.5*math.sqrt(a)+math.sqrt(B))**2,
             original_with_T2=.5*(.5*math.sqrt(a)+math.sqrt(T2))**2,
             sharpened_with_B2=(math.sqrt(a)+math.sqrt(B2))**2/8,
             sharpened_with_T4=(math.sqrt(a)+math.sqrt(T4))**2/8,
             sharpened_with_J4=(math.sqrt(a)+math.sqrt(J4))**2/8)
    if grid==GRIDS[0]:
        row["cap_radius"]=source_min[1]
        row["cap_B_lower"]=source_min[2]
    return row


def rare_example(eps):
    p=np.array([eps,2-eps])
    q=np.array([2*eps,2-2*eps])
    r=np.maximum(0.,1-np.sqrt(p))
    s=np.maximum(0.,1-np.sqrt(q))
    A=np.mean((p-q)**2)
    H2=np.mean((np.sqrt(p)-np.sqrt(q))**2)/2
    B=np.mean((r-s)**2)
    B2=np.mean((r**2-s**2)**2)
    assert H2>A/8 and H2<=(math.sqrt(A)+math.sqrt(B2))**2/8
    return dict(H2=float(H2),no_tail=float(A/8),B=float(B),B2=float(B2),
                ratio_to_no_tail=float(H2/(A/8)))


def concentrated_su2(radius):
    eps=1/radius
    z1log=float(logz(1.))
    bulk_log=float(logz(radius))
    def integrand(theta):
        x=math.cos(theta)
        f,g=math.exp(x-z1log),math.exp(-x-z1log)
        base=(1-eps)*math.exp(radius*x-bulk_log)
        s=math.sqrt(base+eps*f)+math.sqrt(base+eps*g)
        return math.sin(theta)**2*(eps*(f-g)/s)**2/math.pi
    h2,err=quad(integrand,0,math.pi,epsabs=2e-16,epsrel=1e-11,limit=200)
    A=2*eps**2*math.expm1(float(logz(2.)))*math.exp(-2*z1log)
    limit=-math.expm1(-z1log)
    assert h2>A/8 and h2/eps<=limit+1e-12
    return dict(radius=radius,epsilon=eps,H2=h2,A=A,ratio_to_A_over_8=8*h2/A,
                H2_over_epsilon=h2/eps,limiting_H2_over_epsilon=limit,
                quadrature_reported_absolute_error=err)


def run():
    rows=[]
    for root in (0,1):
        src,mag,meta=read_fixed_sources(root)
        test={}
        for ref,b in (("Haar",np.zeros(4)),("known_magnetic",mag)):
            for lam in (.25,1.,4.):
                values=[moments(src,b,lam,grid) for grid in GRIDS]
                result=values[-1]
                result["cap_B_lower"]=values[0]["cap_B_lower"]
                result["cap_radius"]=values[0]["cap_radius"]
                result["grid_last_change"]={key:abs(values[-1][key]-values[-2][key])
                                             for key in ("H2","B","T2","B2","T4","J2_single","J4_single")}
                assert result["cap_B_lower"]>0
                flat=src.reshape(8,4)
                for order in (2,4):
                    direct=sum(one_source_tail(h,b,lam,order) for h in flat)/4
                    key=f"J{order}_single"
                    result[f"{key}_1d"]=direct
                    assert abs(direct-result[key])<2e-5
                bounds=[sum(negative_moment_tail(h,b,lam,exponent) for h in flat)/4
                        for exponent in (.25,.5,1.,2.)]
                assert result["J4_single_1d"]<=min(bounds)+1e-12
                result["J4_negative_moment_bounds"]=dict(zip((".25",".5","1","2"),bounds))
                if lam==4. and ref=="known_magnetic":
                    assert result["naive_without_tail"]<result["H2"]
                test[f"{ref}_{lam}"]=result
        r=meta["remaining_source_radius"]
        rad=np.linalg.norm(mag)
        rows.append(dict(meta=meta,magnetic_source=mag.tolist(),magnetic_radius=rad,
                     uniform_no_tail_lambda=math.exp(-r+logz(rad)-logz(rad+r)),
                     endpoint_covariance_artificial_weights=endpoint_covariance_test(src,mag),
                     tests=test))
    return dict(finite_library_only=True,grids=GRIDS,roots=rows,
                positive_two_point={str(a):rare_example(a) for a in (1e-2,1e-3,1e-4)},
                concentrated_su2=[concentrated_su2(h) for h in (16,64,256,1024)])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=Path(__file__).with_suffix(".json"))
    args=parser.parse_args()
    data=run()
    args.output.write_text(json.dumps(data,indent=2)+"\n")
    for row in data["roots"]:
        print("root",row["meta"]["root"],"known",len(row["meta"]["known_staples"]))
        for key,v in row["tests"].items():
            print(key,*[f"{v[k]:.8g}" for k in ("H2","A_gram","B","T2","B2","T4","sharpened_with_T4","cap_B_lower")])
