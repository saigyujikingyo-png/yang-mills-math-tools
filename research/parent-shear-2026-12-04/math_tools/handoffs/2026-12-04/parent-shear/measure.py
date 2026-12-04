"""The fixed mother, the two signed time columns, and the separate four-box price."""
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh
from scipy.stats import t

HERE=Path(__file__).resolve().parent
Q=F(1,32)
PAD=F(1,10**9)


def mul(a,b):
    x=[u*v for u,v in product(a,b)]
    return min(x),max(x)


def neg(a):
    return -a[1],-a[0]


def sub(a,b):
    return a[0]-b[1],a[1]-b[0]


def point(x):
    return x,x


def square_lower(a):
    return max(F(),a[0],-a[1])**2


def adj(x):
    return [[x[1][1],neg(x[0][1])],[neg(x[1][0]),x[0][0]]]


def lower(C,W,D):
    det=sub(mul(C[0][0],C[1][1]),mul(C[0][1],C[1][0]))
    ad,aw=adj(D),adj(W)
    upper=F()
    for i,j,k,l in product(range(2),repeat=4):
        upper+=mul(mul(ad[i][j],C[k][j]),mul(aw[k][l],C[l][i]))[1]
    value=square_lower(det)/upper if square_lower(det)>0 else F()
    assert not value or (upper>0 and value>0)
    return {"eta":float(value),"hT_eta_over_R2":float(2*value),
            "determinant":list(map(float,det)),"adjugate_trace_upper":float(upper)}


def critical(tail,dof=31):
    return F(ceil(t.isf(tail,dof)*10**12),10**12)


def estimate(values,k):
    n=len(values)
    mean=sum(values,F())/n
    variance=sum(((x-mean)**2 for x in values),F())/(n*(n-1))
    scale=10**23
    root=isqrt(variance.numerator*scale**2//variance.denominator)
    se=F(root+(root*root*variance.denominator!=variance.numerator*scale**2),scale)
    return mean,se,(mean-k*se-PAD,mean+k*se+PAD)


def record(row):
    mean,se,interval=row
    return {"mean":float(mean),"se":float(se),"interval":list(map(float,interval))}


def raw_chains(data):
    return [[sum(map(F.from_float,col),F())/len(col) for col in frames.T] for frames in data]


def matrix_form(row):
    d1=row[6];dm=(row[7]+row[8])/2;d2=row[9]
    return [row[0],row[1],row[2],row[3]-Q*row[2],row[4],row[5]-Q*row[4],
            d1,dm-Q*d1,d2-2*Q*dm+Q**2*d1]


def assemble(e):
    return [[e[2],e[3]],[e[4],e[5]]],[[e[0],e[1]],[e[1],e[0]]],[[e[6],e[7]],[e[7],e[8]]]


def point_direction(means):
    c,w,d=[np.array(x,dtype=float) for x in assemble(means)]
    info=c.T@np.linalg.solve(w,c)
    if np.linalg.eigvalsh(d)[0]<=0:
        return {"mother_point_positive_definite":False}
    vals,vec=eigh(info,d)
    weak=vec[:,0]
    # Back-transform to the original m1,m2 coefficients; scale is immaterial.
    coeff=[float(weak[0]/weak[1]-float(Q)),1.] if abs(weak[1])>1e-14 else [1.,0.]
    return dict(mother_point_positive_definite=True,ratios=vals.tolist(),weak_original=coeff,
                mother_eigenvalues=np.linalg.eigvalsh(d).tolist())


def parent_report(mode="parent"):
    count,frames,sides=(32,24,(4,6)) if mode=="parent" else (64,40,(4,))
    k=critical(.05/(18*len(sides)),count-1)
    with np.load(HERE/(mode+".npz"),allow_pickle=False) as ar:data=ar["frames"]
    assert data.shape==(len(sides),count,frames,34) and np.isfinite(data).all()
    assert len({tuple(p) for p in data[...,32:].reshape(-1,2)})==len(sides)*frames*count
    out={}
    for side,box in zip(sides,data,strict=True):
        raw=raw_chains(box)
        transformed=list(zip(*(matrix_form(row) for row in raw),strict=True))
        est=[estimate(v,k) for v in transformed]
        c,w,d=assemble([r[2] for r in est])
        # Unshifted, old numerator, same-event elementary upper for the mother.
        upper=2*w[0][0][1]
        cap=[[point(upper),point(-upper*Q)],[point(-upper*Q),point(upper*(1+Q**2))]]
        test=lower(c,w,d)
        values=np.array(transformed,dtype=float)
        raw_matrix=np.array(raw,dtype=float)
        out[str(side)]={"witness":test,"simple_cap":lower(c,w,cap),"marginals":[record(r) for r in est],
                        "covariance_of_mean":(np.cov(values)/count).tolist(),
                        "hot_minus_cold":(values[:,1::2].mean(1)-values[:,::2].mean(1)).tolist(),
                        "uncorrected_means":raw_matrix.mean(0)[:32].tolist(),
                        "point_direction":point_direction([r[0] for r in est])}
    return dict(critical=float(k),marginal_names=["W0","Wx","C11","C12-qC11","C21","C22-qC21",
                           "D11","D12-qD11","D22-2qD12+q²D11"],boxes=out)


def inherited():
    old=json.loads((HERE.parent/"reflection-innovation/direct-report.json").read_text())
    out={}
    for side,row in old["boxes"].items():
        e=[(F.from_float(a),F.from_float(b)) for a,b in zip(row["lo"],row["hi"],strict=True)]
        w=[[e[0],e[1]],[e[1],e[0]]];c=[[e[2],e[9]],[e[4],e[10]]]
        bound=2*e[0][1]
        d=[[point(bound),point(-Q*bound)],[point(-Q*bound),point((1+Q**2)*bound)]]
        out[side]=lower(c,w,d)
    return out


def price_report():
    with np.load(HERE/"price.npz",allow_pickle=False) as archive:
        data=archive["frames"]
    assert data.shape==(1,32,16,12,40) and np.isfinite(data).all()
    raw=data[0];keys=raw[:,:,0,6:8]
    assert np.all(raw[...,6:8]==keys[:,:,None,:]) and len(set(map(tuple,keys.reshape(-1,2))))==512
    chain,frame,cut=np.indices((32,16,12))
    np.testing.assert_array_equal(raw[...,4],(chain+frame)%24+24*cut)
    np.testing.assert_array_equal(raw[...,5],(chain+frame+cut%6)%4)
    k=critical(.05/6)
    # Exact branch and space accounting from binary64 observations viewed as rationals.
    chainrows=[];same=[];depths=[]
    for group in raw:
        per_cut=[];diag=[];times=[]
        for row in group.reshape(-1,40):
            u,ui,_,gi=map(F.from_float,map(float,row[:4]))
            branches=[[F.from_float(float(row[8+4*b+j])) for j in range(4)] for b in range(8)]
            means=[sum(x)/4 for x in branches]
            self_sum=sum(z*z for z in means)
            per_cut.append((u*u,ui*gi,(sum(means)**2-self_sum)/56))
            diag.append(self_sum/8)
            times.append([float((sum(y)**2-sum(v*v for v in y))/56) for y in zip(*branches,strict=True)])
        chainrows.append([sum(x)/len(per_cut) for x in zip(*per_cut,strict=True)])
        same.append(sum(diag)/len(diag));depths.append(np.mean(times,axis=0))
    est=[estimate(x,k) for x in zip(*chainrows,strict=True)]
    w,c,u=(v[2] for v in est)
    lo=square_lower(c)/w[1];hi=u[1]
    assert 0<=lo<=hi
    thresholds=(F(88717,10**10),F(57183,10**10))
    old=json.loads((HERE.parent/"innovation36-measure/report.json").read_text())["boxes"]["4"]
    verdict=[]
    for label,tau in zip(("mirror","svd"),thresholds,strict=True):
        ref=old["weak"][label]["transverse_P"]
        derived=square_lower([F.from_float(v) for v in ref["C"]])/F.from_float(ref["D_upper"])
        assert tau<=derived<tau+F(1,10**10)
        mirror=old["rows"]["new_P_single_mirror_66"]["endpoints"]
        assert F.from_float(mirror[0])>tau
        verdict.append(dict(source=label,threshold=float(tau),upstream_ratio=float(derived),
                            result="below" if hi<tau else ("excluded" if lo>=tau else "undecided"),
                            original_mirror_lower=mirror[0]))
    return dict(critical=float(k),H=[float(lo),float(hi)],rows=[record(v) for v in est],
                self_product=record(estimate(same,k)),depth_means=np.mean(depths,axis=0).tolist(),
                covariance_of_mean=(np.cov(np.array(chainrows,dtype=float).T)/32).tolist(),
                verdict=verdict)


def report():
    return {"parent":parent_report(),"confirm":parent_report("confirm"),
            "old_event_mother":inherited(),"price":price_report()}


if __name__=="__main__":
    print(json.dumps(report(),indent=2,allow_nan=False))
