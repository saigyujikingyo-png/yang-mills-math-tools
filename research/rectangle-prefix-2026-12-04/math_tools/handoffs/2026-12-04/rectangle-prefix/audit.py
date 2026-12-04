"""Frozen finite-circle two-direction prefix tests, preserving all cross covariances."""
import json
from math import isqrt,sqrt
from fractions import Fraction as F
import numpy as np
from scipy.stats import t as student
from read import HERE,data,check_geometry
def sym(v):
    a,b,c=np.moveaxis(np.asarray(v),-1,0)
    return np.stack((np.stack((a,b),-1),np.stack((b,c),-1)),-2)
def three(g):
    return np.stack((g[...,0,0],g[...,0,1],g[...,1,1]),-1)
def estimates(group):
    side,batch=group['side'],group['batch']
    check_geometry(side)
    moment,raw=data(batch,side)
    field=np.array([r['frame_mean'] for r in group['rows']])
    assert np.max(np.abs(field[:,6:]-raw[:,[0,1,2,0],[0,0,0,1]]))<2e-13
    count=len(moment);vol=side**3
    co=moment[:,1:3,:2].transpose(0,2,1)/sqrt(vol)
    target=sym(moment[:,[2,3,4],0])
    whole=sym(raw[:,0])
    W=sym(field[:,:3]);H=sym(field[:,3:6])
    alpha=(244 if side==4 else 232)/4096
    direction=np.array([-alpha,1.])
    D=direction@target@direction
    C=co@direction
    rows=[]
    for b in (np.array([1.,0.]),np.array([0.,1.]),np.array([-17/16,1.])):
        z=C@b;v=b@H@b
        def value(z,d,v):
            n=len(z)
            # Unbiased over distinct equilibrated chains, including signed products.
            return ((sum(z)**2-z@z)-(sum(d)*sum(v)-d@v))/(n*(n-1))
        gate=value(z,D,v)
        deletes=np.array([value(np.delete(z,i),np.delete(D,i),np.delete(v,i)) for i in range(count)])
        samples=np.column_stack((z,D,v,b@W@b))
        rows.append(dict(probe=b.tolist(),means_C_D_H_W=samples.mean(0).tolist(),
                         covariance_of_means=(np.cov(samples,rowvar=False)/count).tolist(),
                         unbiased_gate=float(gate),jackknife_SE=float(deletes.std(ddof=1)*(count-1)/sqrt(count))))
    # Reuse a fixed congruence for all archives; test H - the source-available global cost/V.
    transform=np.array([[1.,0.],[-17/16,1.]])
    sep=H-whole/vol
    entries=three(transform@sep@transform.T)
    mean=entries.mean(0);se=entries.std(0,ddof=1)/sqrt(count)
    k=4.5 if count>=32 else 7.
    rad=k*se+1e-9
    lo=mean-rad;hi=mean+rad
    det=lo[0]*lo[2]-max(abs(lo[1]),abs(hi[1]))**2
    assert min(np.linalg.eigvalsh(H.mean(0)))>0
    PSD=bool(lo[0]>0 and lo[2]>0 and det>0)
    # Independent outward bounds on the exact binary archive, preserving congruence and signs.
    native=[]
    for f,obs in zip(field,raw,strict=True):
        a,b,c=[F.from_float(float(f[j+3]))-F.from_float(float(obs[0,j]))/vol for j in range(3)]
        t=F(17,16)
        native.append((a,b-t*a,c-2*t*b+t*t*a))
    lower=[];upper=[]
    for values in zip(*native):
        mu=sum(values)/count
        var=sum((a-mu)**2 for a in values)/(count*(count-1))
        scale=10**18
        standard=F(isqrt(var.numerator*scale**2//var.denominator)+1,scale)
        radius=F(k)*standard+F(1,10**9)
        lower.append(mu-radius);upper.append(mu+radius)
    raw_det=lower[0]*lower[2]-max(abs(upper[1]),abs(lower[1]))**2
    assert PSD==(lower[0]>0 and lower[2]>0 and raw_det>0)
    lo=np.array(list(map(float,lower)));hi=np.array(list(map(float,upper)));det=float(raw_det)
    # Three further H entries on the same frames give a simultaneous, data-dependent upper
    # multiplier for ALL trial coefficients. Scan only after enclosing both matrices.
    hrows=[]
    t=F(17,16)
    for f in field:
        a,b,c=[F.from_float(float(q)) for q in f[3:6]]
        hrows.append((a,b-t*a,c-2*t*b+t*t*a))
    hl=[];hu=[]
    for values in zip(*hrows):
        mu=sum(values)/count
        var=sum((a-mu)**2 for a in values)/(count*(count-1))
        scale=10**18
        rad=F(k)*F(isqrt(var.numerator*scale**2//var.denominator)+1,scale)+F(1,10**9)
        hl.append(mu-rad);hu.append(mu+rad)
    ratio=F(1)
    for milli in range(1001):
        candidate=F(milli,1000);sub=1-candidate
        a,b,c=[u-sub*v for u,v in zip(lower,hu)]
        b_hi=upper[1]-sub*hl[1]
        if a>0 and c>0 and a*c>max(abs(b),abs(b_hi))**2:
            ratio=candidate
            break
    native_eigs=np.linalg.eigvalsh(sep.mean(0))
    mats=np.column_stack((co.reshape(count,4),three(target),three(W),three(H),three(whole)))
    return dict(batch=batch,side=side,period=224 if batch=='hold' else 288,alpha=alpha,chains=count,
                matrices=dict(C=co.mean(0).tolist(),D=target.mean(0).tolist(),W=W.mean(0).tolist(),H=H.mean(0).tolist(),
                              global_shear_W=whole.mean(0).tolist()),
                covariance_order='C11,C12,C21,C22,D11,D12,D22,W11,W12,W22,H11,H12,H22,G11,G12,G22',
                matrix_mean_covariance=(np.cov(mats,rowvar=False)/count).tolist(),slow_direction=rows,
                field_anchor_max=float(np.max(np.abs(field[:,6:]-raw[:,[0,1,2,0],[0,0,0,1]]))),
                all_shear_screen=dict(positive=PSD,congruent_lower=lo.tolist(),congruent_upper=hi.tolist(),
                        all_trial_ratio_upper=float(ratio),six_row_failure_upper=float(12*student.sf(k,count-1)),
                        two_by_two_determinant_lower=float(det),point_eigenvalues=native_eigs.tolist(),
                        working_failure_upper=float(6*student.sf(k,count-1)),SE_multiplier=k))
if __name__=='__main__':
    groups=json.loads((HERE/'chains.json').read_text())
    print(json.dumps([estimates(group) for group in groups],indent=2,allow_nan=False))
