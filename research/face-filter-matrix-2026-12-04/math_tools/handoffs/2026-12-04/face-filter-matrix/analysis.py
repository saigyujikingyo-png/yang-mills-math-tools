"""Simultaneous Wilson matrix enclosures. All moments use the same labelled chain and cut."""
import json
import numpy as np
from scipy.stats import t
from observables import HERE, SCALE, outer, sym, collect, fit

def tail(l, n):
    period,ratio,rem=(8,.420,.898) if l==4 else (6,.256,.797)
    return ratio**(n//period)*rem**(n%period)

def source_product(left,right):
    # Both side AND stream differ. Time reflecting and swapping streams preserves all four bilinears.
    a=outer(left[...,0,0,:],right[...,1,1,:])+outer(left[...,0,1,:],right[...,1,0,:])
    b=outer(left[...,1,0,:],right[...,0,1,:])+outer(left[...,1,1,:],right[...,0,0,:])
    return (a+b)/4

def moments(l,cohort,d,gamma):
    x,o,f,local,forks,idx=collect(l,cohort)
    ci,fr,cut,k=idx
    alpha=1/np.sqrt(l)
    y=(x-o[...,None]*gamma)@d
    u=y.mean(axis=-2)
    fs=2*l**1.5*np.array([1.,1.+11/64+1/256])
    ys=(np.array([2*l,l])+2*l*np.abs(gamma))@np.abs(d)
    sizes=np.r_[fs,ys]
    b=source_product(f,f)
    contact=outer(f.mean(axis=(-3,-2)),u)
    g=outer(y,y).mean(axis=-3)
    g0=outer(u,u)
    joints=forks.copy()
    joints[...,2:]=(forks[...,2:]-o[idx][...,None,None]*gamma)@d
    fork=sym(outer(joints[...,0,:],joints[...,1,:]))
    gain=2*alpha*sym(contact)-g0
    old_b=np.concatenate([f.mean(axis=(-3,-2))*o.mean(axis=-1)[...,None],
                          (y*o[...,None]).mean(axis=-2)],axis=-1)
    # Column order is always PM,f*, then the two readers.
    stats={"A":(b,outer(fs,fs)),"contact":(contact,outer(fs,ys)),"G":(g,outer(ys,ys)),
           "G0":(g0,outer(ys,ys)),"fork":(fork,outer(sizes,sizes)),
           "old_overlap":(old_b,2*l*sizes),"old_square":((o**2).mean(axis=-1),(2*l)**2)}
    if not np.array_equal(d,np.eye(2)):
        stats["triangle_gate"]=(gain,alpha*(outer(fs,ys)+outer(ys,fs))+outer(ys,ys))
        stats["zero_error"]=(alpha**2*b-gain,outer(alpha*fs+ys,alpha*fs+ys))
    lag=np.stack([outer(y,np.roll(y,-j,axis=-2)).mean(axis=-3) for j in range(l)],axis=-3)
    np.testing.assert_allclose(lag.mean(axis=-3),g0,atol=2e-14)
    np.testing.assert_allclose(source_product(f,local[...,0,:].mean(axis=-2)),alpha*b,atol=2e-14)
    # Descriptive only. These carry both time filters on each of the measured fundamental/quadratic faces.
    filtered={}
    for shape in (0,1):
        z=local[...,shape,:]
        lf=z.mean(axis=-2)
        filtered[str(shape)]=source_product(f,lf).mean(axis=(0,1,2)).tolist()
    chains={n:np.mean(v,axis=(1,2)) for n,(v,_) in stats.items()}
    return chains,{n:np.asarray(s) for n,(_,s) in stats.items()},lag.mean(axis=(0,1,2)),filtered,sizes

def mul_interval(x,y):
    values=[a*b for a in x for b in y]
    return min(values),max(values)

def bounds(z,ix):
    return z["lo"][ix],z["hi"][ix]

def eig_upper(lo,hi):
    mid=(lo+hi)/2
    return float(np.linalg.eigvalsh(sym(mid))[-1]+np.linalg.norm((hi-lo)/2,ord=2))

def matrix_consequences(rows,sizes,l):
    n=4
    a,c,g,u,bo,oo=[rows[k] for k in ("A","contact","G","fork","old_overlap","old_square")]
    olo,ohi=bounds(oo,())
    assert olo>0
    sl=np.zeros((n,n));sh=sl.copy()
    for i in range(n):
        for j in range(n):
            b=bounds(bo,i);d=bounds(bo,j)
            if i==j:
                p=0. if b[0]<=0<=b[1] else min(abs(b[0]),abs(b[1]))**2
                q=max(abs(b[0]),abs(b[1]))**2
            else:p,q=mul_interval(b,d)
            sl[i,j],sh[i,j]=mul_interval((p,q),(1/ohi,1/olo))
    caps=np.minimum(np.diag(u["hi"]),np.r_[np.diag(a["hi"]),np.diag(g["hi"])])
    rem=np.maximum(0,caps-np.diag(sl))
    # U-S is positive; using separately capped diagonals only for the elementary Cauchy intersection.
    raw_diag=np.maximum(0,np.diag(u["hi"])-np.diag(sl))
    rooted=np.sqrt(outer(raw_diag,raw_diag))
    pl=(u["lo"]+sl-rooted)/2
    ph=(u["hi"]+sh+rooted)/2
    pl=np.maximum(pl,sl-np.sqrt(outer(rem,rem)))
    ph=np.minimum(ph,sh+np.sqrt(outer(rem,rem)))
    np.fill_diagonal(pl,np.diag(sl))
    np.fill_diagonal(ph,caps)
    # Additional end slices change central-wave old Gram by a positive increment.
    ep=np.minimum(4*sizes*np.sqrt(tail(l,192)),np.sqrt(np.r_[np.diag(a["hi"]),np.diag(g["hi"])]))
    pl0=pl.copy();ph0=ph.copy()
    pl-=outer(ep,ep);ph+=outer(ep,ep)
    np.fill_diagonal(pl,np.diag(pl0))
    # On central readers the old-pinned fork fixes the far endpoints as well.
    ph[2,2]=min(ph[2,2],caps[2]);ph[3,3]=min(ph[3,3],caps[3])
    assert np.all(ph>=pl)
    rl=c["lo"]-ph[:2,2:];rh=c["hi"]-pl[:2,2:]
    kl=g["lo"]-ph[2:,2:];kh=g["hi"]-pl[2:,2:]
    np.fill_diagonal(kl,np.maximum(0,np.diag(kl)))
    kr=np.sqrt(outer(np.diag(kh),np.diag(kh)))
    kl=np.maximum(kl,-kr);kh=np.minimum(kh,kr)
    cs=np.sqrt(outer(np.diag(a["hi"]),np.diag(kh)))
    rl=np.maximum(rl,-cs);rh=np.minimum(rh,cs)
    assert np.all(rh>=rl) and np.all(kh>=kl)
    gap=np.maximum(0,np.maximum(rl,-rh))
    directional=(gap**2/(outer(np.diag(a["hi"]),np.diag(kh)))).max(axis=1)
    sv=max(0,float(np.linalg.svd((rl+rh)/2,compute_uv=False)[-1]-np.linalg.norm((rh-rl)/2,ord=2)))
    joint=sv**2/(eig_upper(a["lo"],a["hi"])*eig_upper(kl,kh))
    def pack(lo,hi):return {"lo":lo,"hi":hi}
    return {"one_old_word_lower":pack(sl,sh),"old_before_temporal_endpoints":pack(pl0,ph0),
            "old_with_endpoints":pack(pl,ph),"signed_residual":pack(rl,rh),"innovation_cost":pack(kl,kh),
            "individual_fraction_lower":directional,"all_complex_fraction_lower":joint,
            "weak_row_box_contains_zero":bool(np.all((rl[1]<=0)&(rh[1]>=0))),
            "post_endpoint_padding_entrywise":outer(ep,ep)}

def report(l):
    weights=json.loads((HERE/"weights.json").read_text())[str(l)]
    assert weights==fit(l)
    gamma=np.array(weights["gamma"]);d=np.array(weights["scaled_D"])/SCALE
    cases={name:moments(l,"confirm",matrix,gamma) for name,matrix in (("two_readers",np.eye(2)),("fitted",d))}
    # Counting even repeated symmetric coordinates is conservative.
    number=sum(val[0].size for chains,*rest in cases.values() for val in chains.values())
    critical=t.isf(.030/(2*number),31)
    out={"side":l,"joint_scalar_count":number,"t_multiplier":critical,
         "risk":{"independent_chain_work":.03,"old_same_box_purity":.015,"combined_box":.045},
         "coefficient_rows_are_readers":d,"old_tangent_coefficients":gamma}
    for name,(chains,sup,lags,filtered,sizes) in cases.items():
        rows={}
        for key,v in chains.items():
            assert v.shape[0]==32
            mid=v.mean(axis=0)
            se=v.std(axis=0,ddof=1)/np.sqrt(32)
            pad=sup[key]*(tail(l,270)+tail(l,288))+2e-12*(1+sup[key])
            width=critical*se+pad
            rows[key]={"mean":mid,"lo":mid-width,"hi":mid+width,"se":se,"pad":pad,
                       "cold_mean":v[::2].mean(axis=0),"hot_mean":v[1::2].mean(axis=0)}
        ret=matrix_consequences(rows,sizes,l)
        out[name]={"rows":rows,"population_bounds":ret,"translation_lag_means":lags,
                   "signed_filtered_face_contacts":filtered}
    return out

def jsonable(z):
    if isinstance(z,dict):return {k:jsonable(v) for k,v in z.items()}
    if isinstance(z,np.ndarray):return z.tolist()
    if isinstance(z,np.generic):return z.item()
    return z

def study():
    return jsonable({str(l):report(l) for l in (4,6)})

if __name__=="__main__":
    print(json.dumps(study(),indent=2,allow_nan=False))
