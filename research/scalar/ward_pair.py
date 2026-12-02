"""Zero-momentum calibration and rank-one tests using independent chain means."""

import csv
import math

import numpy as np

from scalar.matched_sample import ROOT, chain_means
from scalar.periodic_sample import interval, ratio_interval
from slabs.sample import save


def rank_determinant(samples):
    """Unbiased 2x2 determinant of expectations, with jackknife standard error."""
    def cross_chain(values):
        a,b,c=values.T
        n=len(a)
        return (a.sum()*c.sum()-a@c-b.sum()**2+b@b)/(n*(n-1))
    n=len(samples)
    estimate=cross_chain(samples)
    pseudovalues=[n*estimate-(n-1)*cross_chain(np.delete(samples,j,axis=0)) for j in range(n)]
    return interval(np.array(pseudovalues))


def calibrated_ratio(reference, signal, k_step):
    """Bonferroni-Fieller interval for R/step^2; the measurements can be correlated."""
    r0,l0,h0=ratio_interval(*reference.T,confidence=.975)
    rk,lk,hk=ratio_interval(*signal.T,confidence=.975)
    factor=3/(4*k_step**2)
    value=factor*(rk/r0-1) if r0 else np.nan
    if not np.all(np.isfinite([l0,h0,lk,hk])) or l0<=0<=h0:
        return value,np.nan,np.nan
    limits=[factor*(y/x-1) for x in (l0,h0) for y in (lk,hk)]
    return value,min(limits),max(limits)


def paired_errors(root):
    """Compare zero-mode noise at identical seeds and verify every nonzero-mode sample."""
    reports=[]
    for path in sorted((root/"balanced").rglob("nt*.csv")):
        relative=path.relative_to(root/"balanced")
        with path.open() as f, (root/relative).open() as other:
            new=list(csv.DictReader(f))
            old=list(csv.DictReader(other))
        fields=[k for k in old[0] if k.startswith("c") and k[1].isdigit()]
        if len(old)!=len(new) or any(any(a[k]!=b[k] for k in ["seed","block",*fields])
                                     for a,b in zip(old,new)):
            raise ValueError(f"Unpaired configurations in {relative}")
        for n in (1,2):
            for pair in ("aa","au","uu"):
                x=chain_means(old,[f"z{n}{pair}"])[:,0]
                y=chain_means(new,[f"z{n}{pair}"])[:,0]
                difference,lo,hi=interval(y-x)
                reports.append(dict(dataset=str(relative),n=n,pair=pair,se_before=x.std(ddof=1)/math.sqrt(len(x)),
                                    se_after=y.std(ddof=1)/math.sqrt(len(x)),mean_change=difference,
                                    change_lo=lo,change_hi=hi))
    return reports


def main():
    root=ROOT.parent/"ward-pair"
    output=[]
    for path in sorted(root.rglob("nt*.csv")):
        with path.open() as stream:
            rows=list(csv.DictReader(stream))
        meta={s:int(rows[0][s]) for s in ("nt","L","T","b")}
        reference=chain_means(rows,["z1aa","z1au"])
        k_step=2*math.pi*meta["b"]/meta["L"]
        for n in range(1,meta["T"]//(2*meta["b"])):
            zero=chain_means(rows,[f"z{n}{pair}" for pair in ("aa","au","uu")])
            signal=chain_means(rows,[f"c{n}{pair}" for pair in ("aa","au")])
            r0,l0,h0=ratio_interval(zero[:,0],zero[:,1])
            rk,lk,hk=ratio_interval(*signal.T)
            value,lo,hi=calibrated_ratio(reference,signal,k_step)
            det,dl,dh=rank_determinant(zero)
            record=dict(dataset=str(path.relative_to(root)),**meta,n=n,chains=len(zero),
                        r0=r0,r0_lo=l0,r0_hi=h0,rk=rk,rk_lo=lk,rk_hi=hk,
                        R_l2=value,R_lo=lo,R_hi=hi,det=det,det_lo=dl,det_hi=dh)
            for i,pair in enumerate(("aa","au","uu")):
                record["z"+pair],record["z"+pair+"_lo"],record["z"+pair+"_hi"]=interval(zero[:,i])
            a,b,c=zero.mean(axis=0)
            record["sample_coherence_sq"]=b**2/(a*c) if a*c else np.nan
            output.append(record)
            if n<=2:
                print(f'{record["dataset"]:23s} n={n} r0 {r0:.4f} [{l0:.4f},{h0:.4f}]'
                      f' R/ell^2 {value:.3f} [{lo:.3f},{hi:.3f}]'
                      f' det*1e12 {1e12*det:.3f} [{1e12*dl:.3f},{1e12*dh:.3f}]')
    save(root/"summary.csv",output)
    comparisons=paired_errors(root)
    if comparisons:
        save(root/"paired-errors.csv",comparisons)


if __name__=="__main__":
    main()
