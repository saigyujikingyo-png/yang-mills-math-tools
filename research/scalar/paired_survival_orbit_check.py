"""Independent finite-state checks of source signs, the two-arm bound and path work."""
import csv
import gzip
from itertools import product
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import mean, stdev

import numpy as np


def path_work():
    # Three intermediate hidden states and two nonidentical interior reversible kernels.
    logw = np.array([[.1,-.7,.5],[-.2,.9,-.1]])
    kernel = np.zeros((6,6))
    for h,v in product(range(2),range(3)):
        k=1-h
        laws=[np.exp((1-s)*logw[h]+s*logw[k]) for s in (1/3,2/3)]
        transition=[]
        for i,p in enumerate(laws):
            rates=np.zeros((3,3))
            for a,b in product(range(3), repeat=2):
                if a!=b:
                    # The reverse protocol visits the same interior kernels backwards.
                    stage=i if h==0 else 1-i
                    proposal=(.2 if {a,b}=={0,1} else .35) if stage else .25
                    rates[a,b]=proposal*min(1,p[b]/p[a])
            rates+=np.diag(1-rates.sum(axis=1))
            transition.append(rates)
        for u,w in product(range(3),repeat=2):
            q=transition[0][v,u]*transition[1][u,w]
            work=sum((logw[k,t]-logw[h,t])/3 for t in (v,u,w))
            accepted=q*min(1,np.exp(work))
            kernel[3*h+v,3*k+w]+=accepted
            kernel[3*h+v,3*h+v]+=q-accepted
    pi=np.exp(logw).ravel()
    joint=pi[:,None]*kernel
    error=max(abs(joint-joint.T).max(),abs(kernel.sum(axis=1)-1).max())
    assert error<1e-13
    return float(error)


def ring():
    # Each point is (x,y,internal) with independent order-three spatial translations.
    coords=list(product(range(3),range(3),range(2)))
    def unit(ix,iy):
        return np.eye(18)[:,[coords.index(((x+ix)%3,(y+iy)%3,v)) for x,y,v in coords]]
    elements=[unit(x,y) for x,y in product(range(3),repeat=2)]
    rng=np.random.default_rng(8601327)
    seed=rng.uniform(.01,.4,(18,18))
    base=1.8*np.eye(18)+sum(g@seed@g.T for g in elements)/9
    transfer=base@base.T
    transfer/=np.linalg.eigvalsh(transfer)[-1]
    labels=list(product(range(2),repeat=3))
    shifts=np.array([[a+b,c] for a,b,c in labels])
    parity=np.array([(-1)**sum(bits) for bits in labels])
    operators=[unit(*d) for d in shifts]
    counts=np.zeros(3,dtype=int)
    for left,right in product(shifts,repeat=2):
        counts[np.count_nonzero((right-left)%3)]+=1
    assert np.array_equal(counts,[12,32,20])
    def bridges(b):
        pieces=np.array([np.linalg.matrix_power(transfer,b)@g for g in operators])
        signed=np.einsum("h,hxy->xy",parity,pieces)/8
        pos=pieces.mean(0)
        u=[]
        for h in range(8):
            mean_accept=np.minimum(1,pieces[parity!=parity[h]]/pieces[h]).mean(0)
            u.append((1-mean_accept)**2)
        return pieces,pos,signed,np.array(u)
    first,s1,d1,u1=bridges(1)
    late,s2,d2,u2=bridges(2)
    middle=np.linalg.matrix_power(transfer,2)
    def pair(a,b):
        return float((a*(middle@b)).sum())
    total=pair(s2,s2)
    e=(transfer@(d1*d1/s1))/s2
    y=(d2/s2)**2
    C=(transfer@((s1+d1*d1/s1)/2))
    F=(C+d2*d2/C)/2
    M=4*pair(C,C)/total
    true_loss=1-pair(F,F)/pair(C,C)
    true_mismatch=(1-pair(d2*d2/C,C)/pair(C,C))/2
    assert np.min(e-y)>-1e-12
    direct_exact=pair(s2*(1-y),s2*(1-y))/(2*total*M)
    assert true_mismatch>=direct_exact-1e-14
    assert true_loss>=1.5*true_mismatch-1e-14
    # Recombine the independent label blocks from each total twist.
    raw=np.zeros((3,4))
    early_d=np.array([transfer@(first[i]*(1-u1[i])) for i in range(8)])
    late_d=late*(1-u2)
    for i,j in product(range(8),repeat=2):
        group=np.count_nonzero((shifts[j]-shifts[i])%3)
        a=pair(late_d[i],late_d[j])
        e1=pair(early_d[i],late[j])+pair(late[i],early_d[j])
        e11=pair(early_d[i],early_d[j])
        raw[group]+=[pair(late[i],late[j]),a,2*e1-e11,e1-e11]
    assert abs(raw[:,0].sum()/(64*total)-1)<2e-14
    a,b,c=raw.sum(0)[1:]/raw[:,0].sum()
    assert M<=4-b+1e-14
    assert 1.5*max(.5*a/(4-b),.5*(c/(4-b))**2)<=true_loss+1e-14
    # A wrong prior on the two diagonal bit labels would give different counts.
    return dict(exact_loss=true_loss,actual_mismatch=true_mismatch,ideal_cross_bound=direct_exact,
                finite_update_direct_loss_lower=.75*a/(4-b),masses=(counts/64).tolist())


def worst_ratio(numerators, denominators):
    """Bisection across all possible positive seam weights via their linear support."""
    lo,hi=0.,4.
    for _ in range(100):
        q=(lo+hi)/2
        residuals=[n-q*d for n,d in zip(numerators,denominators)]
        minimum=3*residuals[0]+8*min(0.,residuals[1])+5*min(0.,residuals[2])
        if minimum>=0: lo=q
        else: hi=q
    return lo


def archive_check():
    from scipy.special import stdtrit
    folder=Path(__file__).resolve().parent/"paired_survival_orbit_data"
    expected=json.loads((folder/"strata.json").read_text())
    numerical_error=0.
    reports=[]
    for ref in expected:
        side=ref["side"]
        lowers=[]
        for ix,kind in enumerate(("ordinary","axial","diagonal")):
            chains=[]
            for c in range(8):
                with gzip.open(folder/f"l{side}_{kind}_c{c}.csv.gz","rt") as f:
                    metadata=f.readline().split()
                    seed=int(metadata[metadata.index("seed")+1])
                    assert seed==934618131641+1847549*side+376127*c+148917121*ix
                    sums=[[],[],[]]
                    for i,row in enumerate(csv.DictReader(f)):
                        assert int(row["root"])==i
                        ds=[]
                        for width,arm in product(("early","late"),("left","right")):
                            prefix=f"{width}_{arm}_"
                            ds.append(1-(1-float(row[prefix+"a"]))*(1-float(row[prefix+"b"])))
                        e,f1,g,h=ds
                        for bucket,value in zip(sums,[g*h,4-(2-e)*(2-f1),1-(1-e)*(1-f1)]):
                            bucket.append(value)
                    assert len(sums[0])==(96 if side==3 else 24)
                chains.append([fsum(v)/len(v) for v in sums])
            critical=-stdtrit(7,.05/18)
            lower=[max(0.,mean(col)-critical*stdev(col)/sqrt(8)) for col in zip(*chains)]
            lowers.append(lower)
            numerical_error=max(numerical_error,max(abs(x-y) for x,y in zip(lower,ref["ordinary_axial_diagonal"][ix]["lower"])))
        aa,bb,cc=zip(*lowers)
        den=[4-x for x in bb]
        loss=.75*max(worst_ratio(aa,den),worst_ratio(cc,den)**2)
        numerical_error=max(numerical_error,abs(ref["working"]["second_relative_loss_lower"]-loss))
        reports.append(dict(side=side,loss_lower=loss))
    assert numerical_error<1e-12
    return reports,float(numerical_error)


if __name__=="__main__":
    records,error=archive_check()
    report=dict(path_balance_residual=path_work(),transfer_check=ring(),
                recomputed_raw_working_bounds=records,max_archive_difference=error)
    out=Path(__file__).resolve().parent/"paired_survival_orbit_data"/"independent.json"
    out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(report)
