"""Lower-bound the full Wilson norm using only observed marginal expectations."""

import csv
import numpy as np
from scipy.stats import t

from scalar.matched_sample import chain_means
from scalar.open_gram_analysis import FIELDS, center_estimate, matrices
from scalar.open_gram_leakage import bounds_for_capture
from scalar.open_gram_sample import ROOT
from slabs.sample import save


NAMES=("linear","exponential")
SCORE_FIELDS=["linear","linear2","exponential","exponential2"]


def inputs(groups):
    zero,one,two=groups
    v0,v,w=[center_estimate(batch[:,:15]) for batch in groups]
    moments=np.array([one[:,15].mean(),zero[:,16].mean(),one[:,17].mean(),zero[:,18].mean(),
                      w[6],v[1]-w[1],v[6]])
    kh=matrices(v[3:9])[:,1]
    capture=kh@np.linalg.solve(matrices(v0[3:9]),kh)
    return moments,capture


def score_results(groups):
    x,cap=inputs(groups)
    d2=x[4]+x[5]**2
    j=x[[0,2]]**2/x[[1,3]]
    if min(d2,x[6],cap,*j)<=0:
        raise ValueError("Marginal norm witness is unresolved in these data")
    return x, np.log(j), np.log(j*d2/x[6]), np.log(cap/(j*d2))


def jackknife(groups):
    n=len(groups[0])
    full=score_results(groups)
    leave=[score_results([np.delete(g,i,axis=0) for g in groups]) for i in range(n)]
    pseudo=[n*v-(n-1)*np.array([part[j] for part in leave]) for j,v in enumerate(full)]
    return full,pseudo


def run():
    root=ROOT/"score-check"
    groups,earlies,lates=[],[],[]
    for lag in range(3):
        with (root/f"nt4-buffer1-lag{lag}.csv").open() as handle:
            rows=list(csv.DictReader(handle))
        assert len(rows)==64*32
        for data,records in ((groups,rows),
                             (earlies,[r for r in rows if int(r["block"])<16]),
                             (lates,[r for r in rows if int(r["block"])>=16])):
            data.append(chain_means(records,FIELDS+SCORE_FIELDS))
    full,pseudo=jackknife(groups)
    x,logj,lognorm,logcap=full
    px,pj,pn,pc=pseudo
    n=len(groups[0])
    critical=t.ppf(1-.05/4,n-1) # simultaneous two-sided family of two witnesses
    one_sided=t.ppf(1-.05/7,n-1) # four score inputs plus three shared propagation inputs
    sx=px.std(axis=0,ddof=1)/np.sqrt(n)
    k2lo=max(0.,x[4]-one_sided*sx[4])
    dlo=max(0.,x[5]-one_sided*sx[5])
    k1hi=x[6]+one_sided*sx[6]
    # For the omitted fraction, six K0 entries, three K1_W entries, K2_WW,
    # the mean drop and the four score moments share one 15-input uncertainty box.
    critical15=t.ppf(1-.05/(2*15),n-1)
    full_forms=[center_estimate(g[:,:15])[3:9] for g in groups[:2]]
    def form_width(g,ref):
        deletions=np.array([center_estimate(np.delete(g[:,:15],i,axis=0))[3:9] for i in range(n)])
        return matrices(critical15*(n*ref-(n-1)*deletions).std(axis=0,ddof=1)/np.sqrt(n))
    V,K=map(matrices,full_forms)
    vwidth,kwidth=[form_width(g,ref) for g,ref in zip(groups[:2],full_forms)]
    _,cap_hi=bounds_for_capture(V,vwidth,K[:,1],kwidth[:,1])
    min_second=max(0.,x[4]-critical15*sx[4])+max(0.,x[5]-critical15*sx[5])**2
    hot=jackknife([g[1::2] for g in groups])[1][2]
    cold=jackknife([g[::2] for g in groups])[1][2]
    early=jackknife(earlies)[1][2]
    late=jackknife(lates)[1][2]
    result=[]
    for i,name in enumerate(NAMES):
        m=pn[:,i].mean()
        width=critical*pn[:,i].std(ddof=1)/np.sqrt(n)
        j=pj[:,i].mean()
        upper_cap=pc[:,i].mean()+critical*pc[:,i].std(ddof=1)/np.sqrt(n)
        # Both score means are positive. Squaring the positive-part lower endpoint
        # remains valid even if its interval extends below zero.
        jlo=max(1.,max(0.,x[2*i]-one_sided*sx[2*i])**2/(x[2*i+1]+one_sided*sx[2*i+1]))
        jlo15=max(1.,max(0.,x[2*i]-critical15*sx[2*i])**2/(x[2*i+1]+critical15*sx[2*i+1]))
        hc,cl=hot[:,i],cold[:,i]
        vh,vc=hc.var(ddof=1)/len(hc),cl.var(ddof=1)/len(cl)
        df=(vh+vc)**2/(vh**2/(len(hc)-1)+vc**2/(len(cl)-1))
        hc_width=t.ppf(1-.05/8,df)*np.sqrt(vh+vc)
        change=late[:,i]-early[:,i]
        change_width=t.ppf(1-.05/8,n-1)*change.std(ddof=1)/np.sqrt(n)
        row=dict(score=name,j_witness=np.exp(j),j_from_inputs_lower=jlo,
                 norm_witness=np.exp(m),norm_witness_lo=np.exp(m-width),norm_witness_hi=np.exp(m+width),
                 norm_from_inputs_lower=jlo*(k2lo+dlo*dlo)/k1hi,
                 outside_fraction_witness=1-np.exp(pc[:,i].mean()),
                 outside_fraction_lower=1-np.exp(upper_cap),raw_norm_witness=np.exp(lognorm[i]),
                 norm_same_box_lower=jlo15*min_second/(x[6]+critical15*sx[6]),
                 outside_fraction_box_lower=max(0.,1-cap_hi/(jlo15*min_second)) if min_second>0 else 0.,
                 hot_minus_cold_log=hc.mean()-cl.mean(),hot_cold_width=hc_width,
                 late_minus_early_log=change.mean(),late_early_width=change_width)
        result.append(row)
        print(f"{name}: j witness {row['j_witness']:.5f}, full norm witness {row['norm_witness']:.5f} "
              f"[{row['norm_witness_lo']:.5f}, {row['norm_witness_hi']:.5f}], "
              f"component lower {row['norm_from_inputs_lower']:.5f}, "
              f"fraction outside lower {row['outside_fraction_lower']:.5f}")
    save(root/"marginal-witness.csv",result)


if __name__=="__main__":
    run()
