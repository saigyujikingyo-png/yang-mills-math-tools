"""Retrospective finite-volume diagnostics. The three temperatures have separate seeds."""
import math,json
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
from rebuild import D,cols

def table(rows):
    out=np.zeros((len(rows),D+1,D+1))
    for k,(i,j) in enumerate(cols):
        out[:,i,j]=out[:,j,i]=rows[:,2+k]
    assert np.max(abs(out[:,0,0]-1))<1e-10
    out[:,0,0]=1.
    assert np.max(abs(rows[:,100::4].mean(1)*4-out[:,1,1]))<2e-13
    return out

def spectral(three,n):
    t=np.pi*np.arange(1,n+1)/(n+1)
    w=2*np.sin(t)**2/(n+1)
    v=np.sin(t[:,None]*np.arange(1,D+2))/np.sin(t)[:,None]
    p,m,q=[v@a@v.T for a in three]
    assert min(y.min() for y in [p,m,q])>0
    def avg(a):return float(w@a@w)
    h=avg(np.sqrt(p*q))
    j=avg(m*np.log(m/p))+avg(m*np.log(m/q))
    k=avg(m*np.log(m*h/np.sqrt(p*q)))
    assert abs(j+2*math.log(h)-2*k)<3e-14
    assert k>=-1e-15
    return np.array([1-h*h,-2*math.log(h),j,2*k,1-math.exp(-j)])

def clean(v):
    return float('%.11g'%v)
def fmt(v):
    return {k:clean(q) for k,q in zip(['first_D','coarse_log_loss','middle_log_loss','extra_kl_twice','middle_D_lower_formula'],v)}

def series(a,c):
    # chi_1 times chi_j equals chi_(j-1) plus chi_(j+1), with chi_(-1)=0.
    v=np.zeros(D+1);v[0]=1
    out=np.zeros(len(a))
    for k in range(1,D+1):
        v=np.r_[0.,v[:-1]]+np.r_[v[1:],0.]
        out+=(c**k/math.factorial(k))*np.einsum('i,kij,j->k',v,a,v)
    tail=math.exp(4*abs(c))*(4*abs(c))**(D+1)/math.factorial(D+1)
    return out,tail

def run():
    raw=np.loadtxt(here.parent/'thermal-blocks'/'blocks.csv',delimiter=',')
    mid=np.loadtxt(here/'middle.csv',delimiter=',')
    assert raw.shape==(48,484) and mid.shape==(16,484)
    assert all(mid[:,0]==6) and np.array_equal(mid[:,1],np.arange(16))
    old=table(raw[raw[:,0]==6])
    p,m,q=[table(y) for y in (raw[:16],mid,raw[-16:])]
    def stat(x):
        return dict(mean=clean(x.mean()),se=clean(x.std(ddof=1)/math.sqrt(len(x))),
                    cold=clean(x[::2].mean()),hot=clean(x[1::2].mean()))
    def pack(rows,n=72):return spectral([x.mean(0) for x in rows],n)
    all3=[p,m,q]
    h=pack(all3)
    assert np.max(abs(pack(all3,112)-h))<4e-15
    assert np.max(abs(m[:,0]-old[:,0]))<1e-12
    # A delete-one-chain jackknife for each ensemble, without merging simulations.
    jj=[]
    for gi in range(3):
        u=np.asarray([pack([np.delete(x,i,axis=0) if k==gi else x
                           for k,x in enumerate(all3)]) for i in range(16)])
        jj.append((15/16)*np.sum((u-u.mean(0))**2,axis=0))
    c=[round(4096*(m[:8,1,1].mean()-a[:8,1,1].mean()))/4096 for a in [p,q]]
    base=[series(a[8:],u) for a,u in zip([p,q],c)]
    # The same M is charged only once. Preserve its two responses as a single term.
    terms=[sum(c)*m[8:,1,1],-base[0][0],-base[1][0]]
    error=sum(z[1] for z in base)
    probe=sum(z.mean() for z in terms)-error
    se=math.sqrt(sum(z.var(ddof=1)/8 for z in terms))
    return dict(scope='One winding-line pair. Retrospective. No new chains or validated upper sign.',
                layers=[4,6,8],arcs=[[2,2],[2,4],[4,4]],chains=16,frames_each=96,
                old_values_replayed=16*96*9,additional_coefficients=16*98,
                additional_frame_entries=16*96*4,
                response=[stat(y[:,1,1]) for y in all3],opposite_6=stat(old[:,1,1]),
                paired_6_change=stat(m[:,1,1]-old[:,1,1]),
                plug_in=fmt(h),delete_chain_se=fmt(np.sqrt(sum(jj))),
                wrong_middle_diagnostic=fmt(pack([p,old,q])),
                test=dict(coefficients=c,denominator=4096,chains_selected=8,chains_later=8,
                          lower_formula=clean(probe),nominal_se=clean(se),
                          polynomial_tail=clean(error),terms=list(map(stat,terms))))
if __name__=='__main__':print(json.dumps(run(),indent=2,sort_keys=True))
