"""All t bands are diagnostic plug-in rows. Thresholds use ordinary 6^4 arrays only."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import t
here=Path(__file__).resolve().parent
def rd(v):return float('%.10g'%v)
def get(s):return np.loadtxt(here/(s+'.csv'),delimiter=',')
def stat(x,risk=None):
    se=np.std(x,ddof=1)/np.sqrt(len(x))
    a=dict(mean=rd(x.mean()),se=rd(se),cold=rd(x[::2].mean()),hot=rd(x[1::2].mean()))
    if risk:a.update(one_sided_risk=risk,lower=rd(x.mean()-se*t.ppf(1-risk,len(x)-1)))
    return a
def strat(x,group):
    cells=[x[group==i] for i in np.unique(group)]
    assert all(len(y)==4 for y in cells)
    se=np.sqrt(sum(a.var(ddof=1)/len(a) for a in cells))/len(cells)
    return [rd(x.mean()),rd(se)]
def bands(rows,Q,M,cut,tail):
    # Split exactly at crossover points of the finitely many a+b/t^2 curves.
    lines=[(k,b,n) for k,b,n in rows]+[(k/M,Q*Q*b/M,n+' shifted') for k,b,n in rows]
    cuts={cut}
    for a,b,_ in lines:
        for c,d,_ in lines:
            if a>c and d>b:cuts.add(np.sqrt((d-b)/(a-c)))
    cuts=sorted(x for x in cuts if x>=cut)+[float('inf')]
    out=[];amount=tail
    for l,u in zip(cuts,cuts[1:]):
        mid=(l+u)/2 if np.isfinite(u) else 2*l
        a,b,name=min(lines,key=lambda v:v[0]+v[1]/mid**2)
        assert a==0 or np.isfinite(u)
        area=(a*(u-l) if a else 0)+b*(1/l-1/u)
        amount+=area
        if out and out[-1][-1]==name:out[-1][1]=rd(u) if np.isfinite(u) else None;out[-1][2]+=area
        else:out.append([rd(l),rd(u) if np.isfinite(u) else None,area,name])
    for x in out:x[2]=rd(x[2])
    return dict(zero_area=rd(tail),bands=out,raw=rd(amount),beats_one=bool(amount<1))
def paths():
    a=get('pairs')
    assert a.shape==(32,31) and np.all(a[:,0]==np.arange(32))
    g=a[:,1].astype(int);assert np.all(np.bincount(g)==4)
    assert np.all((a[:,3].astype(int)^a[:,9].astype(int)^a[:,2].astype(int))==g)
    w=a[:,[25,28]]+a[:,[26,29]]
    d=a[:,15:17].sum(1)-a[:,23:25].sum(1)
    q=np.exp(-w/2)
    letters=np.concatenate((a[:,3:9],a[:,9:15])).astype(int)
    opposite=(letters[:,:3]^letters[:,3:]).ravel()
    out=dict(work_median=rd(np.median(w)),no_transport_median=rd(np.median(d)),
             work_min=rd(w.min()),work_max=rd(w.max()),primary='tanh',confirmed_bound=False)
    for variant,z in [('tanh',np.tanh(w/2)),('clipped',1-np.minimum(2,q))]:
        b=z.prod(1);z0=z.mean(1)
        assert abs(((z*z).mean()-b.mean())-((z[:,0]-z[:,1])**2).mean()/2)<1e-12
        table=[]
        for j in range(4):
            k=2**j;mask=(g%k==0)
            row=dict(rank=k,conditional_pair=strat(b[mask],g[mask]),
                 tail=strat(z0[mask],g[mask]))
            # D = equality on the first j signs, keeping the full unequal-label cost.
            row['equality_R']=rd(b[mask].mean()/k+1-1/k)
            jnt=np.bincount(opposite%k,minlength=k)/len(opposite)
            upper=np.array([np.sum(np.sqrt(jnt*jnt[np.arange(k)^h]))**2 for h in range(k)])
            loss=np.array([b[g%k==h].mean() for h in range(k)])
            assert np.min(loss)>=0.
            # Jointly fit the deterministic clamping bounds. No validation claim.
            choice=np.minimum.reduce([.25-np.maximum(0,.5-upper)**2,
                                      .25-np.maximum(0,.5-loss)**2,
                                      upper-(1+upper-loss)**2/4])
            assert np.min(choice)>=-1e-10
            row.update(opposite=list(map(rd,jnt)),U=list(map(rd,upper)),q=list(map(rd,loss)),
                       fitted_R=rd(choice.mean()))
            table.append(row)
        trials=[(0,1.,'zero'),(1,.25,'constant half')]+[(x['rank'],x['equality_R'],'equal '+str(x['rank'])) for x in table]
        # A valid tail uses its own rank, regardless of the chosen curve above the cut.
        trials+=[(x['rank'],x['fitted_R'],'fit '+str(x['rank'])) for x in table]
        cut=1/64
        tail=2*min([1]+[x['rank']*cut+x['tail'][0] for x in table])
        out[variant]=dict(strata=table,branch_self=rd(np.mean(z*z)),negative=int(sum(b<0)),
              interval_test=bands(trials,64,8,cut,tail),cold=rd(b[::2].mean()),hot=rd(b[1::2].mean()))
    # Deliberately separate the independently known constant bound from the measured tail.
    return out
def sources():
    old=get('source');h=get('hold');o=get('odd')
    assert old.shape==(384,15) and h.shape==(2048,24) and o.shape==(6144,7)
    def check(rows,n,f):
        assert np.all(rows[:,0]==np.repeat(np.arange(n),f))
        assert np.all(rows[:,1]==np.tile(np.arange(f),n))
        return rows[:,2:].reshape(n,f,-1).mean(1)
    A=check(old,64,6);B=check(h,32,64);C=check(o,64,96)
    for V in (A,B):
        assert np.max(abs(V[:,5]-V[:,2]+V[:,1]/4-V[:,0]/64))<1e-12
        assert np.max(abs(V[:,2]-V[:,4]))<1e-12
    p,q,u,r=B.T[:4]
    trial=u-q/16+p/1024
    coeff=dict(universal_cost=rd((B[:,6].mean()*B[:,7].mean())**.25),
         K=stat(B[:,6]),S=stat(B[:,7]),R0=stat(u),R32=stat(trial),
         no_gain=stat(p-15*q,.025),residual_improvement=stat(u-trial,.025),
         reduction=rd(1-trial.mean()/u.mean()))
    p,q,u,r=C.T[:4]
    proxy=(q-u)/24-p/2304-u/8
    odd=dict(C0=stat(p),C1=stat(q),C2=stat(u),C3=stat(r),
         primary=stat(proxy,.05),direct_descriptive=stat(7*u/8-r,.05),
         se_ratio=rd(np.std(7*u/8-r)/np.std(proxy)),stationarity_certified=False)
    return dict(old=dict(worsening=stat(A[:,10]),arm_product=stat(A[:,5]),one_arm_square=stat(A[:,9])),
          independent_coeff=coeff,independent_odd=odd)
if __name__=='__main__':
    print(json.dumps(dict(heat=paths(),local=sources(),events_pooled=False),indent=2))
