"""Root-level summaries only. No new acceptance event or cross-batch pooling."""
import json
from pathlib import Path
from itertools import combinations
from hashlib import sha256
import numpy as np
from replay import BASE,DATA,DESIGN

def stats(y):
    return [float(np.mean(y)),float(np.std(y,ddof=1)/np.sqrt(len(y)))]

def logsech(x):
    a=np.abs(x)
    return np.log(2)-a-np.log1p(np.exp(-2*a))

def v2(t):
    assert t.ndim==2 and t.shape[1]==4
    return sum(t[:,i]*t[:,j] for i,j in combinations(range(4),2))/12+np.prod(t,axis=1)/2

def calc():
    paths=np.loadtxt(BASE/'paths.csv',skiprows=1,delimiter=',')
    assert paths.shape==(394,8)
    rows=[(r,k,b) for r,k,n in DESIGN for b in range(n)]
    assert rows==[tuple(y) for y in paths[:,[0,2,3]]]
    seeds=[7949181513233907+10473419*r+207107*k+301013003*b for r,k,b in rows]
    assert len(set(seeds))==len(seeds)
    report=json.loads((BASE.parent/'net-orbit/report.json').read_text())
    assert [r['root'] for r in report['roots']]==list(range(24))
    c=np.array([r['credit'] for r in report['roots']])
    assert abs(c.mean()-report['summary']['credit']['mean'])<1e-15
    lam=32483391617/50325000000
    threshold=76456759/1250000000
    assert np.all(np.abs(paths[:,[1,7]])==1) and min(paths[:,6])>=0.
    for r in range(24):
        assert len(set(paths[paths[:,0]==r,1]))==1
    val={}
    for k in sorted(set(map(int,paths[:,2]))):
        v=paths[paths[:,2]==k]
        count=4 if k<=1024 else 1
        n=len(v)//count
        direction=v[:,1]; label=v[:,7]
        w=v[:,4];m=v[:,5];ell=v[:,6]
        u=logsech(m/2)
        h=-np.tanh(direction*m/2)
        def roots(a):return a.reshape(n,count).mean(axis=1)
        def row(a):return stats(roots(a))
        ma=-np.expm1(u)
        folded=-np.expm1(u-ell)
        assert np.all(folded>=ma) and np.all(folded<=1)
        q=dict(roots=n,branches=count,negative_roots=int(sum(direction[::count]<0)),
               flips=int(sum(direction!=label)),
               raw_work=row(w),marginal_work=row(m),odd_cost=row(ell),K_odd_cost=row(k*ell),
               direct_raw_U=row(-np.expm1(logsech(w/2))),folded_raw_U=row(folded),
               marginal_U=row(ma),opportunity=row(np.exp(u)),
               log_max_opportunity=float(max(u)),log_mean_opportunity=float(np.logaddexp.reduce(u)-np.log(len(u))),Barker_switch=row(np.exp(-np.logaddexp(0,-m))))
        if count==4:
            v2x=v2(label.reshape(n,count));v2h=v2(h.reshape(n,count))
            assert min(v2x)>=-.5 and max(v2x)<=1.
            q.update(V2=stats(v2x),V2conditional=stats(v2h),
                     net_V2=stats(v2x-lam*c),net_conditional=stats(v2h-lam*c),
                     net_marginal=stats(roots(ma)-lam*c),
                     net_excess_mean=float(np.mean(v2x-lam*c)-threshold))
        val[str(k)]=q
    return dict(root_credit=stats(c),coefficient=lam,threshold=threshold,paths=val)
if __name__=='__main__':print(json.dumps(calc(),indent=2))
