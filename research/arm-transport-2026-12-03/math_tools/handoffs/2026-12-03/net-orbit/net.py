"""Same-root net cost and a variance obstruction for the quadratic oracle."""
from pathlib import Path
from itertools import combinations
import sys,json
import numpy as np
from scipy.stats import t
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'axis-orbit'))
import orbit
scalar=base.parents[3]/'scalar'
def stats(x):
    assert x.shape==(24,)
    se=x.std(ddof=1)/np.sqrt(len(x))
    e=se*t.ppf(.95,23)
    return dict(mean=x.mean(),se=se,lower=x.mean()-e,upper=x.mean()+e)
def calc():
    cfg=json.loads((base.parent/'axis-orbit/m6.json').read_text())['config']
    with np.load(base/'roots.npz') as data:
        arr=orbit.features(data['features'])
        mu,sec=data['mean'],data['second']
    vals=orbit.scores(arr,cfg)
    assert vals.shape==(48,216)
    for move in [(1,2,5),(4,3,1)]:
        test=arr.copy()
        test[:,1]=np.roll(test[:,1],tuple(-i for i in move),axis=(1,2,3))
        np.testing.assert_allclose(orbit.scores(test,cfg)[:,0],vals[:,np.ravel_multi_index(move,(6,6,6))],atol=1e-11,rtol=0)
    benefit=-np.expm1((vals-vals[:,:1])/2).mean(axis=1).reshape(24,2).mean(axis=1)
    def oldread(name,k):
        r=json.loads((scalar/f'mixed_paired_spatial_resumed_{name}.json').read_text())['roots']
        assert [x['root'] for x in r]==list(range(24))
        return np.array([x['fine']['full']['coupled_weight_2'][k] for x in r]),[x['rank'] for x in r]
    lin,rank=oldread('discrimination','linear')
    rem,rank2=oldread('remainder','residual_upper')
    assert rank==rank2 and lin.shape==rem.shape==(24,2)
    cost=3457*(lin+rem).mean(axis=1)
    net=cost-.329*benefit
    # For trace(B^2) use disjoint bank pairs. Reusing sweeps as banks is invalid.
    m=mu.mean(axis=2)
    S=sec.mean(axis=2)
    diff=(mu[:,:,0]-mu[:,:,1])/2
    var=[x.var(axis=2,ddof=1).sum(axis=-1) for x in np.split(diff,2,axis=2)]
    trace=var[0]+4*var[1]
    def B(i,j):
        prod=m[:,:,i,:,None]*m[:,:,j,None,:]
        return (S[:,:,i]+S[:,:,j]-prod-prod.swapaxes(-1,-2))/2
    Bs={a:B(*a) for a in combinations(range(8),2)}
    bb=np.mean([(Bs[a]*Bs[b]).sum(axis=(-2,-1)) for a,b in combinations(Bs,2) if not set(a)&set(b)],axis=0)
    numerator=stats(trace.mean(axis=1))
    den=stats(bb.mean(axis=1))
    q=np.sqrt(6)/(2*62*np.sqrt(48))
    floor=q*numerator['mean']/np.sqrt(den['mean'])
    low=q*max(numerator['lower'],0)/np.sqrt(den['upper'])
    out=dict(cost=stats(cost),credit=stats(benefit),net=stats(net),net_over_budget=stats(net)['upper']/.03158,
             correlation=np.corrcoef(cost,benefit)[0,1],linear=stats(lin.mean(axis=1)),remainder=stats(rem.mean(axis=1)),
             trace=numerator,trB2=den,oracle_se_floor=floor,oracle_se_floor_work_lower=low,
             oracle_se_floor_total=3457*floor,oracle_se_floor_total_work_lower=3457*low)
    rows=[dict(root=i,rank=rank[i],cost=cost[i],credit=benefit[i],net=net[i],trace=trace[i].mean(),trB2=bb[i].mean()) for i in range(24)]
    return dict(summary=out,roots=rows)
if __name__=='__main__':
    report=calc()
    if '--write' in sys.argv:(base/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report['summary'],indent=1))
