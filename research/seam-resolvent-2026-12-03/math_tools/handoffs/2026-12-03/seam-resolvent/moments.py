"""Importance weighted unnormalised lag forms, separated by root, replica and node."""
from pathlib import Path
import json,csv,math
from itertools import product
from statistics import mean
p=Path(__file__).resolve().parent
plan=json.loads((p/'protocol.json').read_text())
def generate():
    with (p/'arms.csv').open() as h:rows=list(csv.DictReader(h))
    assert len(rows)==32 and len(set(q['seed'] for q in rows))==32
    N=plan['last_lag']
    idx={}
    signs={}
    for q in rows:
        i,r,t,f,s=[int(q[k]) for k in ('pair','replica','direction','fork','sign')]
        assert signs.setdefault(i,s)==s
        for l in range(len(plan['nodes'])):
            j=int(q[f'node{l}'])
            assert j in plan['nodes'] and j%plan['block']==0
            key=i,r,j,t,f
            assert key not in idx
            a=[math.expm1(float(q[f'jump{l}_{u}'])/2) for u in range(N+1)]
            idx[key]=float(q[f'prefix{l}']),a
    lam=1/(plan['grid']//plan['block'])
    alpha=1/(1+lam)
    cases=[]
    for i,r,j in product(plan['pairs'],(0,1),plan['nodes']):
        terms=[]
        for u,v in product(range(4),repeat=2):
            la,a=idx[i,r,j,1,u]
            lb,b=idx[i,r,j,-1,v]
            diff=[x-y for x,y in zip(a,b)]
            terms.append((la+lb,[(diff[0]*x)/2 for x in diff],((1+a[0])**2+(1+b[0])**2)/2,
                mean(diff)**2/2,mean(z*z for z in diff)/2,mean(((1+x)**2+(1+y)**2)/2 for x,y in zip(a,b))))
        m=max(t[0] for t in terms)
        w=[math.exp(t[0]-m) for t in terms]
        y=[sum(wt*t[1][k] for wt,t in zip(w,terms))/sum(w) for k in range(N+1)]
        assert y[0]>0
        scale,fejer,variance,g2=[sum(wt*t[l] for wt,t in zip(w,terms))/sum(w) for l in range(2,6)]
        assert 0<=fejer<=variance<=g2
        ratio=[q/y[0] for q in y]
        # Population sequence would be decreasing and nonnegative, at this sampling depth the observations need not be.
        neg=sum(x<0 for x in ratio)
        rises=sum(x>y for x,y in zip(ratio[1:],ratio))
        partial=sum(alpha**l*ratio[l] for l in range(1,N+1))
        tail=alpha**N*ratio[N]/lam
        cases.append(dict(pair=i,replica=r,j=j,x_sign=signs[i],
                log_mean_pair_weight=m+math.log(sum(w)/len(w)),effective_concentration=sum(w)**2/sum(q*q for q in w),
                min_log=min(t[0] for t in terms),max_log=m,peak_weight=1/sum(w),
                var_ratio=y[0]/scale,r1=ratio[1],r128=ratio[-1],negatives=neg,rises=rises,
                square=fejer/g2,pooled_variance=variance/g2,relative_square=fejer/variance,
                directional_proxy=(2047+63)*fejer/variance,
                formal_partial=partial,formal_last_remainder=tail,
                valid_as_true_moments=(not neg and not rises),ratios=ratio))
    assert len(idx)==160 and len(cases)==20
    def rng(f):
        x=[q[f] for q in cases]
        return [min(x),mean(x),max(x)]
    return dict(n=plan['grid'],lags=N,arcs=len(rows),nodes=len(idx),probes=len(idx)*(N+1),
                trajectories_have_own_stream=True,observed_maxerr=max(float(q['error']) for q in rows),
                counts=dict(cases=len(cases),negative_first=sum(q['r1']<0 for q in cases),
                            negative_last=sum(q['r128']<0 for q in cases),
                            passing_necessary=sum(q['valid_as_true_moments'] for q in cases)),
                range_mean={k:rng(k) for k in ('r1','r128','negatives','rises','peak_weight','log_mean_pair_weight',
                                               'relative_square','directional_proxy','pooled_variance','square')},
                confidence_upper=None,cases=cases)
def clean(x):
    if isinstance(x,float):return float(f'{x:.11g}')
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,list):return [clean(v) for v in x]
    return x
if __name__=='__main__':print(json.dumps(clean(generate()),indent=2))
