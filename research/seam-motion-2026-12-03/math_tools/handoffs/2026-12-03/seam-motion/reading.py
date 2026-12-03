"""Cross-check old terminal maps, regroup physical arms, then independent forks."""
import csv, json, math, statistics
from collections import defaultdict
from itertools import combinations, product
from pathlib import Path
here=Path(__file__).resolve().parent
root=here.parents[3]
lam=32483391617/50325000000
def lse(z):
    a=max(z)
    return a+math.log(sum(math.exp(v-a) for v in z))
def log_sig(x):
    return -max(0.,-x)-math.log1p(math.exp(-abs(x)))
def rows(path):
    with path.open() as f:return list(csv.DictReader(f))
def clean(x):
    if isinstance(x,float):return float(f'{x:.11g}')
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,list):return [clean(v) for v in x]
    return x
def stats(w):
    assert len(w)==4
    ls=[log_sig(a) for a in w]
    lr=[log_sig(-a) for a in w]
    logp=[lse([sum(ls[i] if i in S else lr[i] for i in range(4))
               for S in combinations(range(4),j)]) for j in range(5)]
    assert abs(lse(logp))<1e-12
    ly=lse([logp[1],logp[3],logp[2]+math.log(4/3)])
    lq=logp[2]+math.log(8/3)
    lv=lse([logp[1]+math.log(1.5),logp[3]+math.log(1.5),logp[2]+math.log(2/3)])
    la=.5*(lse(ls)+lse(lr))-math.log(2)
    d=[-math.tanh(x/2) for x in w] # relative to the starting label
    U=sum(a*b for a,b in combinations(d,2))/6
    assert abs(1-math.exp(ly)-U)<1e-13
    assert abs(math.exp(lq)-(1-2*U+math.prod(d)))<1e-13
    assert abs(1-math.exp(lv)-(U+math.prod(d))/2)<1e-13
    assert abs(math.exp(2*la)+statistics.mean(d)**2-1)<1e-13
    return dict(V2=1-math.exp(lv),soft=1-math.exp(la),log_V2_gain=lv,
                log_soft_gain=la,log_first=ly,log_second=lq,works=w)
def run():
    table={(int(x['chain1'])//2,int(x['draw']),x['method']):float(x['crossed_full'])-float(x['native_full'])
           for x in rows(root/'scalar/mixed_paired_seam_alignment.csv')
           if x['time']=='2' and x['method'] in ('raw','upper64')}
    dh=json.loads((here/'endpoint.json').read_text())['snapshots']
    collect=defaultdict(dict)
    errors=[];codes=set();signs={};same={}
    for s in ['work','mixed','long']:
        for a in rows(here/(s+'.csv')):
            i,t,sign,n,k,c,r,seed=[int(a[name]) for name in ['pair','draw','sign','n','fork','replica','direction','seed']]
            assert sign in (-1,1) and r in (-1,1) and c in (0,1)
            assert seed not in codes
            codes.add(seed)
            assert signs.setdefault((i,t),sign)==sign
            z=(float(a['raw']),float(a['aligned']))
            assert same.setdefault((i,t,c,r),z)==z
            errors.append(float(a['error']))
            g=collect[i,t,n,k]
            assert (c,r) not in g
            g[c,r]=float(a['work'])
            if n==1:errors.append(abs(g[c,r]-z[1]))
    assert len(codes)==736 and len(same)==32 and len(signs)==8
    raw,aligned=[],[]
    for i,t in sorted(signs):
        for a,col in enumerate(['raw','upper64']):
            q=sum(same[i,t,c,1][a] for c in range(2))
            errors.append(abs(q-table[i,t,col]))
            (raw,aligned)[a].append(q+sum(same[i,t,c,-1][a] for c in range(2)))
    assert max(errors)<2e-7
    tmp=defaultdict(lambda:defaultdict(list))
    for (i,t,n,k),g in sorted(collect.items()):
        assert len(g)==4 and k==len(tmp[n][i,t])
        tmp[n][i,t].append(sum(g.values()))
    out=dict(physical_arm_rows=len(codes),maxerror=max(errors),signs=list(signs.values()),
             raw_mean=statistics.mean(raw),aligned_mean=statistics.mean(aligned),protocols={})
    for n in (1,8,64,256,-8,-256,-1024,-4096):
        roots=tmp[n]
        assert len(roots)==(2 if abs(n)>256 else 8)
        allw=[v for g in roots.values() for v in g]
        rr={}
        for (i,t),values in roots.items():
            # For n=1 the exact conditional probabilities are deterministic.
            v=stats(values*4 if n==1 else values)
            D=(dh[f'{2*i}-{t}']+dh[f'{2*i+1}-{t}'])/2
            v.update(D=D,net_soft=v['soft']-lam*D,net_V2=v['V2']-lam*D)
            rr[f'{i}-{t}']=v
        keys=['D','V2','soft','net_V2','net_soft']
        averages={k:statistics.mean(x[k] for x in rr.values()) for k in keys}
        for f in ['soft','V2']:
            averages['log10_one_minus_'+f]=(lse([v['log_'+f+'_gain'] for v in rr.values()])-math.log(len(rr)))/math.log(10)
        out['protocols'][str(n)]=dict(roots=len(roots),work_mean=statistics.mean(allw),lo=min(allw),hi=max(allw),avg=averages,raw=rr)
    print(json.dumps(clean(out),indent=2))
if __name__=='__main__':run()
