"""Retrospective fixed-root comparisons. No confidence endpoints or selected minimum."""
import json,math,csv,itertools,statistics,sys
from pathlib import Path
from moments import clean
here=Path(__file__).resolve().parent
old=here.parent/'seam-motion'
params=json.loads((here/'protocol.json').read_text())
credit=json.loads((old/'endpoint.json').read_text())['snapshots']
def read(path,n=None):
    with path.open() as f:rows=list(csv.DictReader(f))
    if n is not None:rows=[r for r in rows if int(r['n'])==n]
    assert len(rows)==len(set(r['seed'] for r in rows))==32
    for i in (0,1):
        sub=[z for z in rows if int(z['pair'])==i]
        assert len(sub)==16 and {int(z['sign']) for z in sub}=={2*i-1} and {int(z['draw']) for z in sub}=={16}
        mat={(int(z['replica']),int(z['direction']),int(z['fork'])):float(z['work']) for z in sub}
        assert len(mat)==16
        yield i,[[mat[r,d,k] for k in range(4)] for r in range(2) for d in [1,-1]]
def phi(x):return x*x/(1+math.sqrt(max(0.,1-x*x)))
def summarize(i,arms):
    avg=statistics.mean
    D=avg(credit[f'{j}-16'] for j in (2*i,2*i+1))
    cost=(32483391617/50325000000)*D
    works=[sum(t) for t in zip(*arms)]
    post=[-(2*i-1)*math.tanh(w/2) for w in works]
    diag=phi(avg(post))
    v2=(avg(a*b for a,b in itertools.combinations(post,2))+math.prod(post))/2
    allp=[];pair=[]
    for u,v,w,x in itertools.product(*arms):
        a=u+v+w+x
        allp.append(-(2*i-1)*math.tanh(a/2))
        for b in (u-v+w-x,u-v-w+x):
            pair.append(max(-1.,1-math.cosh(b/2)/math.cosh(a/2)))
    assert len(allp)==256 and len(pair)==512
    crossed=phi(avg(allp))
    return dict(root=i,scores=D,works=works,mean_work=avg(works),V2=v2,S4=diag,
                crossed=crossed,net_V2=v2-cost,net_S4=diag-cost,net_crossed=crossed-cost,
                net_clipped=avg(pair)-cost,net_single=avg(map(phi,allp))-cost)
def run():
    out={}
    for n,path in [(4096,old/'long.csv'),(16384,here/'arms.csv'),(65536,here/'long.csv')]:
        a=[summarize(i,m) for i,m in read(path)]
        d={key:statistics.mean(r[key] for r in a) for key in a[0] if key not in ('root','works')}
        out[n]=dict(roots=a,average=d)
    assert abs(out[4096]['average']['net_S4']-.57343972139)<1.e-10
    return dict(geometry='12^3 x 6',beta=params['beta'],mode='exploration',target=params['threshold'],
                roots=2,independent_validation=False,upper=None,stages=out)
if __name__=='__main__':print(json.dumps(clean(run()),indent=2))
