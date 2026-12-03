"""All old roots under the extended grid. Four chain pairs, two draws per pair."""
import csv,itertools,json,math,statistics
from fractions import Fraction
from pathlib import Path
from moments import clean
p=Path(__file__).resolve().parent
plan=json.loads((p/'protocol.json').read_text())
old=p.parent/'seam-motion'
signs=json.loads((old/'reading.json').read_text())['signs']
credit=json.loads((old/'endpoint.json').read_text())['snapshots']
avg=statistics.mean
def one(table,i,t):
    sign=signs[2*i+(t==48)]
    a=[[table[i,t,r,o,k] for k in range(4)] for r,o in [(0,1),(0,-1),(1,1),(1,-1)]]
    c=[-sign*math.tanh(sum(w)/2) for w in itertools.product(*a)]
    d=[-sign*math.tanh(sum(w)/2) for w in zip(*a)]
    assert len(c)==256 and len(d)==4
    def phi(v):return 1-math.sqrt(max(0,1-v*v))
    # All 24^3 permutations of forks after fixing the first arm are allowed.
    # The full Cartesian mean does not supply 256 independent samples.
    h=avg(credit[f'{j}-{t}'] for j in (2*i,2*i+1))
    cost=float(Fraction(plan['coefficient']))*h
    s=phi(avg(c));diag=phi(avg(d))
    v2=(avg(x*y for x,y in itertools.combinations(d,2))+math.prod(d))/2
    assert s<=avg(map(phi,c))+1e-13
    return dict(pair=i,draw=t,sign=sign,D_H=h,credit=cost,crossed=s,net_crossed=s-cost,
                net_S4=diag-cost,net_V2=v2-cost,net_single=avg(map(phi,c))-cost,
                crossed_mean=avg(c),pilot=(t==16 and i<2))
def run():
    a={};seeds=set()
    for filename in ('long.csv','rest.csv'):
        with (p/filename).open() as f:
            for q in csv.DictReader(f):
                i,t,s,k,r,o,b=[int(q[h]) for h in ('pair','draw','sign','fork','replica','direction','seed')]
                assert ((filename=='long.csv')==(i<2 and t==16))
                assert s==signs[2*i+(t==48)] and b==823515498219+10000*(2*i+(t==48))+100*k+10*r+(o<0)
                assert b not in seeds and (i,t,r,o,k) not in a
                seeds.add(b);a[i,t,r,o,k]=float(q['work'])
    assert len(seeds)==128
    roots=[one(a,i,t) for t in (16,48) for i in range(4)]
    agg={}
    for name,sub in [('pilot',roots[:2]),('additional',roots[2:]),('all',roots)]:
        agg[name]={k:avg(x[k] for x in sub) for k in ('D_H','credit','crossed','net_crossed','net_S4','net_V2','net_single')}
        agg[name]['count']=len(sub)
    assert abs(agg['pilot']['net_crossed']-.006257535065)<1e-10
    pairs=[avg(x['net_crossed'] for x in roots if x['pair']==i) for i in range(4)]
    assert abs(avg(pairs)-agg['all']['net_crossed'])<1e-14
    return dict(n=65536,branches=4,arms=len(seeds),threshold=plan['threshold'],roots=roots,
                summary=agg,chain_pair_means=pairs,descriptive_pair_se=statistics.stdev(pairs)/2,
                confidence_upper=None,mode='archived roots, adaptive depth, no independent validation')
if __name__=='__main__':print(json.dumps(clean(run()),indent=2))
