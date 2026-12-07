#!/usr/bin/env python3
"""Exact finite cohomology controls for SE2 and rational asymptotic envelope."""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
import json, math

def lattice(n):
    verts=list(product(*(range(v) for v in n)));vid={x:i for i,x in enumerate(verts)}
    edges=[(x,d) for x in verts for d in range(3)];ei={e:i for i,e in enumerate(edges)}
    def step(x,d):
        y=list(x);y[d]=(y[d]+1)%n[d];return tuple(y)
    plaques=[]
    for x in verts:
        for d,e in combinations(range(3),2):
            plaques.append(sum(1<<ei[z] for z in ((x,d),(step(x,d),e),(step(x,e),d),(x,e))))
    adj=[0]*len(edges)
    for p in plaques:
        bits=[i for i in range(len(edges)) if p>>i&1]
        for i in bits:
            adj[i]|=p^(1<<i)
    loops=[]
    for d in range(3):
        x=[0,0,0];m=0
        for k in range(n[d]):
            x[d]=k;m|=1<<ei[(tuple(x),d)]
        loops.append(m)
    twists=[]
    for d in range(3):
        twists.append(sum(1<<i for i,(x,e) in enumerate(edges) if e==d and x[d]==n[d]-1))
    delta=[]
    for s in range(1<<(len(verts)-1)):
        mask=0
        for i,(x,d) in enumerate(edges):
            if ((s>>vid[x])^(s>>vid[step(x,d)]))&1:mask|=1<<i
        delta.append(mask)
    return plaques,adj,loops,twists,delta

def components(mask,adj):
    out=[]
    while mask:
        seed=mask&-mask;grow=seed;todo=seed;mask^=seed
        while todo:
            bit=todo&-todo;todo^=bit;i=bit.bit_length()-1
            new=adj[i]&mask
            mask^=new;grow|=new;todo|=new
        out.append(grow)
    return sorted(out)

def run():
    n=(2,2,2);p,a,loops,t,deltas=lattice(n)
    def cls(v): return sum(((v&loop).bit_count()%2)<<i for i,loop in enumerate(loops))
    def closed(v):return all((v&pp).bit_count()%2==0 for pp in p)
    allv={dd^sum(t[i] for i in range(3) if tau>>i&1) for tau in range(8) for dd in deltas}
    # Twist supports in distinct orientations are disjoint, so sum is XOR.
    assert len(allv)==1024
    q=F(1,64);weights=[F(0) for _ in range(8)];seen=set();nonzero=set()
    for v in allv:
        assert closed(v)
        cc=components(v,a)
        assert all(closed(c) for c in cc)
        removed=tuple(c for c in cc if cls(c))
        rem=v
        for c in removed:
            assert c.bit_count()>=4
            rem^=c;nonzero.add(c)
        assert closed(rem) and cls(rem)==0
        key=(rem,removed);assert key not in seen;seen.add(key)
        weights[cls(v)]+=q**v.bit_count()
    S=sum((q**c.bit_count() for c in nonzero),F(0))
    upper=F(1)
    for c in nonzero:upper*=1+q**c.bit_count()
    nonzero_sum=sum(weights[1:])
    assert nonzero_sum<=weights[0]*(upper-1)
    P=weights[0]+weights[1];W=weights[4]+weights[5]
    r=(P-W)/(P+W)
    assert r>=1-2*S
    # Rational q upper at beta>=2.1: prove exp(4.2)>64 by positive partial sum.
    tt=F(1);ss=tt
    for k in range(1,24):tt*=F(21,5)/k;ss+=tt
    assert ss>64
    scaling=[]
    for N in (8,16,32):
        # 3N^3 potential root faces, max12 dual-face neighbors,
        # plane-tree count <=4^(a-1)12^(a-1).
        sb=F(3*N**3,48)*(F(3,4)**(N*N))/(1-F(3,4))
        loss=2*N*sb
        assert loss<1
        scaling.append({'N':N,'beta_at_least':'21/10','S_upper_fraction':str(sb),'one_minus_r_power_upper_fraction':str(loss),'one_minus_r_power_upper_display':float(loss)})
    ans={'closed_chains':len(allv),'unique_component_deletions':len(seen),'nontrivial_connected_components':len(nonzero),
         'component_closedness':'all passed','min_nontrivial_area':min(c.bit_count() for c in nonzero),
         'exact_projected_ratio_display':float(r),'deletion_partition_bound':True,'S_exact_display':float(S),'isotropic_envelope_loss':scaling,
         'scope':'lower bound on Ising reference r_I^N2, NOT lower bound on Wilson b'}
    Path(__file__).with_name('SE2-CHECKS.json').write_text(json.dumps(ans,indent=2)+'\n');print(json.dumps(ans,indent=2))
if __name__=='__main__':run()
