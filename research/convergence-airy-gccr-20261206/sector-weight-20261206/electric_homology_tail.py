"""Exact SU(2) electric trace upper bounds with Gauss parity and homology.

All bounds use Fraction arithmetic. Decimal strings are outward-rounded
display values, not inputs to any gate. No interacting magnetic estimate.
"""
from collections import Counter
from decimal import Decimal, localcontext, ROUND_CEILING
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial
import json, time


def need(ok, message):
    if not ok: raise AssertionError(message)


def upper_decimal(x):
    with localcontext() as c:
        c.prec = 25; c.rounding = ROUND_CEILING
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def torus2():
    vertices=list(product(range(2),repeat=3)); index={v:i for i,v in enumerate(vertices)}
    edges=[];cuts=[0,0,0]
    for x in vertices:
        for a in range(3):
            y=list(x);y[a]=1-y[a]
            e=len(edges);edges.append((index[x],index[tuple(y)]))
            if x[a]==1:cuts[a]|=1<<e
    return vertices,edges,cuts


def basis_and_unicycle(edges,nv):
    par=list(range(nv));tree=[];chords=[]
    def root(x):
        while par[x]!=x:x=par[x]
        return x
    for e,(u,v) in enumerate(edges):
        a,b=root(u),root(v)
        if a!=b:par[a]=b;tree.append(e)
        else:chords.append(e)
    adj=[[] for _ in range(nv)]
    for e in tree:
        u,v=edges[e];adj[u].append((v,e));adj[v].append((u,e))
    cycles=[]
    for e in chords:
        u,v=edges[e];stack=[(u,-1,0)];path=None
        while stack:
            x,parent,mask=stack.pop()
            if x==v:path=mask;break
            stack.extend((y,x,mask^(1<<f)) for y,f in adj[x] if y!=parent)
        need(path is not None,'connected tree')
        cycles.append(path^(1<<e))
    H=sum(1<<e for e in tree+[chords[0]])
    need(H.bit_count()==nv,'spanning unicycle cardinality')
    return cycles,H,tree,chords


@lru_cache(None)
def singlet(labels):
    multiplicities={0:1}
    for n in labels:
        new=Counter()
        for j,c in multiplicities.items():
            for out in range(abs(j-n),j+n+1,2):new[out]+=c
        multiplicities=new
    return multiplicities.get(0,0)


def coefficients():
    verts,edges,cuts=torus2();cycles,H,tree,chords=basis_and_unicycle(edges,len(verts))
    E=len(edges);allmask=(1<<E)-1;inc=[0]*len(verts)
    for e,(u,v) in enumerate(edges):inc[u]|=1<<e;inc[v]|=1<<e
    poly=[Counter() for _ in range(8)];physical_binary=[Counter() for _ in range(8)]
    mask=0;previous=0
    for i in range(1<<len(cycles)):
        gray=i^(i>>1)
        if i:mask^=cycles[(gray^previous).bit_length()-1]
        previous=gray
        need(all((mask&m).bit_count()%2==0 for m in inc),'Gauss parity')
        h=sum(((mask&cut).bit_count()%2)<<a for a,cut in enumerate(cuts))
        u=(mask&H).bit_count();v=(mask&(allmask^H)).bit_count()
        poly[h][(u,v)]+=1
        mult=1
        for m in inc:
            degree=(mask&m).bit_count();mult*= (1,1,2,5)[degree//2]
        need(mult<=4**v,'unicyclic dimension bound at every binary labeling')
        physical_binary[h][u+v]+=mult
    need(all(sum(p.values())==16384 for p in poly),'uniform homology cardinalities')
    return poly,physical_binary,{'vertices':8,'edges':24,'cycle_rank':17,
        'unicycle_edges':[e for e in range(E) if H>>e&1],
        'cycles_enumerated':1<<17,'per_homology_cycle_counts':[sum(p.values()) for p in poly]}


@lru_cache(None)
def bessel_bounds(order,beta,terms=36):
    x=Q(beta);t=(x/2)**order/factorial(order);s=t
    for k in range(1,terms):
        t*=x*x/Q(4*k*(order+k));s+=t
    nxt=t*x*x/Q(4*terms*(order+terms))
    ratio=x*x/Q(4*(terms+1)*(order+terms+1))
    need(ratio<1,'Bessel geometric tail ratio')
    return s,s+nxt/(1-ratio)


@lru_cache(None)
def r_upper(n,beta):
    if n==0:return Q(1)
    return min(Q(1),bessel_bounds(n+1,beta)[1]/bessel_bounds(1,beta)[0])


def weights(beta,N,power,gamma):
    retained=[Q(0),Q(0)];tail=[Q(0),Q(0)]
    for n in range(N+1):retained[n%2]+=(n+1)**gamma*r_upper(n,beta)**power
    for parity in (0,1):
        n=N+1
        if n%2!=parity:n+=1
        while True:
            ratio=Q(n+3,n+1)**gamma*(Q(beta*beta,4*(n+2)*(n+3)))**power
            if ratio<Q(1,2):break
            tail[parity]+=(n+1)**gamma*r_upper(n,beta)**power;n+=2
        tail[parity]+=(n+1)**gamma*r_upper(n,beta)**power/(1-ratio)
    return retained,tail


def polynomial(poly,gH,gR):
    a0,a1=gH;b0,b1=gR
    ap=[a1**u*a0**(8-u) for u in range(9)]
    bp=[b1**v*b0**(16-v) for v in range(17)]
    return sum((Q(c)*ap[u]*bp[v] for (u,v),c in poly.items()),Q(0))


def run():
    began=time.perf_counter();poly,binary,meta=coefficients()
    count=0
    for labels in product(range(4),repeat=6):
        m=singlet(labels);dims=1
        for n in labels:dims*=n+1
        need(all(m*(n+1)**2<=dims for n in labels),'local singlet dimension bound')
        count+=1
    cases=[]
    for beta,N,power in [(1,2,1),(4,4,1),(4,4,2),(8,8,1),(8,8,2),(8,12,2)]:
        gH,tH=weights(beta,N,power,0);gR,tR=weights(beta,N,power,2)
        allH=[a+b for a,b in zip(gH,tH)];allR=[a+b for a,b in zip(gR,tR)]
        traces=[polynomial(p,allH,allR) for p in poly]
        tails=[traces[e]-polynomial(poly[e],gH,gR) for e in range(8)]
        need(all(x>=0 for x in tails),'positive omitted trace bounds')
        fullkin=sum(allR)**24;tailkin=fullkin-sum(gR)**24
        need(sum(traces)<=fullkin and sum(tails)<=tailkin,'improvement over unconstrained kinematic bound')
        cases.append({'beta':beta,'doubled_spin_cutoff':N,'power':power,
            'sector_trace_upper':[upper_decimal(x) for x in traces],
            'sector_tail_upper':[upper_decimal(x) for x in tails],
            'all_sector_tail_upper':upper_decimal(sum(tails)),
            'unconstrained_kinematic_tail_upper':upper_decimal(tailkin),
            'kinematic_over_new_tail_bound':upper_decimal(tailkin/sum(tails))})
    q=Q(1,4)
    binary_trace=[sum(Q(c)*q**n for n,c in p.items()) for p in binary]
    bounded=[polynomial(p,[Q(1),q],[Q(1),4*q]) for p in poly]
    need(all(a<=b for a,b in zip(binary_trace,bounded)),'binary physical trace vs unicycle upper')
    return {'scope':'physical electric K^power upper bounds on periodic 2^3; no magnetic dynamics or mass-gap certificate',
        'arithmetic':'exact Fraction throughout; decimal output rounded toward +infinity',
        'graph':meta,'local_singlet_cases':count,'cases':cases,
        'binary_character_control':{'r_1':'1/4','physical_sector_traces':[str(x) for x in binary_trace],
            'unicycle_sector_bounds':[str(x) for x in bounded]},
        'elapsed_seconds':time.perf_counter()-began}


if __name__=='__main__':
    if not __debug__:raise RuntimeError('do not run with -O')
    print(json.dumps(run(),indent=2))
