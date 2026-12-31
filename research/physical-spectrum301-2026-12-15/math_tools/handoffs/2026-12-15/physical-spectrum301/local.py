"""SC22-24. Check full tables, their fibres and resampling, including hard zeros."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import fsum, log
from random import Random

def mass(p, read):
    t = Counter()
    for x, w in p.items():
        t[read(x)] += w
    return t

def ent(p):
    return -fsum(float(x)*log(x) for x in p.values() if x)

def kl(p, q):
    assert sum(p.values()) == sum(q.values()) == 1
    return fsum(float(x)*log(x/q[i]) for i,x in p.items() if x)

def check(p, k, mode):
    one = Q(1)
    def state(x):
        if mode == 2:
            return tuple(((e>>1)&1,e&1) for e in x)
        return tuple((e+2*j) % (2+(j%2)) for j,e in enumerate(x))
    def entcode(rule):
        return ent(mass(p,rule))
    ss = mass(p,state)
    local = [mass(p,lambda x:x[j]) for j in range(k)]
    labs = [mass(ss,lambda s:s[j]) for j in range(k)]
    must = sum(map(ent,local))-ent(p)-sum(map(ent,labs))+ent(ss)
    re = Counter()
    for x in product(*local):
        s = state(x)
        if s not in ss:
            continue
        v = ss[s]
        for j in range(k):
            v *= local[j][x[j]]/labs[j][s[j]]
        re[x] = v
    assert mass(re,state) == ss
    val = kl(p,re)
    assert -1.e-12 <= val and abs(val-must)<2.e-12
    inc, cost = 0.,0.
    for j in range(k):
        rem = lambda x:x[:j]+x[j+1:]
        cut = lambda x:(state(x)[j],rem(x))
        cond = mass(p,cut)
        cond2 = Counter()
        for (a,y), t in cond.items():
            for z,r in local[j].items():
                x = y[:j]+(z,)+y[j:]
                if state(x)[j] == a:
                    cond2[x] += t*r/labs[j][a]
        g = kl(p,cond2)
        v = ent(local[j])-ent(labs[j])+ent(cond)-ent(p)
        assert g>=-1.e-12 and abs(g-v)<2.e-12
        cost += g
        inc += ent(local[j])-ent(labs[j])+entcode(lambda x:(state(x),x[:j]))-entcode(lambda x:(state(x),x[:j+1]))
        assert mass(re,lambda x:x[j]) == local[j]
        assert mass(cond2,cut) == cond
    assert abs(inc-val)<2.e-12 and cost>=val-2.e-12
    for fun in (lambda x:sum(x)%2,lambda x:x[0]==x[-1],lambda x: p.get(x,0)>re[x]):
        a,b = mass(p,fun),mass(re,fun)
        assert kl(a,b)<=val+2.e-12
    if mode == 2:
        assert re == p
        assert abs(sum(map(ent,labs))-ent(ss) - (sum(map(ent,local))-ent(p))) < 2.e-12

def run():
    rng=Random(231071)
    n=0
    for k in range(2,6):
        for j in range(18):
            weights={x: rng.randrange(1 if j%2 else 0,16) for x in product(range(3),repeat=k)}
            den=sum(weights.values())
            p={x:Q(v,den) for x,v in weights.items() if v}
            check(p,k,j%2)
            n+=1
    for k in range(2,5):
        for c in (0,1,8):
            raw=Counter()
            for x in product(range(8),repeat=k):
                if any((x[j]&1) != ((x[(j+1)%k]>>1)&1) for j in range(k)):
                    continue
                a=1
                for z in x:
                    a *= (9 if (z&1)==((z>>1)&1) else c)*(1+z//4)
                if a:
                    raw[x]=a
            den=sum(raw.values())
            check({x:Q(v,den) for x,v in raw.items()},k,2)
            n+=1
    print('SC22-24 exact support and conditional resampling, numerical KL identities',n)

if __name__=='__main__':
    run()
