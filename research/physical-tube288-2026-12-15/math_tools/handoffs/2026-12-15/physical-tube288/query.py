"""Adaptive query experiment on two overlapping binary cycles. Exact rational
probabilities, including the two different laws of the stopping graph."""
from collections import defaultdict
from fractions import Fraction as F
from math import log
import runpy
from pathlib import Path

graphlib=runpy.run_path(str(Path(__file__).with_name('graph.py')))
Candidate,bits=graphlib['Candidate'],graphlib['bits']

edges = [(0, 1), (1, 2), (2, 3), (0, 3), (0, 2), (1, 3)]
n = len(edges)
graph = Candidate(4, edges, 0)
size = 1 << n
every = size-1
oi = (F(1, 3), F(2, 3))
mixed = tuple(tuple(F(1+(2*i+o) % 7, 10) for i in range(n)) for o in range(2))
ideal = tuple(F(2+3*(i % 2), 8) for i in range(n))


def weight(x, p):
    ans = F(1)
    for i, a in enumerate(p):
        ans *= a if (x >> i) & 1 else 1-a
    return ans


def frame(h):
    return sum((((h >> x) ^ (h >> y)) & 1) << j for j, (x,y) in enumerate(edges))


frames = [frame(h << 1) for h in range(8)]


def kl(p,q):
    if isinstance(p, dict):
        assert p.keys() == q.keys()
        return sum(float(a)*log(float(a/q[k])) for k,a in p.items())
    return sum(float(a)*log(float(a/b)) for a,b in zip(p,q))



def base_cost(o, i, rev):
    a,b = ideal[i],mixed[o][i]
    if not rev:
        a,b=b,a
    return kl((a,1-a),(b,1-b))


def trace(x, seed):
    m=0
    for j in range(n):
        if j >= 2 and ((x & m)*13 + seed + j**2) % 9 == 0:
            break
        k = ((x & m)*(2*j+1) + seed**2 + seed*7*j + j) % (n-j)
        m |= list(bits(every ^ m))[k]
    return m,x & m


def push(o,p,seed,with_core):
    table = defaultdict(F)
    for x in range(size):
        w=weight(x,p)*oi[o]/8
        for f in frames:
            m,ans=trace(x ^ f,seed)
            table[(o,m,ans,x & graph.core[m] if with_core else 0)]+=w
    assert sum(table.values())==oi[o]
    return table


def account(seed):
    t=[]
    for with_core in (False,True):
        for p in ((ideal,)*2, mixed):
            a=push(0,p[0],seed,with_core)
            a.update(push(1,p[1],seed,with_core))
            t.append(a)
    for rev in (0,1):
        q,p=(t[0],t[1]) if rev else (t[1],t[0])
        qx,px=(t[2],t[3]) if rev else (t[3],t[2])
        exact = sum(float(a)*sum(base_cost(o,e.bit_length()-1,rev)
                                 for e in bits(graph.core[m])) for (o,m,_,_),a in q.items())
        assert abs(kl(qx,px)-exact)<2e-13
        assert kl(q,p) <= exact+2e-13
        decoupled = sum(float(a)*sum(float(oi[j])*base_cost(j,e.bit_length()-1,rev)
                            for j in range(2) for e in bits(graph.core[m]))
                            for (o,m,_,_),a in q.items())
        if rev:
            assert abs(exact-decoupled)<2e-13
        else:
            bias=exact-decoupled
    return bias


def window():
    # Faces on a 2x1 grid. Odd holonomy and support cannot be assigned
    # independent likelihoods. The outer six-edge loop survives marginalisation.
    f1=0b0001111
    f2=0b1110001
    f3=f1 ^ f2
    def ch(x,m):
        return -1 if (x&m).bit_count() % 2 else 1
    graph2 = [(0,1),(1,2),(2,3),(3,0),(1,4),(4,5),(5,0)]
    cuts = [sum((((h>>i) ^ (h>>j))&1) << k for k,(i,j) in enumerate(graph2))
                   for h in range(0,64,2)]
    assert len(set(cuts))==32
    for q in (F(1,3), F(1,8), F(1,32)):
        exact = [(1+q)**(7-y.bit_count())*(1-q)**y.bit_count() for y in range(128)]
        err=F(0)
        for x in range(128):
            c1,c2,c3=(ch(x,f) for f in (f1,f2,f3))
            a=sum(exact[x^t] for t in cuts)/32
            assert a==1+(c1+c2)*q**4+c3*q**6
            err+=(a-(1+c1*q**4)*(1+c2*q**4))**2/128
        assert err==(q**6-q**8)**2
    print('CQ1 W10: shared-edge rank-two binary graph, 384 exact densities')


if __name__=="__main__":
    vals=[account(seed) for seed in range(36)]
    assert min(vals)<-1e-6 < 1e-6<max(vals)
    print("Q2 chain rule, 72 directions, exact table and float log, forward bias",
          round(min(vals),8),round(max(vals),8))
    window()
