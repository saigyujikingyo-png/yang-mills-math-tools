#!/usr/bin/env python3
"""Exact finite latent-variable test. The group in this diagnostic is Z/2."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import cosh, log, sqrt


def add(table, i, t):
    table[i] = table.get(i, F(0)) + t


def total(table):
    return sum(table.values(), F(0))


def renorm(p):
    z = total(p)
    return {i: t/z for i,t in p.items()}


def compare(p,q):
    assert p.keys()==q.keys() and total(p)==total(q)==1
    a = sum(sqrt(float(x*q[k])) for k,x in p.items())
    d = sum(float(x)*log(float(x/q[i])) for i,x in p.items())
    us = [sum(x*q[k]*t/(x+t*q[k])/(1+t) for k,x in p.items())
          for t in (F(1,15),F(1,2),F(1),F(3),F(89))]
    return a,d,us


def packet(t,z,x,i):
    # Success reads a wall cell and exterior, never its finer wall coordinate.
    g = x//4
    if t == 2:
        return 700+30*i+40*z+(z+2)*g
    # Two different failure symbols, reported exactly in this finite test.
    return 950+30*t+(x+1)*(1+2*i+t+z)+z*x*x


def wall(z,x):
    return 1300 + z*7*x + (x-3)**2


def codes(f,x,exact):
    block = range(4*(x//4),4*(x//4)+4)
    half = range(2*(x//2),2*(x//2)+2)
    a = F(min(f(i) for i in block),2)
    b = F(3*min(f(i) for i in half),4)
    levels = [(0,0,a),(1,1,b-a),(2,2 if exact else 1,f(x)-b)]
    assert sum(w for _,_,w in levels)==f(x) and min(w for _,_,w in levels)>0
    return levels


def atom(t,g,i):
    # At a successful box, the two incident edges share ONE Haar vertex.
    if t!=2:
        return [((t,0),F(1))]
    return [((w,w^g^i),F(1,2)) for w in (0,1)]


def get(exact):
    y0,y1=defaultdict(dict),defaultdict(dict)
    for label,table in enumerate((y0,y1)):
        for z,x,i,j in product((0,1),range(8),range(3),range(3)):
            base=1 if label!=z else 5
            c=[codes(lambda u:wall(z,u),x,exact)]
            for a,t in enumerate((i,j)):
                if t==2: base*=packet(t,z,x,a)
                else: c.append(codes(lambda u:packet(t,z,u,a),x,exact))
            for v in product(*c):
                tier=max(e[1] for e in v)
                w=F(base)
                for e in v: w*=e[2]
                tag=(i,j,tuple(e[0] for e in v),tier,x//(4>>tier))
                add(table[tag],x,w)
    return y0,y1


def decode(table):
    px,py={},{}
    for tag,row in table.items():
        i,j,levels,tier,idx=tag
        n=4>>tier
        assert set(row)==set(range(n*idx,n*(idx+1)))
        add(py,tag,total(row))
        for x,p in row.items():
            for (a,u),(b,v) in product(atom(i,x//4,0),atom(j,x//4,1)):
                add(px,(x,a,b),p*u*v)
    return renorm(px),renorm(py)


def main():
    check=[]
    for exact in (True,False):
        m,n=get(exact)
        assert m.keys()==n.keys()
        osc=F(1)
        for k in m:
            for row in (m[k],n[k]):
                osc=max(osc,max(row.values())/min(row.values()))
        assert (osc==1)==exact
        p,a=decode(m)
        q,b=decode(n)
        s=1/cosh(log(float(osc))/2)
        aff,d,u=compare(p,q)
        ay,dy,v=compare(a,b)
        assert aff>=s*ay-2e-13
        assert all(float(uu)>=s*s*float(vv)-1e-14 for uu,vv in zip(u,v))
        assert d<=dy+2*log(float(osc))*float((osc-1)/(osc+1))+2e-13
        if exact:
            repl=defaultdict(dict)
            for k,r in m.items():
                repl[k]={x:total(n[k])/len(r) for x in r}
            assert decode(repl)[0]==q
        check.append((p,q,aff))
        print("exact",exact,"reports",len(m),"raw states",len(p),
              "max density ratio",str(osc),"Aff(X) %.10f Aff(Y) %.10f"%(aff,ay))
    assert check[0][:2]==check[1][:2]
    # Success Q=1. Using P, not P-Q, for the failure code leaks the layout.
    bad=[renorm({i:F(x-1,x) for i,x in enumerate(v)}) for v in ((2,4),(4,2))]
    assert bad[0][0]==F(2,5) and bad[1][0]==F(3,5)
    assert sum(p for (a,b),p in atom(2,0,0) if a==b)==1
    assert F(sum(a==b for a,b in product((0,1),repeat=2)),4)==F(1,2)
    print("wrong failure factor changes a conditional probability from 2/5 to 3/5")
    print("shared vertex closure 1; per-edge independent reconstruction 1/2")
    # A shared wall with two independent completions disagrees with probability 1/2.
    assert F(sum(a!=b for a,b in product((0,1),repeat=2)),4)==F(1,2)
    # Two factors F=2,2 vs F=1,4 have the same product. A reused uniform
    # would select both constant terms with min(1/F1,1/F2), not their product.
    g=[(2,2),(1,4)]
    correct=renorm({x:F(a*b,a*b) for x,(a,b) in enumerate(g)})
    reused=renorm({x:F(a*b,max(a,b)) for x,(a,b) in enumerate(g)})
    assert correct[0]==F(1,2) and reused[0]==F(2,3)
    # Disclosing the selection seed after a constant-success branch.
    for z in (0,1):
        w={i:(3 if i==z else 1) for i in range(2)}
        ok={i:F(v,v) for i,v in w.items()}
        disclosed={i:v*max(F(1,v)-F(1,2),F(0)) for i,v in w.items()}
        assert renorm(ok)[z]==F(1,2) and renorm(disclosed)[z]==0
    print("wall clash 1/2; seed reuse 1/2 -> 2/3; seed disclosure 1/2 -> 0")
    print("OK exact and finite decoding, five priors and five failure controls")


if __name__=="__main__":
    main()
