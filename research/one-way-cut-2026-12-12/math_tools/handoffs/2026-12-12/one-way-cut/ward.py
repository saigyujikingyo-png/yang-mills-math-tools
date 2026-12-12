#!/usr/bin/env python3
"""Exact arithmetic, finite tori and the projected Ward estimate."""
from fractions import Fraction as F
from math import comb,factorial,isqrt
from functools import lru_cache


S=10**75


def up(x):
    return F(-((-x.numerator*S)//x.denominator),S)


def down(x):
    return F((x.numerator*S)//x.denominator,S)


def upper(x,n=21):
    m=10**n
    k=-((-m*x.numerator)//x.denominator)
    return str(k//m)+"."+str(k%m).zfill(n)


def sqrt_up(x):
    return F(isqrt(x.numerator*S*S//x.denominator)+1,S)


@lru_cache(maxsize=None)
def In(z,n):
    t=(z/2)**n/factorial(n)
    s=t
    for k in range(1,108):
        t=t*z*z/(4*k*(n+k))
        s+=t
    r=z*z/(4*108*(n+108))
    assert r<1
    return down(s),up(s+t*r/(1-r))


def exp_hi(x):
    t=s=F(1)
    for i in range(1,95):
        t=t*x/i
        s+=t
    r=x/95
    assert r<1
    return up(s+t*r/(1-r))


def ratio(z,n):
    return up(In(z,n)[1]/In(z,1)[0])



def subgraph(L):
    from itertools import product
    from collections import deque
    V=L**3
    def shift(x,i,n=1):
        return tuple((z+n)%L if j==i else z for j,z in enumerate(x))
    def star(x,i,s):
        return (x,i) if s==1 else (shift(x,i,-1),i)
    def selected(x,i):
        return not all(x[j]%2 for j in range(3) if j!=i)
    grid=list(product(range(L),repeat=3))
    core={(x,i) for x in grid for i in range(3) if selected(x,i)}
    leaves={(x,0) for x in grid if all(t%2 for t in x)}
    assert len(core)==9*V//4 and len(leaves)==V//8 and not core & leaves
    pairs=[]
    centres=[x for x in grid if not any(t%2 for t in x)]
    for x in centres:
        for sig in (-1,1):
            pairs.append((star(x,0,sig),star(x,1,sig)))
            for i in range(3):
                assert star(x,i,sig) in core
                for j in range(i+1,3):
                    for tau in (-1,1):
                        assert star(x,j,tau) in core
                        assert star(shift(x,i,sig),j,tau) in core
                        assert star(shift(x,j,tau),i,sig) in core
    drop={e for p in pairs for e in p}
    assert len(pairs)==V//4 and len(drop)==V//2 and drop<=core
    graph={x:[] for x in grid}
    for e in (core|leaves)-drop:
        x,i=e
        y=shift(x,i)
        graph[x].append((y,e))
        graph[y].append((x,e))
    seen={(0,0,0)}
    Q=deque(seen)
    tree=set()
    while Q:
        x=Q.popleft()
        for y,e in graph[x]:
            if y not in seen:
                tree.add(e)
                seen.add(y)
                Q.append(y)
    assert len(seen)==V and len(tree)==V-1
    assert tree>=leaves and not tree&drop
    assert len((core|leaves)-tree)==11*V//8+1
    assert 3*V-len(core|leaves)==5*V//8
    print("side",L,"tree",len(tree),"protected chords",11*V//8+1,
          "released",5*V//8,"pairs",len(pairs))


def main():
    for L in (4,6,8,10,12,16,24):
        subgraph(L)
    # Q minus the two endpoint squares.
    for slope,b,x,d in ((F(1,4),7,-10,240),(F(1,2),1,5,60)):
        assert F(4,15)-slope*slope==F(b*b,d)
        assert F(-4,3)+3*slope==F(2*b*x,d)
        assert F(8,3)-F(9,4)==F(x*x,d)
    # Convexity, constants and circular growth in COFACE.
    assert 36**29<64**25
    mid=F(36**2*7,22)-5*(36+F(1,36))
    assert mid>232 and 10+6*(36+F(1,36))<227
    assert F(64**2,2)+F(1,2*64**2)+5*(64+F(1,64))<2369
    assert sum(F(10**k,factorial(k)) for k in range(20))>4098
    assert 232-(2374-232)*F(25,4)-11>-13167
    assert 2*13167+24<26400
    print("coface annulus and both Ward squares exact")
    denom=24*sqrt_up(F(8,3))+6*sqrt_up(F(3))
    for beta in (F(2299188,10**6),F(2510363,10**6)):
        r=In(beta,2)[0]/In(beta,1)[1]
        assert 2+sqrt_up(4+36*beta**2)+beta**2<24
        x=beta**2/48
        assert (1-1/(1+x+x*x/2))/18>F(53,10000)
        full=(F(3,2)*r/denom)**2
        grid=F(16,25)*full
        assert full>F(2101,10**7) and grid>F(13447,10**8)
        def low(x):
            k=x.numerator*10**12//x.denominator
            return str(k//10**12)+"."+str(k%10**12).zfill(12)
        print("beta",beta,"r >=",low(r),"full pair >=",low(full),
              "sparse pair >=",low(grid),"432 total >=",low(432*grid))
    print("OK projection, geometry, matching and quantitative barriers")


if __name__=="__main__":
    main()
