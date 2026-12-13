"""Construct the actual projected clusters, greedy colouring and the two separations."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial
from random import Random
import json


def labels(pt):
    x, y, z = pt
    return x, x+y, x-y, x+z, x-z


def compatible(a):
    return all(len(set(h)) == len(a) for h in zip(*(labels(p) for p in a)))


def build(a, b, verify=True):
    assert compatible(a) and compatible(b)
    words = a+b
    clusters = {}
    for p in words:
        k = p[0]
        clusters.setdefault(k, set()).update(enumerate(labels(p)[1:]))
    colours = {}
    max_deg = 0
    for k, values in sorted(clusters.items()):
        neighbours = {l for l,v in clusters.items() if l != k and not v.isdisjoint(values)}
        max_deg = max(len(neighbours), max_deg)
        avoid = {colours[l] for l in neighbours if l in colours}
        colours[k] = next(c for c in range(1,10) if c not in avoid)
    assert max_deg <= 8
    unmatched = set(a)-set(b)
    chosen = {1:[], 2:[]}
    bx = {p[0]: p for p in b}
    for p in sorted(unmatched):
        j = 1 if p[0] not in bx or bx[p[0]][1] != p[1] else 2
        assert p[0] not in bx or bx[p[0]][j] != p[j]
        chosen[j].append(p)
    axis = max(chosen,key=lambda i:len(chosen[i]))
    assert len(chosen[axis])*2 >= len(unmatched)
    if verify:
        shifted = [(x*100+colours[x],100*y,100*z) for x,y,z in words]
        shifted.extend((x*100,y*100,z*100) for x,y,z in words)
        # Each output point must separate on both selected slopes, including all reflected copies.
        for sign in (-1,1):
            counts = Counter(z[0]+sign*z[axis] for z in shifted)
            for p in chosen[axis]:
                assert counts[100*(p[0]+sign*p[axis])+colours[p[0]]] == 1
        assert len({p[0] for p in chosen[axis]})==len(chosen[axis])
    return len(unmatched),len(chosen[axis]),max(colours.values()),max_deg,axis


def grid():
    rng=Random(935819)
    cases=Counter()
    max_colours=max_deg=0
    h=selected=0
    def test(a,b):
        nonlocal max_colours,max_deg,h,selected
        hh,q,c,d,m=build(a,b)
        h+=hh
        selected+=q
        cases[len(a),m]+=1
        max_deg=max(max_deg,d)
        max_colours=max(max_colours,c)
    cells=list(product(range(3),repeat=3))
    for k in (1,2,3):
        examples=[x for x in combinations(cells,k) if compatible(x)]
        for a in examples:
            for b in examples:
                test(a,b)
    for m in (7,12,29,64):
        def sample(k,seed=()):
            a=list(seed)
            free=[set() for _ in range(5)]
            for p in a:
                for f,v in zip(free,labels(p)):
                    f.add(v)
            for _ in range(1500):
                if len(a)==k:
                    break
                p=tuple(rng.randrange(m) for _ in range(3))
                if all(v not in f for f,v in zip(free,labels(p))):
                    a.append(p)
                    for f,v in zip(free,labels(p)):
                        f.add(v)
            assert len(a)==k
            return tuple(a)
        for _ in range(256):
            k=rng.randrange(2,m//2+1)
            a=sample(k)
            b=sample(k,tuple(rng.sample(a,rng.randrange(k))))
            test(a,b)
    return dict(cases=sum(cases.values()),h=h,selected=selected,
                colours=max_colours,max_degree=max_deg,
                choose_z=sum(v for (k,a),v in cases.items() if a==2))


def lagrange():
    # d nodes (d-1+j)/(d-1). Check all moments without floating point.
    moments=0
    for d in list(range(2,56))+[64,96,128]:
        # L_j(0) for uniformly spaced nodes, with the correct alternating sign.
        coeff=[(-1)**j*comb(2*d-2,d-1-j)*comb(d-2+j,j) for j in range(d)]
        assert sum(abs(c) for c in coeff) <= 11**(d-1)
        for k in range(d):
            assert sum(c*(d-1+j)**k for j,c in enumerate(coeff))==(1 if k==0 else 0)
            moments+=1
    return moments


def independent():
    # Exact signed local polynomials. Check each induced subgraph, including each possible deletion.
    rng=Random(123)
    checks=0
    for side in (2,3,5,8):
        for _ in range(16):
            pts=rng.sample(list(product(range(side),repeat=3)),min(side**3,10))
            count=len(pts)
            neighbours=[sum(1<<j for j,y in enumerate(pts)
                            if i!=j and any(a==b for a,b in zip(labels(x),labels(y))))
                        for i,x in enumerate(pts)]
            D=max(x.bit_count() for x in neighbours)
            weights=[rng.randint(-10,10) for _ in range(count)]
            den=100*(D+1)
            # dp[S] = (10 den)^|S| Z_S(1/den) for u_i=weight_i/10.
            scale=10*den
            dp=[1]
            for mask in range(1,1<<count):
                i=(mask&-mask).bit_length()-1
                sub=mask^(1<<i)
                val=scale*dp[sub]+weights[i]*dp[sub&~neighbours[i]]*scale**((sub&neighbours[i]).bit_count())
                assert val>0
                for j in range(count):
                    if mask>>j&1:
                        sub=mask^(1<<j)
                        assert (den-2)*scale*dp[sub] <= val*den <= (den+2)*scale*dp[sub]
                        assert val==scale*dp[sub]+weights[j]*dp[sub&~neighbours[j]]*scale**((sub&neighbours[j]).bit_count())
                        checks+=1
                dp.append(val)
            total=0
            for mask in range(1<<count):
                ids=[j for j in range(count) if mask>>j&1]
                if compatible([pts[j] for j in ids]):
                    v=scale**(count-len(ids))
                    for j in ids:
                        v*=weights[j]
                    total+=v
            assert dp[-1]==total
    return checks


def check():
    return dict(cluster=grid(),interpolation=lagrange(),signed_deletions=independent())


if __name__ == '__main__':
    print(json.dumps(check(),sort_keys=True))
