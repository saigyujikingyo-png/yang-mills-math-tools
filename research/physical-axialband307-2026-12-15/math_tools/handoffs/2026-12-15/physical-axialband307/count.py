"""Independent integer checks for Cycles.md.  No external data."""
from itertools import combinations_with_replacement, product, permutations
from math import cos, exp, pi, sin, isclose, factorial, gcd
from fractions import Fraction as F
from random import Random

def crossing():
    n = groups = 0
    orders = list(combinations_with_replacement(range(4),3))
    for cols in product(orders,repeat=3):
        cols = [list(reversed(x)) for x in cols]
        # An entry with number zero denotes a missing copy.
        ticks = [1,2,3]
        weights = [0,1,3,9]
        spans = sum(weights[max(g)]-weights[min(g)] for g in zip(*cols))
        hist = [[sum(x >= z for x in c) for c in cols] for z in ticks]
        diff = [max(b)-min(b) for b in hist]
        assert spans == sum(d*(weights[z]-weights[z-1]) for z,d in zip(ticks,diff))
        for z,d in zip(ticks,diff):
            assert sum(min(g)<z<=max(g) for g in zip(*cols)) == d
            n += 1
        for y,z in ((1,2),(1,3),(2,3)):
            hs = [sum(y<=x<z for x in c) for c in cols]
            assert max(abs(3*r-sum(hs)) for r in hs) <= 3*(diff[y-1]+diff[z-1])
            n += 1
        for c in set(permutations(cols[1])):
            for e in set(permutations(cols[2])):
                assert sum(weights[max(g)]-weights[min(g)]
                           for g in zip(cols[0],c,e)) >= spans
                groups += 1
    print('thresholds and cuts', n, 'rearrangements', groups)

def kernel(y, j):
    def sinc(a):
        return sin(a)/a if a else 1.
    p = 2*j+6
    assert p%2 == 0
    # Raw integral over the line by the cube-slice formula.
    c = pi*p/(2**(p-1)*factorial(p-1)) * sum(
         (-1)**a*factorial(p)//(factorial(a)*factorial(p-a)) *
         (p-2*a)**(p-1) for a in range(p//2+1))
    assert c > 1.
    return sinc(y/p)**p/c

def envelopes():
    n = 0
    for j in (2,3,4,6):
        t = 2*j+2
        p = t+4
        for i in range(-2200,2201):
            y = i/9
            # Explicit upper bound for int_{|s|>=|y|} K(s)ds
            tail = min(1., 2*p/(p-1)*(p/abs(y))**(p-1)) if y else 1.
            def sc(x):
                return (sin(x/t)/(x/t))**t if x else 1.
            main = sc(y)+sc(y-t*pi/2)
            bound = 2**(1-t//2)/(abs(y/t)+pi/2)**t
            assert main+1e-100>=.999999*bound
            assert (8*p/t)**t*main >= tail
            assert 0<=kernel(y,j)<=1.
            n += 1
    print('real envelope grid (floating only)',n)

def cyclic():
    rng = Random(307)
    n=0
    for q in range(2,38):
        for j in range(7):
            counts = [rng.randrange(0,13) for _ in range(q)]
            cols = [sorted([rng.randint(1,6) for _ in range(k)],reverse=True)
                    +[0]*(max(counts)-k) for k in counts]
            for i,g in enumerate(zip(*cols)):
                for shift in range(q):
                    assert max(abs(g[j]-g[(j+shift)%q]) for j in range(q)) <= max(g)-min(g)
                    n+=1
            # On each eigenvector compare the phase exponents of VU and UV.
            for k in range(q):
                assert ((k+1)%q-k-1)%q==0
    print('periodic shifts incl. padding',n)

def nodes():
    n=0
    for M in range(32,80):
        for q in range(1,M//4+1):
            pts = [p for p in range((M+1)//2, M+1) if p%q==0]
            assert pts
            for p in pts:
                for j in range(q):
                    a=F(1,p)+F(j,q)
                    assert 1<a.denominator<=M
                    n+=1
    print('residue nodes',n)

if __name__=='__main__':
    crossing()
    cyclic()
    envelopes()
    nodes()
