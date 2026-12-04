"""Exact finite controls for two-cut coefficient bounds and source prediction.

Then replay the three independent derivations and verify the extracted Wilson data.
Run from any directory. NumPy and SciPy are required for the original-chain reader.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
import random
import subprocess
import sys

DAY = Path(__file__).resolve().parent.parent


def mean(values, weights):
    return sum(x * p for x, p in zip(values, weights, strict=True))


def variance(values, weights):
    mu = mean(values, weights)
    return mean([(x - mu) ** 2 for x in values], weights)


def check_two_walls():
    # Conditional on a hidden spin, each wall contains two product-law spins.
    # The two walls are correlated after the hidden spin is integrated out.
    cond = [(F(1, 7), F(4, 5), F(2, 3), F(2, 7)),
            (F(5, 6), F(1, 5), F(1, 8), F(4, 7))]
    weights = [F(2, 5), F(3, 5)]
    mu = [mean([2*p[i]-1 for p in cond], weights) for i in range(4)]
    points = list(product((-1, 1), repeat=4))
    mass = [sum(a*prod(t if s == 1 else 1-t for s,t in zip(bits,p))
                for a,p in zip(weights,cond)) for bits in points]
    assert sum(mass) == 1
    lam = min(4*p*(1-p) for row in cond for p in row)
    rng = random.Random(35)
    for _ in range(128):
        b, d = [[rng.randint(-3, 3) for _ in range(2)] for _ in range(2)]
        c = [[rng.randint(-4, 4) for _ in range(2)] for _ in range(2)]
        h = []
        for bits in points:
            u0,u1,v0,v1 = [x-y for x,y in zip(bits,mu)]
            u,v = (u0,u1),(v0,v1)
            h.append(sum(x*y for x,y in zip(b,u))+sum(x*y for x,y in zip(d,v))
                     +sum(c[i][j]*u[i]*v[j] for i,j in product(range(2),repeat=2)))
        N = variance(h,mass)
        for singles in (b,d):
            assert N >= lam*sum(x*x for x in singles)+lam**2*sum(x*x for row in c for x in row)


def check_several_cuts():
    cond = [(F(1,5),F(4,7),F(5,6)),(F(3,4),F(2,7),F(1,9))]
    pts = list(product((-1,1),repeat=3))
    mass = [sum(prod(t if s == 1 else 1-t for s,t in zip(bits,p)) for p in cond)/2 for bits in pts]
    mu = [mean([bits[i] for bits in pts],mass) for i in range(3)]
    support = [S for size in range(1,4) for S in combinations(range(3),size)]
    lam = min(4*p*(1-p) for row in cond for p in row)
    rng = random.Random(353)
    for _ in range(48):
        coeff = {S:rng.randrange(-3,4) for S in support}
        def partial(bits,S):
            return sum(b*prod(bits[i]-mu[i] for i in T if i not in S)
                       for T,b in coeff.items() if set(S).issubset(T))
        N = variance([partial(x,()) for x in pts],mass)
        for S in support:
            x = [partial(bits,S) for bits in pts]
            assert N >= lam**len(S)*mean([y*y for y in x],mass)
            assert mean([y*y for y in x],mass) >= mean(x,mass)**2


def check_reflection():
    pts = list(product((-1,1),repeat=8))
    weights = [F(3**sum(s==bits[(i+1)%8] for i,s in enumerate(bits)),4**8) for bits in pts]
    Z = sum(weights)
    weights = [p/Z for p in weights]
    source = [s[1]*s[3] for s in pts]
    m0 = mean(source,weights)
    source = [w-m0 for w in source]
    for i in (0,4):
        assert mean([w*s[i] for w,s in zip(source,pts)],weights)==0
    assert mean([w*s[0]*s[4] for w,s in zip(source,pts)],weights)>0
    # Reflection about slices 1 and 5 sends (source time 3, old time 0)
    # to times 7 and 2. Test the positive bilinear matrix including constants.
    for j,k in product(range(-2,3),repeat=2):
        for l in (-1,1):
            mixed = mean([(s[0]+j)*(l*s[3]+k) for s in pts],weights)
            old = mean([(s[0]+j)*(s[2]+j) for s in pts],weights)
            new = mean([(l*s[3]+k)*(l*s[7]+k) for s in pts],weights)
            assert mixed**2 <= old*new


if __name__ == "__main__":
    check_two_walls()
    check_several_cuts()
    check_reflection()
    assert 2*(F(3)+F(1,16)-F(3,2)) == F(25,8)
    print("Two- and three-cut conditional bounds and eight-layer reflection controls passed.",flush=True)
    for folder,name in [("filter35-proof","check.py"),("filter35-sources","check.py"),
                        ("filter35-measure","archive.py"),("filter35-measure","check.py")]:
        subprocess.run([sys.executable,"-B",str(DAY/folder/name)],check=True)

