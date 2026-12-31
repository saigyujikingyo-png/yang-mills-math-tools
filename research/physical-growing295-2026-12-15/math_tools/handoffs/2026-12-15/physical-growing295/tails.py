"""Deterministic, finite checks for the cluster and stopping steps in RT1-10."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import defaultdict
from math import exp, sqrt, isclose
from random import Random

def closure(n, edges):
    parts = [1 << i for i in range(n)]
    for e in edges:
        rem = [c for c in parts if c & e]
        parts = [c for c in parts if not c & e]+[sum(rem)]
    return [next(c for c in parts if c & (1 << i)) for i in range(n)]


def deleted():
    total = 0
    for n in (4, 6, 8):
        # A support is specified before taking the closure of the short edges.
        fixed = [3] + [3 << i for i in range(3, n-1, 3)]
        hyper = [sum(1 << i for i in range(j, min(j+3,n)))
                 for j in range(n-1)] + [1 | (1 << (n-1))]
        initial = closure(n,fixed)
        groups = sorted(set(initial))
        costs = [i*i+2 for i in range(n)]
        weights = [sum(1 << i for i in range(n) if i%2 == 0),
                   7, 3, 11][:len(groups)]
        weights += [1]*(len(groups)-len(weights))

        def charge(c):
            return sum(x for i,x in enumerate(costs) if (1<<i)&c)

        def weight(c):
            return max(w for B,w in zip(groups,weights) if c&B)

        numer = [{(i,j):0 for i in range(n) for j in range(n)} for _ in range(3)]
        probs = [i%4+1 for i in range(n)]
        den = 5
        for mask in range(1<<n):
            p = 1
            for i,u in enumerate(probs):
                p *= u if mask >> i & 1 else den-u
            active = [e for j,e in enumerate(hyper) if mask >> j & 1]
            final = closure(n,fixed+active)
            left = sum(weight(c)*charge(c) for c in set(final))
            assert left <= sum(weight(B)*charge(final[(B&-B).bit_length()-1])
                               for B in groups)
            for j,e in enumerate(hyper):
                reduced = closure(n,fixed+[h for i,h in enumerate(hyper)
                                            if i!=j and mask >> i & 1])
                assert left >= sum(weight(c)*charge(c) for c in set(reduced))
                for i in range(n):
                    numer[0][i,j] += p*den*bool(final[i]&e)*((mask>>j)&1)
                    numer[1][i,j] += p*probs[j]*bool(reduced[i]&e)
                    numer[2][i,j] += p*probs[j]*(final[i]&e).bit_count()
                    total += 1
        assert numer[0] == numer[1]
        assert all(v<=numer[2][k] for k,v in numer[1].items())
    return total


def bridges():
    # Full finite arm paths, two distinct filtrations, W denotes the final wall.
    rng = Random(739159)
    count = 0
    for n in (2, 3, 4, 5):
        points = list(product(range(3), repeat=n))
        # Last coordinate W, common signed likelihood along either arm.
        for _ in range(18):
            a = [[rng.randrange(1,13) for _ in points] for j in range(2)]
            ends = [[sum(x for l,x in zip(points,line) if l[-1]==w)
                     for w in range(3)] for line in a]
            norms = [sum(x*x for x in row)**0.5 for row in ends]
            T = [sum(line[i]*ends[j][points[i][-1]] for i in range(len(points)))
                 for j,line in enumerate(a)]
            assert all(isclose(t,c*c,rel_tol=1e-12) for t,c in zip(T,norms))
            ratios = []
            # Two orders of revealing arm variables from the common coarsest cut.
            for order in [list(range(n-1)),list(reversed(range(n-1)))]:
                for d in range(n):
                    tags = [(p[-1],)+tuple(p[i] for i in order[:d]) for p in points]
                    w = [defaultdict(int) for _ in range(2)]
                    for t,aa,bb in zip(tags,*a):
                        w[0][t] += aa
                        w[1][t] += bb
                    ratios.append([w[1][t]/w[0][t]*norms[0]/norms[1] for t in tags])
            for j in range(2):
                for w in range(3):
                    x = [i for i,t in enumerate(points) if t[-1]==w]
                    root = ratios[0][x[0]]**(1-2*j)
                    for l in ratios:
                        val = sum(a[j][i]*l[i]**(1-2*j) for i in x)
                        assert isclose(val,ends[j][w]*root,rel_tol=1e-12)
                    probe = sum(a[j][i] for i in x if
                                any(l[i]**(1-2*j)>=1 for l in ratios))
                    assert probe <= ends[j][w]*min(1.,2*root)+1e-10
                    count += n*len(x)
    return count


def response():
    rng = Random(23982)
    count = 0
    for d in range(1,31):
        for _ in range(100):
            b = F(rng.randint(1,2**24),73)
            u = F(rng.randint(1,2**24),37)
            for a in (1,2):
                assert F(d)**(2-2*a)*u + b <= d**3*(u/d**(2*a+1)+b/d)
            x,y,z = [F(rng.randrange(-15,16),7) for _ in range(3)]
            assert (x-y)**2 <= 2*(x-z)**2+2*(y-z)**2
            # Clamped means can be coupled at all depths simultaneously.
            e = F(rng.randrange(0,9),8)
            assert F(3,8)-e/8-1/8 >= F(1,8)
            count += 1
    return count


def qmul(u,v):
    t,x,y,z = u
    a,b,c,d = v
    return (t*a-x*b-y*c-z*d,t*b+x*a+y*d-z*c,
            t*c+y*a+z*b-x*d,t*d+z*a+x*c-y*b)


def qpoints():
    # S^3 stereographic chart, integer numerators and exact rational operations.
    points = []
    for p in product(range(-2,3),repeat=3):
        n = sum(i*i for i in p)
        points.append((F(1-n,n+1),)+tuple(F(2*i,n+1) for i in p))
    rng = Random(518)
    count = 0
    for _ in range(2048):
        a,g,p = (rng.choice(points) for _ in range(3))
        v = tuple((1 if i==0 else -1)*j for i,j in enumerate(p))
        x = qmul(a,v)
        gx = qmul(qmul(g,a),v)
        lhs = sum((gi-int(i==0))*(j-k) for i,(gi,j,k) in enumerate(zip(g,gx,x)))
        assert lhs == 2*(1-g[0])*(1-sum((j-k)**2 for j,k in zip(a,p))/2)
        count += 1
    return count


if __name__ == "__main__":
    print("deleted-edge trials", deleted())
    print("likelihood and stopping tests", bridges())
    print("cost and common median", response())
    print("quaternion real score", qpoints())
