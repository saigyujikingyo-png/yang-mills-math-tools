"""Exact checks of grid permutations and finite conditional-information tests."""
from fractions import Fraction as Q
from itertools import combinations, product, permutations
from math import log, ceil
from random import Random
from collections import defaultdict

rng = Random(119651)


def unit(i, p=1):
    return tuple(int(i == j)*p for j in range(4))


def add(x, y, k):
    return tuple((a+b) % k for a,b in zip(x,y))


def reverse(w):
    return [(a,v,b,-p) for a,v,b,p in w[::-1]]


def conjugate_difference(w, move):
    # words act in reverse order
    return w+[move]+reverse(w)+reverse([move])


def restricted(a, b, c, d, p, sgn):
    w = [(a,0,b,p)]
    w = conjugate_difference(w, (c,0,a,sgn))
    return conjugate_difference(w, (d,0,c,sgn))


def apply(w, x, k):
    x = list(x)
    for a,v,b,p in reversed(w):
        if x[a] == v:
            x[b] = (x[b]+p) % k
    return tuple(x)


def check_cycles():
    count = 0
    for k in range(3,9):
        for p,q in product(range(1,k), repeat=2):
            a,b,c,d = rng.sample(range(4),4)
            r = restricted(a,b,c,d,p,1)
            s = restricted(a,d,c,b,q,-1)
            o = (0,)*4
            v,w = unit(b,p),unit(d,q)
            assert len(r) == len(s) == 10
            comm = r+s+reverse(r)+reverse(s)
            for x in product(range(k), repeat=4):
                assert apply(comm,x,k) == {o:v,v:w,w:o}.get(x,x)
                count += 1
    # Root and two old leaves are sufficient, even if the leaves lie on one line.
    def cyc(a,b,c): return {a:b,b:c,c:a}
    cu = cyc(0,1,2)
    for x in range(4):
        val = cyc(0,2,1).get(x,x)
        val = cyc(0,2,3).get(val,val)
        assert cu.get(val,val) == cyc(1,0,3).get(x,x)
    return count


def positions(k, shape, i):
    G = list(product(range(k),repeat=4))
    rng.shuffle(G)
    r = len(shape)
    total = ceil(k**4 / (r*r))
    used = set()
    b = 0
    for x in G:
        row = [add(x,a,k) for a in shape]
        if not used.intersection(row):
            used.update(row)
            b += 1
            if b == total: break
    assert len(used) == r*total
    aux = {u:[] for u in range(k)}
    for x in G: aux[x[i]].append(x)
    other = set()
    for h in range(total):
        block = [aux[(h*r+j)%k].pop() for j in range(r)]
        assert len({x[i] for x in block}) == r
        other.update(block)
    assert len(other) == r*total  # goes in different parity class
    return total


def pairs():
    total, blocks = 0,0
    for k in range(3,11):
        G = list(product(range(k),repeat=4))
        for r in range(1,k+1):
            for i in range(4):
                for shape in [rng.sample(G,r),[unit(i,x) for x in range(r)]]:
                    blocks += positions(k,shape,i)
                    total += 1
        for r in range(1,1+k//4):
            starts = [x*r for x in range(k//2//r)]
            assert len(starts) >= Q(k,4*r)
            rows = [x+j+off for x in starts for j in range(r) for off in (0,k//2)]
            assert max(rows) < k and len(rows) == len(set(rows))
    return total, blocks


def marginal(p, inds):
    q = defaultdict(Q)
    for x,a in p.items():
        q[tuple(x[j] for j in inds)] += a
    return dict(q)


def ent(p):
    return -sum(float(a)*log(float(a)) for a in p.values() if a)


def tv(p, q):
    return sum(abs(p.get(x,0)-q.get(x,0)) for x in p.keys()|q.keys())/2


def mutate(p, j):
    return {x[:j]+(x[j+1],x[j])+x[j+2:]:w for x,w in p.items()}


def test_entropy():
    tests = 0
    for n in range(1,5):
        for z in range(24):
            m = z % 7 + 1
            # Independent keys can depend arbitrarily on the original string.
            w = [rng.randrange(1,50) for _ in range(2*n+1)]
            p = {x:Q(w[sum(x)]) for x in product([0,1], repeat=2*n)}
            t = sum(p.values())
            p = {x:q/t for x,q in p.items()}
            noisy = z % 2
            eta = Q(noisy,50)
            q = {x:(1-eta)*v for x,v in p.items()}
            q[tuple(i%2 for i in range(2*n))] += eta
            joint = {(rng.randrange(m),)+x:a for x,a in q.items()}
            marg = marginal(joint,[0])
            risk, dist = Q(0), 0.
            for i in range(n):
                a,b = 1+2*i,2+2*i
                assert tv(q,mutate(q,a-1)) <= eta
                r,s = marginal(joint,[0,a]),marginal(joint,[0,b])
                risk += sum((r.get((u,0),0)-s.get((u,0),0))**2/v
                            for (u,),v in marg.items())
                avg = {x:(r.get(x,0)+s.get(x,0))/2 for x in r.keys()|s.keys()}
                dist += ent(avg)-(ent(r)+ent(s))/2
            assert float(risk)/2 <= dist+2.e-13
            assert dist <= ent(marg)+ent({0:eta,1:1-eta})+float(eta)*n*log(2)+2.e-13
            tests += 1
    return tests


def product_bits(ps):
    q = {():Q(1)}
    for p in ps:
        q = {u+(e,):v*(p if e else 1-p) for u,v in q.items() for e in (0,1)}
    return q


def conditioned():
    cases = 0
    # Conditional on U, two halves have equal means but dependence within a row.
    # Spin U is the hidden bit, V is a second, post-selected label.
    for r in (1,2):
        for q in (Q(1,4),Q(1,2),Q(2,5)):
            p = {x:Q(0) for x in product((0,1),repeat=8)}
            full = {}
            for u in (0,1):
                block = product_bits([q if u else 1-q]*8)
                for x,mass in block.items():
                    v = int(sum(x[:4])>1) ^ x[-1]
                    full[u,v,x] = mass/2
                    p[x] += mass/2
            assert all(p[x] == p[tuple(sorted(x))] for x in p)
            tests = [(a,b) for a in range(2**r) for b in range(a,2**r)]
            def hit(test, group):
                n = sum(v*(1<<i) for i,v in enumerate(group))
                return test[0] <= n <= test[1]
            def obs(test,x):
                return sum(hit(test,x[i:i+r]) for i in range(0,4,r))*Q(r,4)
            ideal = {(test,u):sum(weight*hit(test,b) for b,weight in
                      product_bits([q if u else 1-q]*r).items())
                     for test in tests for u in (0,1)}
            d1 = sum(mass*max((obs(test,x)-ideal[test,u])**2 for test in tests)
                     for (u,v,x),mass in full.items())
            d2 = sum(mass*max((obs(test,x)-obs(test,x[4:]))**2 for test in tests)
                     for x,mass in p.items())
            assert d1 <= d2 and d2 > 0
            cases += 1
    return cases


if __name__ == "__main__":
    print("G1  grid point images",check_cycles())
    print("G2–G5  shapes and disjoint pairs",*pairs())
    print("G3  posterior and swap entropy",test_entropy())
    print("G6–G7  independent halves, arbitrary test book",conditioned())
