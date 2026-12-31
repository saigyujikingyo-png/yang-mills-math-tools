"""Check a finite experiment, including posterior lifting and conditioning each way."""
from fractions import Fraction as F
from itertools import product
from math import fsum, sqrt
from random import Random


def post_lift(walls, heat, prior, slopes, energies):
    # Each row is an experiment at a known temperature. No true parameter in R or S.
    n, u, v = len(prior), len(walls[0]), len(heat[0])
    A, W, E = range(n), range(u), range(v)
    assert sum(prior) == 1 and all(p >= 0 for p in prior)
    assert all(sum(p) == 1 and min(p) > 0 for p in walls+heat)
    c = [[F(0) for _ in E] for _ in W]
    for a in A:
        mu = walls[a].copy()
        nu = heat[a].copy()
        left = sorted(W, key=slopes[a].__getitem__)
        right = sorted(E, key=energies.__getitem__)
        i = j = 0
        while i < u and j < v:
            x, y = left[i], right[j]
            mass = min(mu[x], nu[y])
            c[x][y] += prior[a]*mass
            mu[x] -= mass
            nu[y] -= mass
            i += mu[x] == 0
            j += nu[y] == 0
        assert i == u and j == v and not any(mu+nu)
    pm = [sum(prior[a]*walls[a][x] for a in A) for x in W]
    qm = [sum(prior[a]*heat[a][y] for a in A) for y in E]
    assert pm == [sum(row) for row in c]
    assert qm == [sum(row) for row in zip(*c)]
    r = [[c[x][y]/pm[x] for y in E] for x in W]
    s = [[c[x][y]/qm[y] for x in W] for y in E]
    assert all(sum(row) == 1 and min(row) >= 0 for row in r+s)
    forward = [[sum(walls[a][x]*r[x][y] for x in W) for y in E] for a in A]
    back = [[sum(heat[a][y]*s[y][x] for y in E) for x in W] for a in A]
    post = []
    lift = []
    for a, x, y in product(A, W, E):
        a1 = prior[a]*walls[a][x]/pm[x]
        a2 = prior[a]*heat[a][y]/qm[y]
        assert c[x][y]*a1 == prior[a]*walls[a][x]*r[x][y]
        assert c[x][y]*a2 == prior[a]*heat[a][y]*s[y][x]
        post.append(float(c[x][y])*(sqrt(a1)-sqrt(a2))**2)
        lift.append((sqrt(c[x][y]*a1)-sqrt(c[x][y]*a2))**2)
    total = fsum(post)
    assert abs(total - fsum(lift)) < 3e-15
    def hel(p, q):
        return fsum((sqrt(x)-sqrt(y))**2 for x, y in zip(p, q))
    d = [hel(forward[a], heat[a]) for a in A]
    e = [hel(back[a], walls[a]) for a in A]
    assert max(fsum(p*loss for p, loss in zip(prior, l)) for l in [d,e]) <= total + 3e-15
    for a in A:
        b = (a+1) % n
        p1 = [x*y for x,y in product(forward[a],forward[b])]
        p2 = [x*y for x,y in product(heat[a],heat[b])]
        assert abs(hel(p1,p2) - (d[a]+d[b]-d[a]*d[b]/2)) < 3e-15
    return max(x+y for x,y in zip(d,e)), total, len(lift)


def family(dim, base, lengths):
    # Genuine positive semigroup J+r^t(I-J), keep every labelled eigenvalue.
    b = F(1, base)
    obs = list(product(range(dim),repeat=2))
    walls, heat, slopes = [], [], []
    for t in lengths:
        h = b**t
        tr = 1 + (dim-1)*h*h
        proj = [F(i == j)-F(1,dim) for i,j in obs]
        matrix = [F(1,dim)+h*x for x in proj]
        walls.append([v*v/tr for v in matrix])
        heat.append([1/tr]+[h*h/tr]*(dim-1))
        # divide all energies and scores by log(base)>0
        score = [-h*x/v for x,v in zip(proj,matrix)]
        slopes.append(score)
        for k in [1,2]:
            assert sum(p*s**k for p,s in zip(walls[-1],score)) == (-1)**k * (1-1/tr)
    return walls, heat, slopes, [0]+[-1]*(dim-1)


def main():
    gen = Random(130302)
    count = entries = amplified = 0
    diff = 0
    for d, b, lengths in product(range(2,7),[2,3,5],[[1,2],[1,2,4],[2,3,4,7]]):
        t = len(lengths)
        walls, heat, scores, energies = family(d,b,lengths)
        for trial in range(9):
            prior = [int(i == 0) for i in range(t)] if trial == 0 else (
                [1]*t if trial == 1 else [gen.randrange(1,16) for _ in range(t)])
            prob = [F(p,sum(prior)) for p in prior]
            loss, budget, n = post_lift(walls,heat,prob,scores,energies)
            entries += n
            count += 1
            if trial == 0 and loss > 1e-8 and budget == 0:
                amplified += 1
                diff = max(diff,loss)
    assert amplified and diff > .01
    print("priors",count,"weighted entries",entries,
          "zero prior-risk with nonzero off-prior error",amplified,"max",format(diff,".7g"))


if __name__ == '__main__':
    main()
