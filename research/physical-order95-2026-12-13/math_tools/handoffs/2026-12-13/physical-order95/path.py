"""Enumerate short circles. Floating point regressions for identities (36)-(44).

No floating point check is used as a proof of a continuum limit.
"""
from itertools import product
from math import sqrt, exp, log, prod, fsum
import random
from circle import powers, mass, tr, mm, joint, exch, flip


def normed(A,R):
    q = mass(powers(A),R)**(-1.0/R)
    return powers([[q*x for x in row] for row in A])


def test(A,R,a,n):
    j = a+n
    K = normed(A,R)
    H = len(A)
    ind = range(H)
    M = [K(R)[x][x] for x in ind]
    g = [sqrt(x) for x in M]
    h = g[:]
    q = exp(-1/n)
    T = K(1)
    for k in range(256):
        J = [sum(t*w for t,w in zip(row,h)) for row in T]
        h = [v+q*w for v,w in zip(g,J)]
    assert 1-1e-10 < sum(M) < 1+1e-10 and sum(x*x for x in h) <= (n+1)**2
    Q = [[T[y][z]*h[z]/J[y] for z in ind] for y in ind]
    W = [[[log(K(i)[x][y]/K(i+2)[x][y]) for y in ind] for x in ind]
         for i in range(1,j+1)]
    far = float(exch(joint(powers(A),R,[0,j,R-j-2]),flip))
    cases = 0
    weights = []
    rows = [[] for _ in range(n+5)]
    ell = [[] for _ in range(n)]
    for x in ind:
        L = {}
        for i in range(a+1,j+1):
            for y in ind:
                p = [T[y][z]*K(i-1)[x][z]/K(i)[x][y] for z in ind]
                assert abs(sum(p)-1)<1e-12
                L[i,y] = fsum((sqrt(u)-sqrt(v))**2 for u,v in zip(p,Q[y]))
        for sequence in product(ind,repeat=n+1):
            y,z = sequence[0],sequence[-1]
            wa = K(a)[x][y]
            ca,cj = K(R-a)[x][y], K(R-j)[x][z]
            wj = K(j)[x][z]
            p = wa*cj*prod(T[u][v] for u,v in zip(sequence,sequence[1:]))
            weights.append(p)
            vals = [W[a-1+i][x][t] for i,t in enumerate(sequence)]
            d = log(wa*ca/(M[x]*M[y]))
            cost = [L[a+i,t] for i,t in enumerate(sequence[1:],1)]
            for r,val in zip(ell,cost):
                r.append(p*val)
            total = sum(cost)
            Za,Zj = log(wa/(h[x]*h[y])), log(wj/(h[x]*h[z]))
            values = [vals[-1]-v for v in vals[:-1]]
            values += [sum(vals[:-1])-log(wa/ca)+log(wj/cj),
                       (n*vals[-1]-d)/(n+4),
                       (total+Zj-Za)/2,(total-d)/4,-vals[-1]]
            for r,e in zip(rows,values):
                r.append(p*exp(e))
            cases += 1
    assert abs(fsum(weights)-1)<1e-10
    mu = [fsum(r) for r in rows]
    assert all(abs(t-1)<1e-10 for t in mu[:n+1])
    assert mu[n+1] <= 1+1e-10 and mu[-1]<=1+1e-10
    assert mu[-3]<=exp(.5)+1e-10 and mu[-2]<=exp(.25)*sqrt(n+1)+1e-10
    assert all(far<=4*fsum(r)+1e-10 for r in ell)
    return cases


def run():
    rng = random.Random(30413)
    cases=tests=0
    for dim in (2,3,4):
        for b in (0,7,90,512):
            for _ in range(2):
                X = [[rng.randrange(1,6)+(i==j)*b for i in range(dim)] for j in range(dim)]
                A = mm(X,tr(X))
                for i in range(dim):
                    A[i][i]+=1
                for R,a,n in [(16,2,3),(22,3,4),(18,4,3)]:
                    cases += test(A,R,a,n)
                    tests += 1
    return dict(rows=tests,paths=cases)


if __name__ == '__main__':
    print(run())
