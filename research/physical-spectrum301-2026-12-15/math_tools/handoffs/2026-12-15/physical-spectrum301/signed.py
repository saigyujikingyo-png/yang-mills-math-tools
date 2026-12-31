"""Finite tables for SC9--21. Standard library integer/rational checks."""
from fractions import Fraction as F
from itertools import product
from random import Random

def checknorm(p, q, r, tests):
    n, m = len(p), len(p[0])
    coords = list(product(range(n), range(m)))
    assert sum(sum(a) for a in p) == 1
    M = [[abs(x) for x in y] for y in q]
    a, b = list(map(sum,p)), list(map(sum, zip(*p)))
    c, d = list(map(sum,M)), list(map(sum, zip(*M)))
    err = sum(abs(x-y) for x1,y1 in zip(p,q) for x,y in zip(x1,y1))
    lo = sum(max(0,p[i][j]-M[i][j]) for i,j in coords)
    hi = sum(max(0,M[i][j]-p[i][j]) for i,j in coords)
    assert lo+hi <= err
    # Rational proof of SC15 and the mass estimate via the arithmetic upper
    # bound on the deleted fraction. No square roots in this script.
    assert sum(M[i][j]**2/(c[i]*d[j]) for i,j in coords
               if c[i] and d[j]) <= r
    def inv(x, y):
        return max(1,y/x) if x else F(1)
    loss = sum(min(p[i][j],M[i][j])*(
            inv(a[i],c[i])+inv(b[j],d[j])-2)/2 for i,j in coords)
    assert loss <= hi
    wins = 0
    for test in tests:
        w = sum(p[i][j] for i,j in test)
        base = sum(a[i]*b[j] for i,j in test)
        assert max(0,w-err)**2 <= r*base
        z = max(0,w-lo)
        assert z**4 <= r*base*(z+hi)**2
        wins += 1
    for t in [F(1,16), F(1,4), F(1,2), F(3,4)]:
        w = sum(p[i][j] for i,j in coords if t*p[i][j] >= r*a[i]*b[j])
        assert w <= t+2*err
    return wins

def ranktests():
    rng = Random(301077)
    count = 0
    for n in range(2,11):
        for R in range(1,n+1):
            m = n+1
            for h in range(14):
                # Q factors with free signs. Force zero marginals in P on
                # some trials. Also generate exactly sharp uniform matches.
                weights = [[rng.randrange(-3,8) for j in range(m)] for u in range(R)]
                v = [[rng.randrange(-4,8) for i in range(n)] for u in range(R)]
                if h==0:
                    weights = [[int(j==u) for j in range(m)] for u in range(R)]
                    v = [[int(i==u) for i in range(n)] for u in range(R)]
                Q = [[sum(x[i]*y[j] for x,y in zip(v,weights))
                      for j in range(m)] for i in range(n)]
                z = max(1,sum(abs(x) for row in Q for x in row))
                q = [[F(x,z) for x in row] for row in Q]
                p = [[max(0,Q[i][j]+(0 if h==0 else rng.randrange(-2,5)))*
                      int(h%4!=2 or i!=n-1)*int(h%4!=3 or j!=0)
                      for j in range(m)] for i in range(n)]
                if sum(map(sum,p))==0:
                    p[0][0]=1
                t = sum(map(sum,p))
                p = [[F(x,t) for x in row] for row in p]
                C = list(product(range(n),range(m)))
                tests = [[(i,j) for i,j in C if i==j],
                         [(i,j) for i,j in C if q[i][j]<0],
                         [(i,j) for i,j in C if p[i][j]>q[i][j]]]
                for s in range(1,7):
                    tests.append([pair for pair in C if rng.randrange(7)<s])
                count += checknorm(p,q,R,tests)
    print('SC13--17 exact tests',count)

def mul(x,y):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*y)] for row in x]

def power(x,n):
    I = [[int(i==j) for j in range(len(x))] for i in range(len(x))]
    while n:
        if n&1: I = mul(I,x)
        x = mul(x,x)
        n //=2
    return I

def tr(x):
    return sum(r[i] for i,r in enumerate(x))

def exact_loop():
    # Nonuniform symmetric kernel with two disjoint cohorts, each containing
    # two distinct atoms. Repeated-step positivity here is exact at integers.
    psi = [[F(3,5),F(0)],[F(4,5),F(0)],[F(0),F(5,13)],[F(0),F(12,13)]]
    I = [0,0,1,1]
    D = [[F(4,5),F(1,5)],[F(1,5),F(4,5)]]
    A = mul(mul(psi,D),list(zip(*psi)))
    P = mul(psi,list(zip(*psi)))
    A = [[x+F(int(i==j)-P[i][j],12) for j,x in enumerate(y)] for i,y in enumerate(A)]
    assert min(map(min,A))>0
    seen = 0
    for t in range(1,10):
        for u in range(1,12):
            for b in (0,1,4):
                T = t+u+2*b
                G = power(A,b)
                left = mul(mul(psi,power(D,t)),list(zip(*psi)))
                right = mul(mul(psi,power(D,u)),list(zip(*psi)))
                z = tr(power(D,T))
                e = tr(power(A,T))-z
                assert e==2*F(1,12)**T
                assert mul(mul(list(zip(*psi)),G),psi)==power(D,b)
                g1,g2,h = power(D,t),power(D,u),power(D,b)
                for i,j,k,l in product(range(4),repeat=4):
                    pat = (I[i], I[j], I[k], I[l])
                    x,y,v,w = pat
                    original = left[l][i]*G[i][j]*right[j][k]*G[k][l]/z
                    mass = g1[w][x]*h[x][y]*g2[y][v]*h[v][w]/z
                    if not mass:
                        assert not original
                    else:
                        sim = mass*psi[i][x]*G[i][j]*psi[j][y]/h[x][y]
                        sim *= psi[k][v]*G[k][l]*psi[l][w]/h[v][w]
                        assert sim==original
                    seen += 1
    print('SC7--10 exact pieces',seen)
    # Independent bits at separation 1/4 vs antipodal sites. q=1/(n log2 n)
    # with dyadic n and fourth power of 2 as log to keep fourth root rational.
    for j in (1,2,3,4):
        h = 16**j
        N=2**h
        a=F(1,2**(h//4+j))
        q=a**4
        assert N*q*h==1
        assert N*((a+a**3)/(1+q))**2 > 2**(h//4)
        assert N*(2*a*a/(1+q))**2 < F(4,h)
    print('SC12 bit windows',4)

if __name__=='__main__':
    ranktests()
    exact_loop()
