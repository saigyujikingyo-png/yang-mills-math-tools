"""Exact finite checks from LC1 to LC8. No statistical inputs."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod
from random import Random


def es(y, k):
    if k < 0:
        return 0
    e = [1]+[0]*k
    for a in y:
        for i in range(k, 0, -1):
            e[i] += a*e[i-1]
    return e[k]


def gram(rng):
    # Unnormalized joint masses for A,J,B
    rs = [(rng.randint(1, 30)) for _ in range(3*4*5)]
    p = {(a,j,b): rs.pop() for a,j,b in product(range(4), range(3), range(5))}
    aa = list(range(4))
    R = [[0]*4 for _ in aa]
    mg = [0]*4
    for j in range(3):
        pA = [sum(p[a,j,b] for b in range(5)) for a in aa]
        pB = [sum(p[a,j,b] for a in aa) for b in range(5)]
        s = sum(pA)
        for a in aa:
            mg[a] += sum(abs(p[a,j,b]-F(pA[a]*pB[b], s)) for b in range(5))
            for c in aa:
                R[a][c] += sum(F(p[a,j,b]*p[c,j,b], pB[b]) for b in range(5))-F(pA[a]*pA[c],s)
    for a in aa:
        assert sum(R[a]) == 0 and sum(map(abs,R[a])) <= mg[a]
    # All principal minors of the Gram, and of its upper bound
    def det(A):
        if not A:
            return 1
        return sum((-1)**i * v * det([r[:i]+r[i+1:] for r in A[1:]]) for i,v in enumerate(A[0]))
    for n in range(1,5):
        for I in combinations(aa,n):
            assert det([[R[i][j] for i in I] for j in I]) >= 0
            assert det([[(i==j)*mg[i]-R[i][j] for i in I] for j in I]) >= 0
    for ids in product(range(3),repeat=4):
        tr = sum(R[a][b] for a,b in product(aa,repeat=2) if ids[a]==ids[b])
        assert 0 <= 2*tr <= sum(mg)


def five(xs, p):
    def mean(k):
        return sum(w*z**k for z,w in zip(xs,p))/sum(p)
    a, b, c, d = map(mean,(1,-1,2,-2))
    q = a*b
    # exp(Y)=z*sqrt(b/a); determinant invariant under reciprocal scaling
    four_var = c*b/a+d*a/b+2-4*q
    determinant = (c-a*a)*(d-b*b)-(1-q)**2
    gap = c*d-(2*q-1)**2
    assert four_var>=0 and determinant>=0
    assert gap == q*four_var+determinant
    masses = [sum(w for z,w in zip(xs,p) if z==x) for x in sorted(set(xs))]
    assert (gap == 0)==(len(masses)==1 or (len(masses)==2 and masses[0]==masses[1]))


def subsets(y,k):
    n = len(y)
    a = es(y,k)
    l = [F(es(y[:i]+y[i+1:],k-1), a) for i in range(n)]
    pi = [l[i]*v for i,v in enumerate(y)]
    assert sum(pi)==k
    # Numerators by independent enumeration
    direct = [0]*n
    for S in combinations(range(n),k):
        weight = prod(y[i] for i in S)
        for i in S:
            direct[i] += weight
    assert direct == [t*a for t in pi]
    remaining = sum((1-t)*v for t,v in zip(pi,y))
    assert remaining*a == (k+1)*es(y,k+1)
    assert es(y,k+1)*es([sum(y[:2])]+y[2:],k) >= es([sum(y[:2])]+y[2:],k+1)*a
    for i,j in combinations(range(n),2):
        v = [t for h,t in enumerate(y) if h not in (i,j)]
        assert (l[i]-l[j])*a == (y[j]-y[i])*es(v,k-2)
    for h in range(k+1):
        assert (k+1-h)*remaining <= (k+1)*sum(sorted(y,reverse=True)[h:])
    # LC8 with any marked split
    B = y[2:]
    delta = sum((v-1)*t for v,t in zip(B,pi[2:]))
    assert remaining+delta==sum(B)-k+sum(pi[:2])+sum((1-t)*v for t,v in zip(pi[:2],y[:2]))
    cov = sum(y[i]*y[j]*(y[i]-y[j])*(l[i]-l[j]) for i,j in combinations(range(2,n),2))
    assert delta*sum(B)==sum(pi[2:])*sum(v*(v-1) for v in B)+cov


def large():
    # Bulk size M, all weights one; distinguished roots have arbitrary weights.
    # Produce F u from elementary symmetric polynomials using binomial ratios.
    tests=0
    for M in (10**6,10**12,10**24,10**48):
        for k in (10**2,10**3,10**5):
            for y in ([M],[M,M//2],[M,M//k,M//(k*k)]):
                def e(j):
                    z = F(1)
                    out = 0
                    for i in range(len(y)+1):
                        out += z*es(y,i)
                        z *= F(j-i,M-j+i+1)
                    return out
                count = F(k,M)*(M-k)*(e(k+1)/e(k)-1)
                smooth = sum(F(k*v,k*v+M-k) for v in y)
                assert abs(count-smooth)<=F(8*len(y)**2,k)
                tests+=1
    return tests


if __name__ == "__main__":
    rng = Random(12404)
    for _ in range(72):
        gram(rng)
    n=0
    for xs in product(range(1,6),repeat=3):
        for w in product(range(1,4),repeat=3):
            five(list(map(F,xs)),w)
            n+=1
    s=0
    for _ in range(160):
        y=[rng.randrange(1,15) for _ in range(9)]
        for k in range(1,len(y)):
            subsets(y,k)
            s+=1
    print("LC1 to LC8: grams, five-point laws, subset laws, high orders",72,n,s,large())
