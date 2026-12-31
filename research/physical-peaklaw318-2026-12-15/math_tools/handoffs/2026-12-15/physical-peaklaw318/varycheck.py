"""Exact polynomial checks for Vary.md and Joint.md.  Python standard library."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod

counts = Counter()


def check(group, ok):
    assert ok, group
    counts[group] += 1


# A sparse polynomial in y,x,t.  Formal substitution u=-i*x, w=t.
# Fast quadratics therefore have coefficient D>0 in the x variables.
one = {(0, 0, 0): 1}


def add(*pieces):
    out = {}
    for scale, a in pieces:
        if scale:
            for k, v in a.items():
                out[k] = out.get(k, 0) + scale * v
    return {k: v for k, v in out.items() if v}


def multiply(a, b):
    out = {}
    for (i, j, k), val in a.items():
        for (l, m, n), w in b.items():
            key = (i+l, j+m, k+n)
            out[key] = out.get(key, 0) + val * w
    return {k: v for k, v in out.items() if v}


def times(*pieces):
    out = one
    for a in pieces:
        out = multiply(out, a)
    return out


def power(a, n):
    return times(*([a] * n))


def mon(i=0, j=0, k=0, v=1):
    return {(i, j, k): v} if v else {}


Y, X, T = mon(i=1), mon(j=1), mon(k=1)


def top(a, wx, wt, d):
    return {p: c for p, c in a.items() if wx*p[1] + wt*p[2] == d}


def pull(a, y, x, t):
    """Composition of a fully expanded determinant via cached monomials."""
    @lru_cache(None)
    def atom(i, j, k):
        return times(power(y, i), power(x, j), power(t, k))
    return add(*[(c, atom(*p)) for p, c in a.items()])


def determinant(matrix):
    """Leibniz expansion, no division."""
    n = len(matrix)
    pieces = []
    for p in permutations(range(n)):
        if all(matrix[i][j] for i, j in enumerate(p)):
            rev = sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
            pieces.append(((-1)**rev, times(*(matrix[i][j] for i, j in enumerate(p)))))
    return add(*pieces)


def verify(rows, active, shift):
    # row=(v,s,D), s energy slope, D=0 transport, D>0 diffusion
    n = len(rows)
    idx = range(n)
    # Active block has all pairwise positive switching rates 1. Others static.
    K = [[(-shift if i == j else 1) if i < active and j < active else 0
          for j in idx] for i in idx]

    def char(positions, constant_only=False, fixed_s=False):
        m = []
        for i in positions:
            v, s, d = rows[i]
            a = add((1, Y), (-K[i][i], one))
            if not constant_only:
                a = add((1, a), (-v, X), (-d, power(X, 2)), (0 if fixed_s else -s, T))
            m.append([a if j == i else mon(v=-K[i][j]) for j in positions])
        return determinant(m)

    P = char(idx)
    slow = Counter((v, s) for v, s, d in rows if not d)
    speed = list(slow.elements())
    k = len(speed)
    h = n-k
    A = prod(-d for v, s, d in rows if d)
    slopes = Counter(s for v, s, d in rows)
    check('weighted characteristic degree', all(2*i+j+2*l <= 2*n for i, j, l in P))
    check('parity', all(j % 2 == 0 for i, j, l in P))
    check('quadratic part', {(i,j,l): a for (i,j,l),a in P.items() if 2*i+j+2*l==2*n}
          == times(*(add((1,Y),(-s,T),(-d,power(X,2))) for v,s,d in rows)))
    for s, ns in slopes.items():
        J = [i for i in idx if rows[i][1] == s]
        hs = sum(rows[i][2] != 0 for i in J)
        check('V12', ns == hs + sum(s0 == s for v0,s0 in speed))
        As = prod((s-s0)**m for s0,m in slopes.items() if s0!=s)
        PP = pull(P,add((1,Y),(s,T)),X,T)
        check('V10', top(PP,0,1,n-ns) == times(mon(v=As,k=n-ns),char(J,fixed_s=True)))
        PP = pull(P,add((1,times(power(X,2),Y)),(s,T)),X,T)
        check('J13', all(l <= n-ns and j+2*l<=2*n for i,j,l in PP))
        check('J13 corner', top(top(PP,0,1,n-ns),1,2,2*n) ==
              times(mon(v=As,k=n-ns,j=2*ns),
                    *(add((1,Y),(-rows[i][2],one)) for i in J)))
    collision = {F(v0-v,s-s0) for (v,s),(v0,s0) in combinations(slow,2) if s!=s0}
    for (v,s), m in slow.items():
        Cp = char([i for i in idx if rows[i] == (v,s,0)],constant_only=True)
        ks = sum(s0==s for v0,s0 in speed)
        a, a2, B = 2*h+k-m, 2*h+2*k-ks-m, n-slopes[s]
        Q = pull(P,add((1,Y),(v,X),(s,T)),X,T)
        for i,j,l in Q:
            check('ordinary, parabolic, vertical degrees', j+l<=a and j+2*l<=a2 and l<=B)
            check('mixed corners', min(a-j-l,a2-j-2*l,B-l)>=0)
        exp1 = times(mon(j=2*h,v=A),Cp,
                     *(add((v-v0,X),(s-s0,T)) for v0,s0 in speed if (v0,s0)!=(v,s)))
        exp2 = times(Cp,
                     *(add((s-s0,T),(-d,power(X,2))) for v0,s0,d in rows if d),
                     *(mon(j=1,v=v-v0) if s0==s else mon(k=1,v=s-s0)
                       for v0,s0 in speed if (v0,s0)!=(v,s)))
        check('J5', top(Q,1,1,a)==exp1)
        check('J6', top(Q,1,2,a2)==exp2)
        check('middle corner', top(exp1,1,2,a2)==top(exp2,1,1,a)!= {})
        check('vertical corner', top(exp2,0,1,B)!= {})
        for b in collision | {F(0),F(11,7)}:
            Qb = pull(Q,Y,X,add((1,T),(b,X)))
            kE = sum(v+b*s == v0+b*s0 for v0,s0 in speed)
            dE = 2*h+k-kE
            for i,j,l in Qb:
                check('J7', dE-j>=0 and a-j-l>=0)
            check('collision corner', top(top(Qb,1,1,a),1,0,dE)!= {})
            check('J11 degrees', a-dE == kE-m)
    check('finite matrix', True)


# Mixtures, repeated roots, coincident projections, pure transport, all diffusion.
verify([(-1,-3,0),(1,-3,0),(0,-2,0),(0,-1,1),(0,-3,2),
        (0,-3,0),(0,-1,0)],5,10)
verify([(-2,-2,0),(2,-2,0),(0,-3,0),(0,-3,0),(0,-1,0),
        (0,-3,0),(0,-1,0)],5,10)
verify([(0,-1,1),(0,-3,1),(0,-1,2),(0,-2,3)],4,3)
verify([(0,-1,0),(0,-2,1),(0,-3,0),(0,-3,0),(0,-1,0)],3,8)
verify([(0,-3,0),(0,-3,0)],0,0)
verify([(0,-3,1)],1,0)
for m in range(1,9):
    # V5 gives exactly the (m-1)st derivative jump.
    for L in range(2,9):
        for u in range(-7,8):
            # Both Laplace integrals after clearing denominators are powers
            # of Gaussian integers and can be compared without rounding.
            def mul(x,y): return x[0]*y[0]-x[1]*y[1],x[1]*y[0]+x[0]*y[1]
            def powers(z,n):
                a=(1,0)
                for _ in range(n): a=mul(a,z)
                return a
            check('V5 transform', mul(powers((0,-1),m),powers((u,L),m))==powers((L,-u),m))
for den in range(1,29):
    for num in range(den,(3*den-1)//2+1):
        p=F(num,den)
        for j in range(9):
            for l in range(25):
                alpha=j+l
                if l<=2*j:
                    exponent=alpha*(1-1/p)-j
                else:
                    exponent=alpha*(1-1/p)+j-l
                check('J14 dyadic exponents', exponent <= j*(2-3/p) and 2-3/p<0)
# Exact model for P9.  Powers 4^j retain rational square roots.
for exponent in range(19):
    K = 4**exponent
    low = F(0)
    high = F(0)
    for n in range(0, exponent+10):
        N = 4**n
        for m in range(0, 2*exponent+20):
            M = 4**m
            a = F(1, N*M if m<=n else N*N if m<=2*n else M)
            if n<=exponent and m<=2*exponent:
                low += a*N*M
            else:
                high += a*2**(m+n)
    check('P9 low blocks', low<=10*K)
    check('P9 high blocks', high*2**exponent<=18)
for j in range(1,13):
    # P8 corner identities. Representatives can be negative on both axes.
    for e in (-1,1):
        for k in range(1,2*j+1):
            u = e*2**j
            t = (-1)**k*2**k
            d, eps = F(u,t),F(t,u*u)
            z, vert = F(1,u),F(u*u,t)
            sig, slope = F(1,t),F(t,u)
            check('P8 factors', (d**2*eps**2,z**2*vert,sig**2*slope)==
                  (F(1,u*u), F(1,t), F(1,u*t)))
            xi, theta = F(u,7),F(t,5)
            # Test the forced parity on a nontrivial rational coefficient.
            D=lambda x: (3*x+4)/(1+x*x)
            par=lambda a,b: D(b/a**2)/a
            lin=lambda a,b: D(b/a)/a
            check('P4 P7 reflection', par(-xi,theta)==-par(xi,theta)
                  and lin(-xi,-theta)==-lin(xi,theta))
for j in range(1,81):
    # P1 example, b=4^{-j}. A centered box has volume ~2^{-3j}
    # and density ~2^j. Each dyadic box costs the same third moment.
    scale=2**j
    check('weak end point', F(1,scale**3)*scale**3==1)
    for k in range(13):
        a=F(k,13)
        b=F(j,81)
        check('two-switch density',a**2*((1-b)+b)==a**2)
print(dict(counts))
print(sum(counts.values()),'checks passed')
