"""Exact finite checks of (A), (B), and the alias example. Python standard library."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path
import re


def det(a):
    n = len(a)
    val = 0
    for p in permutations(range(n)):
        sign = (-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1,n))
        val += sign*prod(a[i][p[i]] for i in range(n))
    return val


def deriv(a, b):
    return sum(det(a[:i]+[b[i]]+a[i+1:]) for i in range(len(a)))


def walsh(j, i):
    return (-1)**((i & j).bit_count())


def test(s, q, m, b):
    h = sum(x*x for x in s)
    assert h >= sum(s) and h*F(2,3)**(2*m) <= 1+b
    a = h-sum(s)
    r = h-2*sum(x*x/(1+x) for x in s)
    tau = sum(s[q:])
    n = int(h+F(1,2))
    l = min(n+b, q)
    z, dz, direct, direct_d = ([F(0), F(0)] for _ in range(4))
    total_loss = omitted = omitted_f = F(0)
    count = 0
    for I in combinations(range(q),l):
        for t in (0,1):
            w = prod(s[i]**(2*m)*(1+t*s[i]) for i in I)
            direct[t] += w
            direct_d[t] += w*sum(s[i]/(1+t*s[i]) for i in I)
            if t == 0:
                omitted += w*sum(x for i,x in enumerate(s) if i not in I)
                omitted_f += w*sum(x*x/(1+x) for i,x in enumerate(s) if i not in I)
    for J in combinations(range(4), l):
        def gram(d):
            return [[sum(s[k]**(2*m+d)*walsh(k,i^j) for k in range(q))/4
                     for i in J] for j in J]
        g0,g1,g2 = map(gram,range(3))
        g01 = [[a+b for a,b in zip(x,y)] for x,y in zip(g0,g1)]
        d0, d1 = det(g0), det(g01)
        assert d0 >= 0 and d1 >= 0
        if not d0:
            assert d1 == deriv(g0,g1) == deriv(g01,g1) == 0
            continue
        for t,gt in enumerate((g0,g01)):
            z[t] += det(gt)
            dz[t] += deriv(gt,g1)
        gain = F(deriv(g0,g1),d0)
        loss = sum(s)-gain
        total_loss += d0*loss
        c = h-2*F(deriv(g01,g2),d1)
        cp = h-2*(gain-F(deriv(g01,g1),d1))
        assert r <= c <= cp <= r+2*loss <= 5*c
        assert tau <= loss <= 2*c-a
        # Ky Fan upper bound for the optimal rank min(n,l) trial.
        upper = h+F(n,2)-F(3,2)*(sum(s[:n])-loss)
        assert c <= upper <= 30*c
        if l <= n:
            exact = h+F(l,2)-F(3,2)*gain
            assert c <= exact <= upper
        count += 1
    assert z == direct and dz == direct_d and total_loss == omitted
    middle = h-2*(dz[0]/z[0]-dz[1]/z[1])
    assert r+2*omitted_f/z[0] <= middle <= r+2*omitted/z[0]
    return count


def check():
    cases = columns = 0
    for u,v,w in ((1,1,1),(7,5,2),(6,5,1),(8,5,3),(9,6,3),(10,7,2),
                  (11,5,5),(6,4,1),(7,4,1),(9,7,5),(13,6,2),(7,6,4)):
        s = [F(x,1 if u==1 else 5) for x in (u,v,w,w)]
        h = sum(x*x for x in s)
        if h < sum(s):
            continue
        for q in (2,4):
            for m,b in ((1,int(h/2)),(3,0)):
                columns += test(s,q,m,b)
                cases += 1
    for q in range(1,16):
        for j in range(100):
            s = F(j,q)
            r = s*(s-1)**2/(1+s)
            assert r+4*s*s/(1+s)**2-s == s*s*(s-1)**2/(1+s)**2
            if s < F(1,2):
                assert s*(2-s) <= 9*r and s <= 6*r
            else:
                assert (s-1)**2 <= 3*r
    for j in range(2,40):
        n = 2*factorial(j)
        assert all(n%(2*q)==0 for q in range(1,j+1))
        eps = F(1,j)
        c = (2+eps)/((1+eps)**2+1)
        s = [c*(1+eps), c]
        assert sum(x*x for x in s) == sum(s)
        # Bound R_H via |sqrt(s)-1| <= |s-1|.
        assert sum(x*(x-1)**2 for x in s) <= 3*eps**2 and 1-eps <= c <= 1
    path = Path(__file__).with_name("Review.md")
    for ref in re.findall(r'\]\(([^)]+\.md)\)',path.read_text()):
        assert (path.parent/ref).is_file(), ref
    print("Gram ensembles",cases,"nonsingular point sets",columns)
    print("scalar identities",15*100,"alias examples",38,"OK")


if __name__ == "__main__":
    check()
