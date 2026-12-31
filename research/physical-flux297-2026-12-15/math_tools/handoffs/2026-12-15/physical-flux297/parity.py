"""Exact tests of density identities before truncation. No Wilson sampling."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product, combinations
from math import prod
from collections import Counter


def table(n, seed):
    weights = [
        [[1 + (seed*(i+3)*(j+2)+5*a*b+(i+1)*a*a+3*b+i*j) % 17
          for b in range(4)] for a in range(4)]
        for i, j in enumerate(reversed(range(n)))]
    allx = list(product(range(4), repeat=n))
    prob = [prod(weights[i][x[i-1]][x[i]] for i in range(n)) for x in allx]
    z = sum(prob)
    full = (1 << n)-1
    def ids(x):
        return (sum((u >> 1) << i for i, u in enumerate(x))
                | sum((u & 1) << (i+n) for i, u in enumerate(x)))
    points = [ids(x) for x in allx]
    @lru_cache(None)
    def mass(mask):
        t = Counter()
        for x, p in zip(points, prob):
            t[x & mask] += p
        return t
    def y(g):
        return g | (g << n)
    def sub(g):
        t = g
        while t:
            yield t
            t = (t - 1) & g
    def next_to(i):
        return (1 << ((i-1) % n)) | (1 << ((i+1) % n))
    checks = 0
    zero = 0
    for x in points:
        def p(mask):
            return F(mass(mask)[x & mask], z)
        def im(a, b, c=0):
            return p(a | b | c)*p(c)/(p(a | c)*p(b | c))
        def tc(a):
            return p(a)/prod(p(i) for i in units if i & a)
        units = [1 << i for i in range(n)]
        E = {e:im(e << n, y(next_to(i)), e) for i,e in enumerate(units)}
        R = {e:im(e, y(next_to(i))) for i,e in enumerate(units)}
        for i, e in enumerate(units):
            assert E[e]*R[e] == im(y(e), y(next_to(i)))
        I = sum(units[::2])
        J = full ^ I
        TY = p(y(full))/prod(p(y(e)) for e in units)
        TU = tc(full)
        corr = im(I << n, J << n, full)
        zero += corr == 1
        assert TY*corr == TU*prod(E.values())
        assert TY/TU == p(y(full))/p(full)/prod(p(y(e))/p(e) for e in units)
        # FP2, both exact identities, including a non-product conditional denominator
        for odd in (I,J):
            even = full ^ odd
            for g in sub(odd):
                allowed = sum(e for i,e in enumerate(units) if e & even and (next_to(i) & g)==next_to(i))
                group = p(y(g))/p(g)/prod(p(y(e))/p(e) for e in units if e & g)
                assert im(y(even),g << n,g)*group == prod(E[e] for e in units if e & g)
                for a in sub(allowed):
                    assert prod(R[e] for e in units if e & a)==im(a,y(g))*tc(a)
                    checks += 1
        # FP4, tested on the U variables, Y is the old-wall field in this generic test
        assert p(y(full))/p(full << n)/prod(p(e | (full << n))/p(full << n)
            for e in units) == TU*im(full,full << n)/prod(im(e,full << n) for e in units)
    assert zero < len(points)
    return len(points), checks


def masks(n):
    def bit(h, i):
        return int(h[i % n])
    for h in product((False,True), repeat=n):
        for shift in (0,1):
            deleted = sum(h[shift::2])
            affected = sum(bit(h,i-1) or bit(h,i+1) for i in range(1-shift,n,2))
            assert affected <= 2*deleted
    return 2**(n+1)


def noise(q, p):
    """Bound the normalized FP7 witnesses on the no-refresh event.
    Integer comparison at q=2^k shows log base q of the true ratio
    lies in [1-1/q,1]. Off that event total mass <= 4/q^2 at this site.
    """
    assert q >= 4
    x = F(q*q-1,q*q) + F(1,q**3)
    assert x <= 1 and 1 - q*(1-x) >= F(1,q)
    s = e = d = F(0)
    for a, b, c in product((0,1), repeat=3):
        t = a+b+c
        w = p**t*(1-p)**(3-t)
        s += w * min(1, 2*b + a + c)
        e += w * min(1, 2*b)
        d += w * min(2, 2*b)
    assert s == 1-(1-p)**3 and e == p and d == 2*p
    return s, e


if __name__ == '__main__':
    vals = [table(4, s) for s in range(1,7)] + [table(6,9)]
    print('all positive atoms, FP2 subfamilies', *map(sum,zip(*vals)))
    print('parity deletion covers', sum(masks(n) for n in range(4,17,2)))
    n = 0
    for k in range(2,129):
        for j in range(1,41):
            t, p = noise(2**k, F(1, 2**j))
            assert (3-3*p)*p < t < 3*p
            n += 1
    print('sharp cap coefficient tests', n)
