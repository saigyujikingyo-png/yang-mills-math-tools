"""Small exact identities for Column and Traverse. No Wilson sampling."""
from collections import Counter
from itertools import product
from math import log
from fractions import Fraction as F

def marks():
    r, b, n = 2, 15, 60
    checked = repeat = 0
    for mask in product(range(2), repeat=10):
        if len(set(mask)) < 2:
            continue
        x = tuple(m for m in mask for _ in range(6))
        # A closed interval of length s contains s arcs.
        def mark(t, s):
            i = x[t % n]
            return i if all(x[u % n] == i for u in range(t + 1, t + s)) else None
        def post(t):
            left = mark(t - r - 4, r + 8)
            right = mark(t - 4, r + 8)
            both = mark(t - r - 4, 2 * r + 8)
            old = mark(t - b - 4, b + 8)
            w = None if old is not None else (left if left is not None else right)
            for i in range(2):
                assert (w == i) == (left == i) + (right == i) - (both == i) - (old == i)
            return w
        W = [post(t) for t in range(n)]
        J = {j: mark(j, 8) for j in range(n) if x[j-1] != x[j] and mark(j, 8) is not None}
        for off in range(b):
            assigned = set()
            for t in range(off, n, b):
                if W[t] is None:
                    continue
                lo = t - 4
                while x[(lo-1) % n] == W[t]:
                    lo -= 1
                assert t - b - 4 < lo <= t - 4
                assert J[lo % n] == W[t]
                assert lo % n not in assigned
                assigned.add(lo % n)
                repeat += (lo < 0)
        for i in range(2):
            counts = lambda s: sum(mark(t, s) == i for t in range(n))
            assert W.count(i) == 2 * counts(r+8) - counts(2*r+8) - counts(b+8)
        checked += n
    assert repeat
    print("cyclic centres", checked, "across cut", repeat)

def r(arg):
    assert arg > 0
    return log(arg.numerator) - log(arg.denominator)

class Mass:
    def __init__(self, w):
        self.w = w
        self.n = sum(w.values())
        self.history = {}
    def at(self, x, *ids):
        ids = tuple(sorted(set(ids)))
        if ids not in self.history:
            table = Counter()
            for y, weight in self.w.items():
                table[tuple(y[i] for i in ids)] += weight
            self.history[ids] = table
        return self.history[ids][tuple(x[i] for i in ids)]
    def prob(self, x, a=(), c=()):
        return F(self.at(x, *a, *c), self.at(x, *c))
    def score(self, x, a, b, c=()):
        return self.prob(x, a, b+c) / self.prob(x, a, c)

def bridge():
    # Raw 2 by 6 periodic positive strip with hidden past and a lateral wall.
    w, p = {}, {}
    for x in product(range(2), repeat=12):
        weight = 1
        for t in range(6):
            u = (t+1) % 6
            weight *= (1 + 2*(x[t] == x[u]))*(1 + (x[t+6] == x[u+6]))
            weight *= 1 + (1+t%2)*(x[t] == x[t+6])
        y = x + (x[3]^x[4], x[0] ^ x[5] ^ x[1], )
        w[y] = weight
        if x[2] ^ x[0] ^ x[7]:
            p[y] = weight
    m, s = Mass(w), Mass(p)
    a, b, z, j, h = (0,), (1,5), tuple(range(6, 12)), (12,), (13,)
    c = z+j
    pos, wrong = 0., 0
    for x, weight in p.items():
        assert m.prob(x, a, b+c) == m.prob(x, a, b+z)
        wrong += (m.prob(x, a, c) != m.prob(x, a, z))
        ratio = s.score(x, a, b, c) / m.score(x, a, b, z)
        assert ratio == (s.prob(x, a, b+c)/m.prob(x, a, b+c)
                         *m.prob(x, a, z)/s.prob(x, a, c))
        assert s.score(x,a,b,c)*s.prob(x,h,c)*s.prob(x,h,a+b+c) == (
            s.score(x,a,b,c+h)*s.prob(x,h,a+c)*s.prob(x,h,b+c))
        pos += weight*max(0., r(ratio))/s.n
    assert wrong and pos <= log(m.n/s.n)+2
    print("conditioned strip", len(w), len(p), "denominator failures", wrong)

def spatial():
    n = 8
    walls = tuple(range(n))
    d = {h+(sum(h) % 3,): 2**sum(h[t-1] == h[t] for t in walls)
         for h in product(range(2), repeat=n) if h[0] != h[1] or h[3] == h[4]}
    s = Mass(d)
    W = (n,)
    def sub(t,k):
        return tuple((t+i)%n for i in range(k+1))
    checks = 0
    for x in d:
        A = [s.score(x, W, (i,)) for i in walls]
        prod = F(1)
        for u in A:
            prod *= u
        prod2 = s.score(x, W, walls)
        for i in walls:
            prod2 *= s.prob(x,(i,),W)/s.prob(x,(i,))
        prod2 *= s.prob(x, walls)/s.prob(x, walls,W)
        assert prod == prod2
        for j in range(1,n-1):
            for t in walls:
                a,c,b = (t,), sub(t+1,j-1), ((t+j+1)%n,)
                lhs = s.score(x,W,a+c)*s.score(x,W,c+b)
                rhs = s.score(x,W,c)*s.score(x,W,a+c+b)
                assert lhs/rhs == s.score(x,a,b,c)/s.score(x,a,b,c+W)
                checks += 1
    print("shifted hull identities", checks)

def split():
    # Strictly positive, two large modes. Vary amplitudes and dimensions.
    import numpy as np
    for n in (8, 20, 120):
        f = np.arange(1,n+1,dtype=float)
        f /= np.linalg.norm(f)
        g = np.zeros_like(f)
        g[0], g[1] = f[1], -f[0]
        g /= np.linalg.norm(g)
        d = np.outer(f,f)*n**.5 + .94*np.outer(g,g)*n**.5
        z = d*d / np.sum(d*d)
        pi = np.diag(d)/np.trace(d)
        assert d.min()<0 and np.all(z <= 2*np.outer(pi,pi)+1e-12)
        S = np.eye(n)
        assert (np.abs(d)*S).sum() <= np.linalg.norm(S,ord=2)*np.trace(d)+1e-12
    print("signed heads", 3)

if __name__ == '__main__':
    marks()
    bridge()
    spatial()
    split()
