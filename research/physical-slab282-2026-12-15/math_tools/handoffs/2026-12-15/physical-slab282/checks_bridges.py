"""Finite checks for BR1--15. Python standard library, no external data."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import fsum, log, prod

TOL = 3e-11


def near(a, b):
    assert abs(a - b) < TOL, (a, b)


class Law:
    def __init__(self, weights):
        self.p = weights
        self.z = sum(weights.values())
        self.cache = {}
        self.entropy = {}

    def mass(self, x, ids):
        key = tuple(sorted(ids))
        if key not in self.cache:
            m = defaultdict(int)
            for y, weight in self.p.items():
                m[tuple(y[j] for j in key)] += weight
            self.cache[key] = dict(m)
        return self.cache[key][tuple(x[j] for j in key)]

    def ratio(self, x, a, b, c=()):
        return Q(self.mass(x, a+b+c) * self.mass(x, c),
                 self.mass(x, a+c) * self.mass(x, b+c))

    def h(self, ids):
        key = tuple(sorted(ids))
        if key not in self.entropy:
            self.mass(next(iter(self.p)), key)
            self.entropy[key] = fsum(-w / self.z * log(w / self.z)
                                     for w in self.cache[key].values())
        return self.entropy[key]

    def mi(self, a, b, c=()):
        return self.h(a+c)+self.h(b+c)-self.h(a+b+c)-self.h(c)

    def tc(self, groups, j=()):
        return (fsum(self.h(g+j) for g in groups)
                - (len(groups)-1)*self.h(j) - self.h(sum(groups, ())+j))


def score(law, a, b, z, limit):
    # One true conditional second draw. Keep both cross-swaps in the ratio.
    m = defaultdict(dict)
    for x in law.p:
        key = tuple(x[i] for i in z)
        row = tuple(x[i] for i in a+b)
        m[key][row] = law.mass(x, a+b+z)
    ans, count = [], 0
    for w in m.values():
        norm = sum(w.values())
        left, right = defaultdict(int), defaultdict(int)
        size = len(a)
        for row, weight in w.items():
            left[row[:size]] += weight
            right[row[size:]] += weight
        for row, v in w.items():
            u0, v0 = row[:size], row[size:]
            d = log(Q(v*norm, left[u0]*right[v0]))
            for other, u in w.items():
                u1, v1 = other[:size], other[size:]
                cross = Q(v*u, w[u0+v1]*w[u1+v0])
                exchanged = Q(w[u0+v1]*w[u1+v0], v*u)
                assert cross * exchanged == 1
                ans.append((v*u)/(law.z*norm)*max(0., min(d, log(cross), limit)))
                count += 1
    return fsum(ans), count


def spatial_check():
    cases = draws = 0
    z = (8,)
    pair = ((6, 7, 0), (2, 3, 4), (1, 5))
    cuts = [((7, 0), (2, 3), (1,), (5,)), ((3, 4), (6, 7), (5,), (1,))]
    for seed in (5, 11, 21):
        weights = {x: 1+sum((i+seed)*(val+1)*(x[(i+2)%9]+1)
                            for i, val in enumerate(x)) % 53
                   for x in product(range(2), repeat=9)}
        law = Law(weights)
        xwide, ywide, cond = pair
        s2, n = score(law, xwide, ywide, cond+z, log(2))
        draws += n
        i2 = law.mi(xwide, ywide, cond+z)
        for a, b, c, d in cuts:
            wide_a, wide_b = (xwide, ywide) if a[0] == 7 else (ywide, xwide)
            extra_a = tuple(i for i in wide_a if i not in a)
            extra_b = tuple(i for i in wide_b if i not in b)
            for x in weights:
                r = lambda s, t, h: law.ratio(x, s, t, h+z)
                assert r(a,b,c)*r(a,d,b+c) == r(a,b,c+d)*r(a,d,c)
                assert r(a+c,d,()) == r(a,d,c)*r(c,d,())
                assert r(wide_a,wide_b,c+d) == (r(a,b,c+d)
                    *r(extra_a,b,a+c+d)*r(wide_a,extra_b,b+c+d))
                cases += 1
            err = law.mi(a+c,d,z)
            assert law.mi(a,b,c+z) <= i2+err+TOL
            s1, n = score(law, a, b, c+z, log(2))
            draws += n
            assert s1 <= s2 + err + 7 + TOL
        u, w, v, q = (7,0,1), (1,2,3), (3,4,5), (5,6,7)
        for x in weights:
            left = law.ratio(x,xwide,ywide,cond+z)
            for a,b,c,d in cuts:
                left /= law.ratio(x,a,b,c+z)
            right = (law.ratio(x,(0,),(4,),w+q+z)
                     *law.ratio(x,(2,3),(5,6),u+z)
                     *law.ratio(x,(1,2),(6,7),v+z)
                     *law.ratio(x,(1,),(5,),z)/law.ratio(x,w,q,z))
            assert left == right
    return cases, draws, len(weights)*3


def parity_control():
    # A noisy parity on a contiguous five-site window. Proper separated
    # supports factor even with F fixed. Giving a middle site can undo this.
    w = {}
    for x in product(range(2), repeat=8):
        for start in range(8):
            bit = sum(x[(start+j)%8] for j in range(5)) % 2
            for b in (0,1):
                w[x+(2*start+b,)] = 9 if bit == b else 1
    law = Law(w)
    f = (8,)
    a, b, c, d = (7,0), (2,3), (1,), (5,)
    for j in range(8):
        for x in w:
            p = tuple((i+j)%8 for i in a+c)
            q = ((5+j)%8,)
            assert law.ratio(x, p, q, f) == 1
    unit = log(2)+.9*log(.9)+.1*log(.1)
    i1 = law.mi(a,b,c+f)
    i2 = law.mi((6,7,0),(2,3,4),(1,5)+f)
    near(i1, unit/8)
    assert 0 < i1 <= i2 < unit+TOL
    return 8*len(w), i1, i2


def repeat_check():
    count = 0
    for k in (2,3):
        j = (0,)
        f, u, v = (tuple(range(base, 3*k+1, 3)) for base in (1,2,3))
        groups = tuple((i,) for i in range(1,3*k+1))
        for seed in range(1,13):
            w = {x: 1+sum((i+2)*(val+seed)*(x[(i+seed)%len(x)]+1)
                         for i, val in enumerate(x)) % 101
                 for x in product(range(2), repeat=1+3*k)}
            law = Law(w)
            delta = law.tc(groups, j)
            sub = tuple((a,b) for a,b in zip(u,v))
            joint = law.mi(u,v,j)
            lhs = sum(law.mi((a,), (b,), (c,)) for a,b,c in zip(u,v,f))
            rhs = law.mi(u,v)+law.h(j)+3*delta+sum(
                law.h(j+(c,))-law.h((c,)) for c in f)
            assert lhs <= rhs+TOL
            near(sum(law.mi((a,), (b,), j) for a,b in sub),
                 joint+law.tc(tuple((a,) for a in u),j)
                 +law.tc(tuple((b,) for b in v),j)-law.tc(sub,j))
            near(law.tc((j,)+groups)-sum(law.mi(j,g) for g in groups),delta)
            count += 1
    return count


def common_check():
    """BR13-15. Bernoulli ring with a latent bit, full support, no exact decoding."""
    f,j,r,rp = (8,),(9,),(10,),(11,)
    y = tuple(range(8))
    cuts = [((0,1,2),(4,5,6),(3,7)),((7,0),(2,3),(1,)),((3,4),(6,7),(5,))]
    w = {}
    for x in product(range(2),repeat=12):
        index = x[9]
        # Each additional reading is a binary noisy function of the label.
        y_weight = prod(1+int(v == index) for v in x[:8])
        w[x] = y_weight * prod(1+2*int(v == index) for v in (x[8],x[10],x[11]))
    p = Law(w)
    n = 0
    for x in w:
        ratio = lambda a,b,c=(): p.ratio(x,a,b,c)
        assert ratio(j,r) == ratio(r,rp)*ratio(j,r,rp)
        assert ratio(j,y,r) == ratio(j,y+r)/ratio(j,r)
        telescoped = Q(1)
        for a,b,c in cuts:
            v = ratio(j,a+b+c,r)*ratio(j,c,r)/(ratio(j,a+c,r)*ratio(j,b+c,r))
            assert ratio(a,b,c+j) == ratio(a,b,c+r)*v
            extra = ratio(j,a+b+c,f)*ratio(j,c,f)/(ratio(j,a+c,f)*ratio(j,b+c,f))
            assert ratio(a,b,c+j) == ratio(a,b,c+f)*extra
            telescoped *= v/ratio(j,c,r)
            n += 1
        leaves = ((7,0,1),(1,2,3),(3,4,5),(5,6,7))
        assert telescoped == ratio(j,y,r)/prod(ratio(j,leaf,r) for leaf in leaves)
    gaps = []
    for k in range(1,10):
        weights = {x:prod(1+int(x[i] == x[0]) for i in range(1,k+1))
                   for x in product(range(2),repeat=k+1)}
        gaps.append(Law(weights).mi((0,),tuple(range(1,k+1))))
    for k in (1,2,4):
        assert gaps[k]-gaps[k-1] <= gaps[2*k-1]-gaps[k-1]+TOL
    assert min(gaps[2*k-1]-gaps[k-1] for k in (1,2,4)) <= log(2)/3
    return n


def mult(a,b):
    return tuple(tuple(sum(i*j for i,j in zip(row,col))
                       for col in zip(*b)) for row in a)


def trace(a):
    return sum(row[i] for i,row in enumerate(a))


def four_point_check():
    # Each bridge arc is marked, including when the designated pairs cross.
    # Rational positive rank-one kernels need not be mutually orthogonal.
    vectors = ((Q(3,5),Q(4,5)),(Q(12,13),Q(5,13)))
    w = ((Q(5,7),Q(1,7)),(Q(1,7),Q(6,7)))
    powers = [((1,0),(0,1))]
    for _ in range(4):
        powers.append(mult(powers[-1],w))
    tests = strict = 0
    for bits in product(range(2),repeat=3):
        def label(a,b):
            return bits[a+b]
        for i,f in enumerate(vectors):
            pi = tuple(tuple(p*q for q in f) for p in f)
            miss = sum(pi[a][b]**2 for a,b in product(range(2),repeat=2)
                       if label(a,b) != i)
            for g in ((1,2,3,4),(3,1,1,2),(2,4,2,1)):
                kernels = [tuple(tuple(powers[d][a][b]*(label(a,b) == i)
                                        for b in range(2)) for a in range(2))
                           for d in g]
                for pattern in ((0,1,2,3),(0,2,1,3),(0,3,1,2)):
                    total = [Q(0)]*5
                    bounds = [Q(0)]*4
                    plain = Q(0)
                    for x in product(range(2),repeat=4):
                        a,b,c,d = (x[j] for j in pattern)
                        keep = (label(a,b) == label(c,d) == i)
                        weights = [prod((pi if l < step else kernels[l])
                                        [x[l]][x[(l+1)%4]] for l in range(4))
                                   for step in range(5)]
                        plain += weights[0]
                        for l,value in enumerate(weights):
                            total[l] += value*keep
                        for l in range(4):
                            bounds[l] += abs(weights[l]-weights[l+1])
                    assert total[0] <= plain
                    strict += int(total[0]<plain)
                    assert all(abs(total[l]-total[l+1]) <= bounds[l] for l in range(4))
                    assert total[4] == (1-miss)**2
                    assert abs(total[0]-1) <= sum(bounds) + 2*miss
                    tests += 1
    assert strict
    return tests, strict


def thermal_check():
    counts = [0,0,0,0]
    rare = 0
    for start in (((7,1),(1,4)), ((6,1),(1,6)), ((9,2),(2,7))):
        mat = [((1,0),(0,1))]
        for _ in range(32):
            mat.append(mult(mat[-1],start))
        def z(t):
            return trace(mat[t])
        def path(obs, gaps):
            return prod(mat[g][obs[i]][obs[(i+1)%len(obs)]]
                        for i,g in enumerate(gaps))
        def q(t,v):
            return {x: Q(path(x,(v,t-v)),z(t)) for x in product(range(2),repeat=2)}
        def ell(t,v):
            return fsum(p*log(mat[v][x][y]) for (x,y),p in q(t,v).items())
        for t in range(7,13):
            for u,v in product(range(1,t),repeat=2):
                a, b = q(t,u), q(t,v)
                common = {x:min(a[x],b[x]) for x in a}
                left = sum(common[x,y]*(Q(mat[u][x][y],mat[v][x][y])-1) for x,y in a)
                assert left <= 1-sum(common.values())+Q(z(t+u-v),z(t))-1
                counts[0] += 1
            for first,second in combinations(range(1,t-3),2):
                gaps = (1,first,1,second-first,1,t-3-second)
                if min(gaps) <= 0:
                    continue
                law = Law({x:path(x,gaps) for x in product(range(2),repeat=6)})
                assert law.z == z(t)
                near(law.tc(((0,1),(2,3),(4,5))),
                     2*log(z(t))+fsum(ell(t,v)-ell(t,t-1) for v in gaps[1::2]))
                counts[1] += 1
            for split in combinations(range(1,t),3):
                g = tuple(b-a for a,b in zip((0,)+split,split+(t,)))
                for x in product(range(2), repeat=4):
                    top = path(x,g)
                    side = mat[g[0]][x[0]][x[1]]*mat[g[2]][x[2]][x[3]]
                    assert top*top <= side*side*prod(
                        mat[g[i]][x[i]][x[i]]*mat[g[i]][x[(i+1)%4]][x[(i+1)%4]]
                        for i in (1,3))
                    counts[2] += 1
        for t in range(6,11):
            for t2 in (t+3,t+7):
                law = Law({x:path(x,(1,1,1,t-3)) for x in product(range(2),repeat=4)})
                long = Law({x:path(x,(1,1,1,t2-3)) for x in product(range(2),repeat=4)})
                e = (0,3)
                for x in law.p:
                    assert Q(law.p[x],law.mass(x,e)) == Q(long.p[x],long.mass(x,e))
                    counts[3] += 1
                bad = {x:w for x,w in law.p.items()
                       if law.mass(x,e)*long.z > 2*long.mass(x,e)*law.z}
                if bad:
                    rare += 1
                    conditional = Law(bad)
                    p = conditional.z/law.z
                    assert law.mi((1,),(2,),e) <= (
                        2*long.mi((1,),(2,),e) + p*(conditional.mi((1,),(2,))
                                             +conditional.mi(e,(1,2))))+TOL
    assert rare
    return counts, rare


if __name__ == "__main__":
    print("BR5-6 density and crossed records", spatial_check())
    print("Noisy window checks, I1 and I2", parity_control())
    print("BR4/10 total correlation identities", repeat_check())
    print("BR13-15 conditional likelihood and cancellation checks", common_check())
    print("BR9 marked four-point measures and strict restrictions", four_point_check())
    print("BR7-12 common part, TC, cut, bridge and rare cases", thermal_check())
